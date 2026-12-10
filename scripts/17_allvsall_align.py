#!/usr/bin/env python3
"""
17_allvsall_align.py   (steps 4 and 5)

All-against-all nucmer across the three-group genome set, recording for every
pair the numbers the heatmap and the call rules need.

For each pair it stores BOTH coverage definitions, because the survey is
inconsistent about which it uses: its Methods say 80% of the reference is
covered, its Results say 80% sequence similarity, and its code uses the mean
coverage of both genomes. Storing both lets the manuscript state plainly which
rule it applied and show the result does not depend on the choice.

Columns written
---------------
  ref, qry                 accessions
  ref_len, qry_len         total assembly length, bp
  aln_blocks               1-to-1 alignment blocks after delta-filter
  cov_ref, cov_qry         percent of each genome covered (interval union)
  cov_mean                 mean of the two
  max_inv_bp               largest inverted block, bp (reference span)
  n_inv_blocks_50kb        inverted blocks at or above 50 kb
  n_inv_blocks_10kb        inverted blocks at or above 10 kb
  call_mean                collinear / inverted / low_coverage, using cov_mean
  call_ref                 same, using cov_ref only

Call rule (both variants): low_coverage if coverage < --min-cov;
inverted if any inverted block >= --min-inv; otherwise collinear.

Resumable. Pairs already in the output file are skipped, so you can stop it
and restart it. Run with --time-only first to size the job.

Usage
-----
  python 17_allvsall_align.py --manifest results/extension/genome_manifest.csv \
         --time-only --sample 5

  python 17_allvsall_align.py --manifest results/extension/genome_manifest.csv \
         --threads 8

Requires: nucmer, delta-filter, show-coords (MUMmer4) on PATH.
"""

import argparse
import csv
import itertools
import os
import random
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import pandas as pd

FIELDS = ["ref", "qry", "ref_len", "qry_len", "aln_blocks",
          "cov_ref", "cov_qry", "cov_mean", "max_inv_bp",
          "n_inv_blocks_50kb", "n_inv_blocks_10kb", "call_mean", "call_ref"]


def fasta_lengths(path):
    """Total length and per-contig lengths, without loading sequence."""
    lens = {}
    name = None
    n = 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    lens[name] = n
                name = line[1:].split()[0]
                n = 0
            else:
                n += len(line.strip())
    if name is not None:
        lens[name] = n
    return sum(lens.values()), lens


def union_length(intervals):
    """Total length covered by a set of closed intervals, overlaps merged."""
    if not intervals:
        return 0
    intervals = sorted(intervals)
    total = 0
    cs, ce = intervals[0]
    for s, e in intervals[1:]:
        if s <= ce + 1:
            ce = max(ce, e)
        else:
            total += ce - cs + 1
            cs, ce = s, e
    total += ce - cs + 1
    return total


def align_pair(ref_path, qry_path, nucmer_opts, tmpdir):
    """Run nucmer and parse show-coords. Returns a metrics dict."""
    pre = os.path.join(tmpdir, "aln")
    cmd = ["nucmer", "-p", pre] + nucmer_opts + [ref_path, qry_path]
    subprocess.run(cmd, check=True, capture_output=True)
    delta = pre + ".delta"
    filt = pre + ".filter"
    with open(filt, "w") as fh:
        subprocess.run(["delta-filter", "-1", delta], check=True,
                       stdout=fh, stderr=subprocess.DEVNULL)
    res = subprocess.run(["show-coords", "-T", "-H", "-r", "-c", "-l", filt],
                         check=True, capture_output=True, text=True)

    ref_iv, qry_iv = {}, {}
    inv_sizes = []
    blocks = 0
    for line in res.stdout.splitlines():
        f = line.split("\t")
        if len(f) < 13:
            continue
        s1, e1, s2, e2 = int(f[0]), int(f[1]), int(f[2]), int(f[3])
        tagr, tagq = f[11], f[12]
        blocks += 1
        ref_iv.setdefault(tagr, []).append((min(s1, e1), max(s1, e1)))
        qry_iv.setdefault(tagq, []).append((min(s2, e2), max(s2, e2)))
        if s2 > e2:                      # query coordinates run backwards
            inv_sizes.append(abs(e1 - s1) + 1)

    ref_cov_bp = sum(union_length(v) for v in ref_iv.values())
    qry_cov_bp = sum(union_length(v) for v in qry_iv.values())
    return {
        "aln_blocks": blocks,
        "ref_cov_bp": ref_cov_bp,
        "qry_cov_bp": qry_cov_bp,
        "max_inv_bp": max(inv_sizes) if inv_sizes else 0,
        "n_inv_50kb": sum(1 for x in inv_sizes if x >= 50_000),
        "n_inv_10kb": sum(1 for x in inv_sizes if x >= 10_000),
    }


def call(cov_pct, max_inv_bp, min_cov, min_inv):
    if cov_pct < min_cov:
        return "low_coverage"
    if max_inv_bp >= min_inv:
        return "inverted"
    return "collinear"


_G = {}


def _init(paths, lens, nucmer_opts, min_cov, min_inv):
    _G.update(paths=paths, lens=lens, nucmer_opts=nucmer_opts,
              min_cov=min_cov, min_inv=min_inv)


def _work(pair):
    a, b = pair
    try:
        with tempfile.TemporaryDirectory(prefix="nuc_") as td:
            m = align_pair(_G["paths"][a], _G["paths"][b],
                           _G["nucmer_opts"], td)
    except subprocess.CalledProcessError as exc:
        return {"ref": a, "qry": b, "error":
                (exc.stderr or b"").decode()[:200] or "nucmer failed"}
    la, lb = _G["lens"][a], _G["lens"][b]
    cov_ref = 100.0 * m["ref_cov_bp"] / la if la else 0.0
    cov_qry = 100.0 * m["qry_cov_bp"] / lb if lb else 0.0
    cov_mean = (cov_ref + cov_qry) / 2
    return {
        "ref": a, "qry": b, "ref_len": la, "qry_len": lb,
        "aln_blocks": m["aln_blocks"],
        "cov_ref": round(cov_ref, 3), "cov_qry": round(cov_qry, 3),
        "cov_mean": round(cov_mean, 3),
        "max_inv_bp": m["max_inv_bp"],
        "n_inv_blocks_50kb": m["n_inv_50kb"],
        "n_inv_blocks_10kb": m["n_inv_10kb"],
        "call_mean": call(cov_mean, m["max_inv_bp"],
                          _G["min_cov"], _G["min_inv"]),
        "call_ref": call(cov_ref, m["max_inv_bp"],
                         _G["min_cov"], _G["min_inv"]),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--out", default=None,
                    help="default <manifest dir>/pair_metrics.tsv")
    ap.add_argument("--threads", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--min-cov", type=float, default=80.0)
    ap.add_argument("--min-inv", type=int, default=50_000)
    ap.add_argument("--nucmer-opts", default="",
                    help="extra nucmer flags, e.g. '--maxmatch'")
    ap.add_argument("--time-only", action="store_true",
                    help="align a few random pairs and estimate the full job")
    ap.add_argument("--sample", type=int, default=5,
                    help="pairs to time with --time-only")
    ap.add_argument("--limit", type=int, default=0,
                    help="stop after this many new pairs (0 = no limit)")
    args = ap.parse_args()

    for tool in ("nucmer", "delta-filter", "show-coords"):
        if not shutil.which(tool):
            sys.exit(f"{tool} not on PATH. Install MUMmer4.")

    # MUMmer4's nucmer multi-threads by default. One worker per pair already
    # uses the whole machine, so letting each worker spawn its own threads
    # oversubscribes the CPU and everything slows down several-fold. Pin each
    # nucmer to a single thread and let the process pool do the parallelism.
    nucmer_threads_supported = False
    try:
        h = subprocess.run(["nucmer", "--help"], capture_output=True,
                           text=True, timeout=30)
        nucmer_threads_supported = "--threads" in (h.stdout + h.stderr)
    except Exception:
        pass

    man = pd.read_csv(args.manifest)
    if "kept_after_dedup" in man.columns:
        man = man[man["kept_after_dedup"].astype(str).str.lower().isin(
            ("true", "1", "yes"))]
    man = man[man["genome_path"].astype(str).str.len() > 0]
    paths = dict(zip(man["ncbi_accession"], man["genome_path"]))
    missing = [a for a, p in paths.items() if not Path(p).exists()]
    if missing:
        sys.exit(f"{len(missing)} genome files missing, e.g. {missing[:3]}")

    accs = sorted(paths)
    print(f"[set] {len(accs)} genomes -> {len(accs)*(len(accs)-1)//2:,} pairs")

    print("[len] measuring assembly lengths")
    lens = {a: fasta_lengths(paths[a])[0] for a in accs}

    nucmer_opts = args.nucmer_opts.split() if args.nucmer_opts else []
    if nucmer_threads_supported and not any(
            o in ("-t", "--threads") for o in nucmer_opts):
        nucmer_opts += ["--threads", "1"]
        print("[nucmer] pinned to 1 thread per worker")
    elif not nucmer_threads_supported:
        print("[nucmer] no --threads option (MUMmer 3.x?); "
              "reduce --threads if the machine thrashes")
    all_pairs = list(itertools.combinations(accs, 2))

    if args.time_only:
        random.seed(469)
        sample = random.sample(all_pairs, min(args.sample, len(all_pairs)))
        _init(paths, lens, nucmer_opts, args.min_cov, args.min_inv)
        t0 = time.time()
        for p in sample:
            r = _work(p)
            if "error" in r:
                print(f"  {p[0]} vs {p[1]}: ERROR {r['error']}")
            else:
                print(f"  {p[0]} vs {p[1]}: cov_mean={r['cov_mean']:.1f}% "
                      f"max_inv={r['max_inv_bp']:,} -> {r['call_mean']}")
        per = (time.time() - t0) / len(sample)
        total_h = per * len(all_pairs) / 3600
        print(f"\n[timing] {per:.1f} s per pair, single core")
        print(f"[timing] {len(all_pairs):,} pairs = {total_h:.1f} core-hours")
        for t in (4, 8, 16, 32):
            print(f"         {t:>2} threads -> {total_h/t:.1f} h wall clock")
        print("\nIf that is too long, cut the set rather than the thresholds:")
        print("subsample the NCBI-label group, which is the largest, and say so")
        print("in the caption.")
        return

    out = Path(args.out) if args.out else Path(args.manifest).parent / "pair_metrics.tsv"
    done = set()
    if out.exists():
        with open(out) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                done.add((row["ref"], row["qry"]))
        print(f"[resume] {len(done):,} pairs already done in {out}")

    todo = [p for p in all_pairs if p not in done]
    if args.limit:
        todo = todo[:args.limit]
    print(f"[run] {len(todo):,} pairs on {args.threads} threads")
    if not todo:
        print("[run] nothing to do")
        return

    import multiprocessing as mp
    t0 = time.time()
    new_file = not out.exists()
    errors = 0
    with open(out, "a", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, delimiter="\t",
                           extrasaction="ignore")
        if new_file:
            w.writeheader()
        with mp.Pool(args.threads, initializer=_init,
                     initargs=(paths, lens, nucmer_opts,
                               args.min_cov, args.min_inv)) as pool:
            for i, r in enumerate(pool.imap_unordered(_work, todo, chunksize=1), 1):
                if "error" in r:
                    errors += 1
                    print(f"  [err] {r['ref']} vs {r['qry']}: {r['error']}")
                    continue
                w.writerow(r)
                if i % 50 == 0:
                    fh.flush()
                    el = time.time() - t0
                    eta = el / i * (len(todo) - i) / 3600
                    print(f"  {i:,}/{len(todo):,}  {el/60:.1f} min elapsed, "
                          f"{eta:.1f} h left")
    print(f"\n[done] {len(todo) - errors:,} pairs written to {out}"
          f"{f', {errors} errors' if errors else ''}")
    print("[next] 18_build_tree.py --manifest " + str(args.manifest))


if __name__ == "__main__":
    main()
