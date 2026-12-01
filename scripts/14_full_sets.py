"""Step 14 (sensitivity check): score ALL de-duplicated genomes instead of pools of 30.

Mixed NCBI set: all 79 unique genomes. P. alloputida: all 50 unique genomes.
Same method, same thresholds, same code as steps 6 and 7 (imported from those files,
not copied), so any difference comes only from using every genome.

Run through scripts/14_full_sets.sh, which calls this file twice:
  python3 14_full_sets.py prepare   writes the pools, the list of pairs, and the pairs
                                    not yet aligned (step 5 alignments are reused)
  python3 14_full_sets.py score     calls every pair and scores both sets

Scores reported:
  full set            every genome (79 and 50)
  equal size, 50      100 random subsets of 50 from the mixed set, beside all 50 P. alloputida
                      (the survey scored P. putida on 50 genomes)
  subsets of 20       100 random subsets of 20 from each set, as in step 7

Outputs: data/lists/pool_<set>_all.tsv, data/lists/pairs_all.tsv, data/lists/align_todo.tsv,
         results/pairs_<set>_all.tsv, results/full_sets_scores.csv,
         results/full_sets_summary.txt
"""
import os
import random
import sys
import itertools
import numpy as np
import pandas as pd

REPO = os.environ.get("REPO", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
WORK = os.environ.get("WORK", os.path.expanduser("~/work"))
SEED = int(os.environ.get("SEED", 469))
LISTS = os.path.join(REPO, "data", "lists")
RESULTS = os.path.join(REPO, "results")
SCRIPTS = os.path.join(REPO, "scripts")
SETS = ("mixed", "alloputida")
FOCAL = "Aquipseudomonas alloputida"
N_SUBSETS = 100


def head_of(script, marker):
    """Run a step's setup code (everything above `marker`) and return its functions."""
    src = open(os.path.join(SCRIPTS, script)).read()
    if src.count(marker) != 1:
        sys.exit(f"Could not find the expected line in {script}; was it edited?")
    ns = {"__file__": os.path.join(SCRIPTS, script), "__name__": "imported"}
    exec(compile(src.split(marker)[0], script, "exec"), ns)
    return ns


def prepare():
    log = pd.read_csv(os.path.join(LISTS, "dedup_log.tsv"), sep="\t")
    kept = log[log["kept"].astype(str) == "True"]
    rows = []
    for s in SETS:
        pool = kept[kept["set"] == s].sort_values("file_accession")
        pool.to_csv(os.path.join(LISTS, f"pool_{s}_all.tsv"), sep="\t", index=False)
        print(f"{s}: {len(pool)} genomes, {pool['gtdb_species'].nunique()} GTDB species")
        for a, b in itertools.combinations(list(pool["file_accession"]), 2):
            rows.append({"pool": f"{s}_all", "A": a, "B": b,
                         "fileA": f"{WORK}/chrom/{a}.fna", "fileB": f"{WORK}/chrom/{b}.fna"})
    pairs = pd.DataFrame(rows)
    pairs.to_csv(os.path.join(LISTS, "pairs_all.tsv"), sep="\t", index=False)

    # Each pair is aligned once. Pairs already aligned (in step 5, or in the other set)
    # are found again at scoring time, so only new pairs go on the to-do list.
    todo, seen = [], set()
    for r in pairs.itertuples():
        key = frozenset((r.A, r.B))
        if key in seen or find_coords(r.A, r.B):
            continue
        seen.add(key)
        todo.append(r._asdict())
    pd.DataFrame(todo, columns=pairs.columns).drop(columns="Index", errors="ignore").to_csv(
        os.path.join(LISTS, "align_todo.tsv"), sep="\t", index=False)
    print(f"{len(pairs)} pairs ({len({frozenset((a, b)) for a, b in zip(pairs.A, pairs.B)})} different); "
          f"{len(todo)} still to align")


def find_coords(a, b):
    """Return the alignment file for a pair from any pool folder, or None."""
    for d in ("mixed_all", "alloputida_all", "mixed", "alloputida"):
        path = os.path.join(WORK, "coords", d, f"{a}__{b}.coords")
        if os.path.exists(path):
            return path
    return None


def score():
    calls_ns = head_of("06_call_pairs.py", 'pairs = pd.read_csv(os.path.join(LISTS, "pairs.tsv"), sep="\\t")')
    score_ns = head_of("07_score.py", "rng = random.Random(SEED)")
    call_pair, genoforms = calls_ns["call_pair"], score_ns["genoforms"]

    pairs = pd.read_csv(os.path.join(LISTS, "pairs_all.tsv"), sep="\t")
    species = {}
    for s in SETS:
        p = pd.read_csv(os.path.join(LISTS, f"pool_{s}_all.tsv"), sep="\t")
        species.update(dict(zip(p["file_accession"], p["gtdb_species"])))
    rows = []
    for r in pairs.itertuples():
        path = find_coords(r.A, r.B)
        if path is None:
            sys.exit(f"Missing alignment: {path}. Rerun scripts/14_full_sets.sh.")
        rows.append({"pool": r.pool, "A": r.A, "B": r.B, "species_A": species[r.A],
                     "species_B": species[r.B], "same_species": species[r.A] == species[r.B],
                     **call_pair(path)})
    calls = pd.DataFrame(rows)

    rng = random.Random(SEED)
    lines, out = [], []
    looks = {}
    for s in SETS:
        sub = calls[calls["pool"] == f"{s}_all"]
        sub.to_csv(os.path.join(RESULTS, f"pairs_{s}_all.tsv"), sep="\t", index=False)
        look = {frozenset((r.A, r.B)): r for r in sub.itertuples()}
        looks[s] = look
        genomes = sorted(set(sub["A"]) | set(sub["B"]))
        g, c, labels = genoforms(genomes, look)
        gs, _, _ = genoforms(genomes, look, "verdict_strict")
        lines.append(f"{s} full set: {g} genoforms / {len(genomes)} genomes = {g / len(genomes):.3f} "
                     f"({c - g} clusters labelled LOC); strict coverage rule: {gs / len(genomes):.3f}")
        out.append({"set": s, "kind": "full set", "size": len(genomes), "replicate": 1,
                    "score": g / len(genomes)})
        v = sub["verdict"].value_counts().to_dict()
        comp = sub[sub["verdict"] != "low_coverage"]
        lines.append(f"  pairs: {len(sub)} -> {v}; inverted among comparable pairs "
                     f"{(comp['verdict'] == 'inverted').mean():.1%} ({(comp['verdict'] == 'inverted').sum()} of {len(comp)})")
        low = sub[sub["verdict"] == "low_coverage"]
        if len(low):
            lines.append(f"  low-coverage pairs between species: {(~low['same_species']).sum()} of {len(low)}; "
                         f"with an inverted fragment over 10 kb: {low['inv10'].sum()}")
        for size in (20, 50):
            if size > len(genomes):
                continue
            if size == len(genomes):
                continue                        # the full set is already reported
            sc = []
            for i in range(N_SUBSETS):
                pick = rng.sample(genomes, size)
                gg, _, _ = genoforms(pick, look)
                sc.append(gg / size)
                out.append({"set": s, "kind": f"subsets of {size}", "size": size,
                            "replicate": i + 1, "score": gg / size})
            lo, med, hi = np.percentile(sc, [2.5, 50, 97.5])
            lines.append(f"  subsets of {size}: median {med:.3f}, middle 95% {lo:.3f}-{hi:.3f}")

    pd.DataFrame(out).to_csv(os.path.join(RESULTS, "full_sets_scores.csv"), index=False)
    text = ("Sensitivity check: all de-duplicated genomes (step 14)\n"
            "Survey value for P. putida: 0.62 on 50 genomes\n\n" + "\n".join(lines))
    open(os.path.join(RESULTS, "full_sets_summary.txt"), "w").write(text + "\n")
    print(text)


if __name__ == "__main__":
    {"prepare": prepare, "score": score}[sys.argv[1]]()
