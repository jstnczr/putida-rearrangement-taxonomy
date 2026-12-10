#!/usr/bin/env python3
"""
16_build_three_group_set.py   (step 3)

Builds the genome set for the three-group heatmap:

    group A   NCBI "Pseudomonas putida" label   (what the survey actually used)
    group B   GTDB P. alloputida                (what most of the label really is)
    group C   GTDB P. putida sensu stricto      (the species the name belongs to)

It takes the union of the three, removes near-duplicates with Mash at the same
threshold you used for your original pools, downloads the genomes, and writes a
manifest that every later step reads.

IMPORTANT: this is a NEW, independently deduplicated set. It is NOT your
original 30-genome pools. Keep using those for the genoform score comparison,
because that comparison depends on equal n. This set is for the heatmap only,
where pool size does not matter.

Usage
-----
  python 16_build_three_group_set.py \
      --metadata bac120_metadata_r232.tsv.gz \
      --putida-species "Pseudomonas putida" \
      --alloputida-species "Aquipseudomonas alloputida" \
      --outdir results/extension

  # if you have your own NCBI-label accession list from the original analysis:
      --ncbi-label-list data/ncbi_putida_accessions.txt

Requires: mash on PATH. Downloads need either the NCBI `datasets` CLI or
network access to NCBI's FTP.
"""

import argparse
import csv
import gzip
import os
import re
import shutil
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

MASH_DUP_THRESHOLD = 0.0002   # same threshold as the original pools
MASH_SKETCH_SIZE = 10000
MASH_KMER = 21


def run(cmd, **kw):
    print(f"  $ {' '.join(str(c) for c in cmd)}")
    return subprocess.run(cmd, check=True, **kw)


def pick_column(header, *patterns, required=True, label=""):
    for pat in patterns:
        for col in header:
            if re.fullmatch(pat, col):
                return col
    for pat in patterns:
        rx = re.compile(pat)
        for col in header:
            if rx.search(col):
                return col
    if required:
        sys.exit(f"No column matching {label or patterns[0]}. Columns: {header}")
    return None


def load_metadata(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
    cols = {
        "acc": pick_column(header, r"accession", label="accession"),
        "tax": pick_column(header, r"gtdb_taxonomy", label="gtdb_taxonomy"),
        "rep": pick_column(header, r"gtdb_representative", required=False),
        "org": pick_column(header, r"ncbi_organism_name", required=False),
        "ntax": pick_column(header, r"ncbi_taxonomy$", required=False),
        "strain": pick_column(header, r"ncbi_strain_identifiers", required=False),
        "n50": pick_column(header, r"n50_contigs", required=False),
        "compl": pick_column(header, r"checkm2?_completeness", required=False),
        "typemat": pick_column(header, r".*type_(designation|material).*",
                               required=False),
        "level": pick_column(header, r"ncbi_assembly_level", required=False),
    }
    use = [c for c in set(cols.values()) if c]
    df = pd.read_csv(path, sep="\t", usecols=use, dtype=str, low_memory=False)
    df["species"] = df[cols["tax"]].str.split(";").str[-1].str.replace(
        "^s__", "", regex=True)
    print(f"[meta] {len(df):,} genomes, {df['species'].nunique():,} species")
    return df, cols


def filter_assembly_level(df, cols, levels):
    """Keep only assemblies whose chromosome is actually assembled.

    Gene order cannot be measured in a contig- or scaffold-level assembly:
    the pieces are there but their order along the chromosome is not, so a
    fragmented genome aligns poorly for assembly reasons and is scored
    low-coverage whatever its true arrangement. The survey applies the same
    filter in its code (RASR_functions.R lines 82 and 97), and the original
    pools in data/lists/ were built this way.
    """
    if not cols.get("level"):
        print("[level] WARNING no ncbi_assembly_level column; no filter applied")
        return df
    before = len(df)
    keep = df[cols["level"]].isin(levels)
    df = df[keep].copy()
    print(f"[level] keeping {', '.join(levels)}: "
          f"{before:,} -> {len(df):,} genomes")
    return df


def gtdb_to_ncbi(acc):
    """GB_GCA_000012345.1 / RS_GCF_000012345.1 -> GCA_000012345.1"""
    return re.sub(r"^(GB|RS)_", "", str(acc))



def read_accession_list(path):
    """Accepts a bare one-per-line list, or a CSV/TSV with an accession column
    (e.g. data/lists/mixed_gtdb.csv from the original analysis)."""
    text = Path(path).read_text().splitlines()
    if not text:
        sys.exit(f"{path} is empty")
    first = text[0]
    sep = "\t" if "\t" in first else ("," if "," in first else None)
    if sep:
        header = [h.strip().strip('"').lower() for h in first.split(sep)]
        col = next((i for i, h in enumerate(header)
                    if h in ("accession", "ncbi_accession", "gtdb_accession",
                             "file_accession", "assembly_accession")), None)
        if col is None:
            col = next((i for i, h in enumerate(header) if "accession" in h), None)
        if col is not None:
            out = []
            for line in text[1:]:
                if not line.strip():
                    continue
                f = line.split(sep)
                if len(f) > col:
                    out.append(f[col].strip().strip('"'))
            print(f"[list] {path}: column '{header[col]}', {len(out)} accessions")
            return {a for a in out if a}
    out = {ln.strip() for ln in text if ln.strip() and not ln.startswith("#")}
    print(f"[list] {path}: {len(out)} accessions (one per line)")
    return out


def collect_groups(df, cols, putida_sp, allo_sp, label_list):
    groups = {}

    # Group B and C: exact GTDB species names.
    for name, sp in (("alloputida", allo_sp), ("putida_ss", putida_sp)):
        hit = df[df["species"] == sp]
        if hit.empty:
            close = df.loc[df["species"].str.contains(
                sp.split()[-1], case=False, na=False), "species"].unique()
            sys.exit(f"No GTDB species exactly '{sp}'. Did you mean: {list(close)}")
        groups[name] = set(hit[cols["acc"]])
        print(f"[group] {name:<12} s__{sp:<32} n={len(groups[name])}")

    # Group A: the NCBI label.
    if label_list:
        wanted = read_accession_list(label_list)
        bare = {gtdb_to_ncbi(a): a for a in df[cols["acc"]]}
        found = {bare[gtdb_to_ncbi(w)] for w in wanted if gtdb_to_ncbi(w) in bare}
        missing = len(wanted) - len(found)
        groups["ncbi_label"] = found
        print(f"[group] ncbi_label   from {label_list}  n={len(found)}"
              f"  ({missing} not in GTDB R232)")
    else:
        if not cols["org"]:
            sys.exit("No ncbi_organism_name column; pass --ncbi-label-list.")
        m = df[cols["org"]].fillna("").str.match(
            r"Pseudomonas putida\b", case=False)
        groups["ncbi_label"] = set(df.loc[m, cols["acc"]])
        print(f"[group] ncbi_label   derived from GTDB metadata  "
              f"n={len(groups['ncbi_label'])}")
        print("        note: derived from GTDB's copy of the NCBI name, which is")
        print("        not identical to the NCBI assembly summaries you started")
        print("        from. Pass --ncbi-label-list to use your own set.")
    return groups


def build_manifest(df, cols, groups):
    member = defaultdict(set)
    for g, accs in groups.items():
        for a in accs:
            member[a].add(g)

    idx = df.set_index(cols["acc"])
    rows = []
    for acc, gs in sorted(member.items()):
        r = idx.loc[acc]
        if isinstance(r, pd.DataFrame):
            r = r.iloc[0]
        strain = str(r.get(cols["strain"]) or "")
        org = str(r.get(cols["org"]) or "")
        tm = str(r.get(cols["typemat"]) or "") if cols.get("typemat") else ""
        is_tm = tm.strip().lower() not in ("", "nan", "none", "na",
                                           "not type material")
        rows.append({
            "gtdb_accession": acc,
            "ncbi_accession": gtdb_to_ncbi(acc),
            "gtdb_species": r["species"],
            "in_ncbi_label": "ncbi_label" in gs,
            "in_alloputida": "alloputida" in gs,
            "in_putida_ss": "putida_ss" in gs,
            "groups": "|".join(sorted(gs)),
            "is_gtdb_rep": str(r.get(cols["rep"]) or "").lower() in ("t", "true"),
            "is_kt2440": bool(re.search(r"KT[\s-]?2440", strain + " " + org, re.I)),
            "is_type_material": is_tm,
            "type_designation": tm,
            "ncbi_organism_name": org,
            "ncbi_strain_identifiers": strain,
            "assembly_level": r.get(cols["level"]) if cols.get("level") else "",
            "n50": r.get(cols["n50"]) if cols["n50"] else "",
            "completeness": r.get(cols["compl"]) if cols["compl"] else "",
        })
    man = pd.DataFrame(rows)
    print(f"[union] {len(man)} genomes before dedup")
    print(man["gtdb_species"].value_counts().head(12).to_string())
    return man


def download(man, gdir):
    gdir.mkdir(parents=True, exist_ok=True)
    need = []
    for acc in man["ncbi_accession"]:
        p = gdir / f"{acc}.fna"
        if not p.exists() or p.stat().st_size == 0:
            need.append(acc)
    print(f"[dl] {len(man) - len(need)} already present, {len(need)} to fetch")
    if not need:
        return

    if shutil.which("datasets"):
        lst = gdir / "_to_fetch.txt"
        lst.write_text("\n".join(need) + "\n")
        zipf = gdir / "_ncbi.zip"
        run(["datasets", "download", "genome", "accession",
             "--inputfile", str(lst), "--include", "genome",
             "--filename", str(zipf)])
        import zipfile
        with zipfile.ZipFile(zipf) as z:
            for n in z.namelist():
                if n.endswith((".fna", ".fna.gz")):
                    acc = re.search(r"(GC[AF]_\d+\.\d+)", n)
                    if not acc:
                        continue
                    out = gdir / f"{acc.group(1)}.fna"
                    with z.open(n) as src:
                        data = src.read()
                    if n.endswith(".gz"):
                        import io
                        data = gzip.decompress(data)
                    out.write_bytes(data)
        zipf.unlink(missing_ok=True)
        lst.unlink(missing_ok=True)
    else:
        sys.exit(
            "The NCBI `datasets` CLI is not on PATH and it is by far the easiest\n"
            "route. Install it (conda install -c conda-forge ncbi-datasets-cli)\n"
            "and re-run. Genomes already in the folder are kept, so re-running\n"
            "is cheap."
        )

    still = [a for a in need if not (gdir / f"{a}.fna").exists()]
    if still:
        print(f"[dl] WARNING {len(still)} genomes did not download: "
              f"{still[:5]}{' ...' if len(still) > 5 else ''}")


def mash_dedup(man, gdir, outdir):
    """Drop near-identical genomes. Keeps the GTDB representative where a
    duplicate cluster contains one, otherwise the most complete genome."""
    paths = [gdir / f"{a}.fna" for a in man["ncbi_accession"]]
    paths = [p for p in paths if p.exists() and p.stat().st_size > 0]
    if len(paths) < 2:
        sys.exit("Fewer than two genomes on disk; nothing to deduplicate.")

    lst = outdir / "_mash_input.txt"
    lst.write_text("\n".join(str(p) for p in paths) + "\n")
    sketch = outdir / "all"
    run(["mash", "sketch", "-s", str(MASH_SKETCH_SIZE), "-k", str(MASH_KMER),
         "-l", str(lst), "-o", str(sketch)])
    dist = outdir / "mash_dist_all.tsv"
    with open(dist, "w") as fh:
        run(["mash", "dist", f"{sketch}.msh", f"{sketch}.msh"], stdout=fh)

    # Union-find over pairs below the threshold.
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb

    def acc_of(path):
        return Path(path).stem

    with open(dist) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            a, b, d = acc_of(f[0]), acc_of(f[1]), float(f[2])
            find(a), find(b)
            if a != b and d <= MASH_DUP_THRESHOLD:
                union(a, b)

    clusters = defaultdict(list)
    for a in parent:
        clusters[find(a)].append(a)

    info = man.set_index("ncbi_accession")

    def score(acc):
        r = info.loc[acc]
        rep = 1 if bool(r["is_gtdb_rep"]) else 0
        try:
            comp = float(r["completeness"])
        except Exception:
            comp = 0.0
        return (rep, comp, acc)

    keep = set()
    dropped = []
    for members in clusters.values():
        members = [m for m in members if m in info.index]
        if not members:
            continue
        best = max(members, key=score)
        keep.add(best)
        dropped += [(m, best) for m in members if m != best]

    man = man.copy()
    man["kept_after_dedup"] = man["ncbi_accession"].isin(keep)
    man["duplicate_of"] = ""
    dmap = dict(dropped)
    man.loc[~man["kept_after_dedup"], "duplicate_of"] = (
        man.loc[~man["kept_after_dedup"], "ncbi_accession"].map(dmap).fillna(""))
    man["genome_path"] = man["ncbi_accession"].apply(
        lambda a: str((gdir / f"{a}.fna").resolve())
        if (gdir / f"{a}.fna").exists() else "")

    kept = man[man["kept_after_dedup"]]
    print(f"\n[dedup] mash <= {MASH_DUP_THRESHOLD}: "
          f"{len(man)} -> {len(kept)} genomes ({len(dropped)} dropped)")
    print("[dedup] kept per GTDB species:")
    print(kept["gtdb_species"].value_counts().to_string())
    print("\n[dedup] kept per group:")
    for c in ("in_ncbi_label", "in_alloputida", "in_putida_ss"):
        print(f"  {c:<16} {int(kept[c].sum())}")
    n = len(kept)
    print(f"\n[pairs] all-against-all on the kept set = {n*(n-1)//2:,} pairs")
    return man



def cap_per_species(man, max_per_species, seed=469):
    """Hold the genome count down so all-against-all stays affordable.

    Always keeps type material, KT2440, and the GTDB representative, then
    fills the rest at random with a fixed seed. Genomes dropped here are
    marked kept_after_dedup = False with drop_reason = 'species_cap', so the
    later scripts need no changes.
    """
    import random
    rng = random.Random(seed)
    man = man.copy()
    if "drop_reason" not in man.columns:
        man["drop_reason"] = ""
    man.loc[~man["kept_after_dedup"] & (man["drop_reason"] == ""),
            "drop_reason"] = "mash_duplicate"

    def truthy(v):
        return str(v).strip().lower() in ("true", "1", "yes")

    dropped = 0
    for sp, grp in man[man["kept_after_dedup"]].groupby("gtdb_species"):
        if len(grp) <= max_per_species:
            continue
        must = [i for i, r in grp.iterrows()
                if truthy(r.get("is_type_material")) or truthy(r.get("is_kt2440"))
                or truthy(r.get("is_gtdb_rep"))][:max_per_species]
        rest = [i for i in grp.index if i not in set(must)]
        rng.shuffle(rest)
        keep = set(must) | set(rest[:max(0, max_per_species - len(must))])
        drop = [i for i in grp.index if i not in keep]
        man.loc[drop, "kept_after_dedup"] = False
        man.loc[drop, "drop_reason"] = "species_cap"
        dropped += len(drop)
        print(f"  {sp:<34} {len(grp):>4} -> {len(keep):>3}")

    kept = man[man["kept_after_dedup"]]
    n = len(kept)
    print(f"[cap] max {max_per_species} per GTDB species, seed {seed}: "
          f"dropped {dropped}, {n} genomes remain")
    print(f"[pairs] {n*(n-1)//2:,} pairs")
    return man


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--putida-species", required=True,
                    help="exact GTDB species name for P. putida sensu stricto, "
                         "as script 15 printed it")
    ap.add_argument("--alloputida-species", required=True,
                    help="exact GTDB species name for P. alloputida")
    ap.add_argument("--ncbi-label-list", default=None,
                    help="your own accession list for the NCBI label set")
    ap.add_argument("--outdir", default="results/extension")
    ap.add_argument("--genomedir", default="data/extension_genomes")
    ap.add_argument("--skip-download", action="store_true")
    ap.add_argument("--assembly-levels", default="Complete Genome",
                    help="comma-separated NCBI assembly levels to keep. "
                         "Default 'Complete Genome', matching the survey's "
                         "code and the original pools. Add 'Chromosome' to "
                         "include chromosome-level assemblies.")
    ap.add_argument("--max-per-species", type=int, default=0,
                    help="cap genomes per GTDB species after dedup "
                         "(0 = no cap). Type strains, KT2440 and GTDB "
                         "representatives are always kept.")
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    gdir = Path(args.genomedir)

    df, cols = load_metadata(args.metadata)
    df = filter_assembly_level(
        df, cols, [x.strip() for x in args.assembly_levels.split(",") if x.strip()])
    groups = collect_groups(df, cols, args.putida_species,
                            args.alloputida_species, args.ncbi_label_list)
    man = build_manifest(df, cols, groups)

    if not args.skip_download:
        download(man, gdir)
    man = mash_dedup(man, gdir, outdir)
    if args.max_per_species > 0:
        print()
        man = cap_per_species(man, args.max_per_species)

    out = outdir / "genome_manifest.csv"
    man.to_csv(out, index=False)
    print(f"\n[wrote] {out}")
    print("[next]  17_allvsall_align.py --manifest " + str(out) + " --time-only")


if __name__ == "__main__":
    main()
