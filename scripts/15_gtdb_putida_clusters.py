#!/usr/bin/env python3
"""
15_gtdb_putida_clusters.py

Steps 1 and 2 of the three-species extension.

What it does
------------
1. Reads the GTDB metadata table for the release you used (R11-RS232).
2. Finds every species cluster whose name contains "putida" or "alloputida",
   in Pseudomonas and in Aquipseudomonas (R232 moved Pseudomonas_E there).
3. For each cluster: counts genomes, names the representative, and flags any
   genome GTDB marks as type material.
4. Looks for the strain identifiers that decide which cluster is
   P. putida sensu stricto, and reports where KT2440 falls.
5. Prints a decision line gated on COMPLETE genomes (the count the survey
   filters on), not on total deposits, and writes
   two CSVs for the next step.

It asserts nothing about which strain is the type strain. It shows you where
each identifier landed so you can confirm against LPSN yourself.

Usage
-----
    python 15_gtdb_putida_clusters.py
    python 15_gtdb_putida_clusters.py --metadata path/to/bac120_metadata_r232.tsv.gz
    python 15_gtdb_putida_clusters.py --download        # fetch it if you don't have it

Outputs (default ./results/)
----------------------------
    gtdb_putida_candidate_clusters.csv   one row per candidate species cluster
    gtdb_putida_cluster_genomes.csv      one row per genome in those clusters
"""

import argparse
import gzip
import os
import re
import sys
from pathlib import Path

import pandas as pd

RELEASE = "232"

# GTDB mirrors the metadata table at this path. Verify it resolves before
# trusting --download; GTDB has changed directory layouts between releases.
GTDB_URL = (
    f"https://data.gtdb.ecogenomic.org/releases/release{RELEASE}/"
    f"{RELEASE}.0/bac120_metadata_r{RELEASE}.tsv.gz"
)

# Places the file might already be sitting.
SEARCH_PATHS = [
    f"bac120_metadata_r{RELEASE}.tsv.gz",
    f"bac120_metadata_r{RELEASE}.tsv",
    f"data/bac120_metadata_r{RELEASE}.tsv.gz",
    f"data/gtdb/bac120_metadata_r{RELEASE}.tsv.gz",
    f"raw/bac120_metadata_r{RELEASE}.tsv.gz",
]

# Identifiers worth locating. Confirm the type strain against LPSN before you
# commit; this list is a net, not a claim.
STRAIN_PROBES = {
    "P. putida candidate type strain": ["ATCC 12633", "ATCC12633", "NCIMB 9494",
                                        "NCIMB9494", "DSM 291", "DSM291",
                                        "LMG 2257", "LMG2257"],
    "P. alloputida type strain (Kh7)": ["Kh7", "Kh 7"],
    "KT2440 (the contested one)": ["KT2440", "KT 2440", "KT-2440"],
}


def find_metadata(explicit, allow_download):
    if explicit:
        p = Path(explicit)
        if not p.exists():
            sys.exit(f"No such file: {p}")
        return p
    for cand in SEARCH_PATHS:
        p = Path(cand)
        if p.exists():
            print(f"[found] {p}")
            return p
    if not allow_download:
        sys.exit(
            "Could not find the GTDB metadata table.\n"
            "Pass --metadata PATH, or --download to fetch it.\n"
            f"Expected URL: {GTDB_URL}"
        )
    import urllib.request
    out = Path(f"bac120_metadata_r{RELEASE}.tsv.gz")
    print(f"[download] {GTDB_URL}")
    print("           this is a few hundred MB")
    urllib.request.urlretrieve(GTDB_URL, out)
    return out


def open_table(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
    return header


def pick_column(header, *patterns, required=True, label=""):
    """GTDB renames columns between releases, so match by pattern and report."""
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
        sys.exit(
            f"Could not find a column for {label or patterns[0]}.\n"
            f"Columns present: {', '.join(header)}"
        )
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--metadata", default=None)
    ap.add_argument("--download", action="store_true")
    ap.add_argument("--outdir", default="results/extension")
    args = ap.parse_args()

    path = find_metadata(args.metadata, args.download)
    header = open_table(path)

    col_acc = pick_column(header, r"accession", label="accession")
    col_tax = pick_column(header, r"gtdb_taxonomy", label="gtdb_taxonomy")
    col_rep = pick_column(header, r"gtdb_representative", required=False)
    col_repof = pick_column(header, r"gtdb_genome_representative", required=False)
    col_type = pick_column(header, r".*type_designation.*", required=False)
    col_mat = pick_column(header, r".*type_material.*", required=False)
    col_org = pick_column(header, r"ncbi_organism_name", required=False)
    col_strain = pick_column(header, r"ncbi_strain_identifiers", required=False)
    col_ntax = pick_column(header, r"ncbi_taxonomy$", required=False)
    col_lvl = pick_column(header, r"ncbi_assembly_level", required=False)

    usecols = [c for c in {col_acc, col_tax, col_rep, col_repof, col_type,
                           col_mat, col_org, col_strain, col_ntax,
                           col_lvl} if c]
    print(f"[columns] using: {', '.join(sorted(usecols))}")

    df = pd.read_csv(path, sep="\t", usecols=usecols, dtype=str,
                     low_memory=False)
    print(f"[loaded] {len(df):,} genomes")

    # Species field out of the GTDB taxonomy string.
    df["species"] = (
        df[col_tax].str.split(";").str[-1].str.replace("^s__", "", regex=True)
    )
    df["genus"] = (
        df[col_tax].str.split(";").str[5].str.replace("^g__", "", regex=True)
    )

    # Candidate clusters: anything named putida or alloputida, any genus.
    mask = df["species"].str.contains("putida", case=False, na=False)
    cand = df[mask].copy()

    if cand.empty:
        sys.exit("No species cluster with 'putida' in the name. Check the release.")

    print("\n" + "=" * 72)
    print("CANDIDATE SPECIES CLUSTERS")
    print("=" * 72)

    rows = []
    for sp, grp in cand.groupby("species"):
        rep = ""
        if col_repof:
            reps = grp[col_repof].dropna().unique()
            rep = reps[0] if len(reps) == 1 else "|".join(reps[:3])
        n_type = 0
        type_names = []
        for c in (col_type, col_mat):
            if c:
                hit = grp[grp[c].notna() & ~grp[c].str.lower().isin(
                    ["none", "not type material", "na", ""])]
                n_type += len(hit)
                if col_strain:
                    type_names += hit[col_strain].dropna().tolist()
        n_complete = (
            int(grp[col_lvl].fillna("").str.strip().str.lower()
                .eq("complete genome").sum())
            if col_lvl else -1
        )
        rows.append({
            "species": sp,
            "genus": grp["genus"].mode().iat[0] if not grp["genus"].isna().all() else "",
            "n_genomes": len(grp),
            "n_complete": n_complete,
            "representative": rep,
            "n_type_material": n_type,
            "type_strain_ids": "; ".join(sorted(set(type_names))[:5]),
        })

    summary = pd.DataFrame(rows).sort_values("n_genomes", ascending=False)
    with pd.option_context("display.width", 200, "display.max_colwidth", 40):
        print(summary.to_string(index=False))

    # Where do the strains of interest sit?
    print("\n" + "=" * 72)
    print("STRAIN LOCATIONS  (confirm the type strain against LPSN)")
    print("=" * 72)
    hay_cols = [c for c in (col_strain, col_org, col_ntax) if c]
    for label, probes in STRAIN_PROBES.items():
        found = []
        for probe in probes:
            m = pd.Series(False, index=df.index)
            for c in hay_cols:
                m |= df[c].fillna("").str.contains(re.escape(probe), case=False)
            for _, r in df[m].iterrows():
                found.append((probe, r[col_acc], r["species"],
                              (r[col_org] if col_org else "")))
        print(f"\n{label}")
        if not found:
            print("   no match in this release")
        for probe, acc, sp, org in found[:8]:
            print(f"   {probe:<12} {acc:<20} s__{sp:<28} {org[:40]}")
        if len(found) > 8:
            print(f"   ... and {len(found) - 8} more")

    # Decision gate.
    print("\n" + "=" * 72)
    print("DECISION")
    print("=" * 72)
    print("Pick the cluster that holds the confirmed P. putida type strain.")
    print("A _P or similar suffix marks a split-off cluster, not the named species.")
    print("The survey's >=10 threshold counts COMPLETE genomes, not deposits: its")
    print("pipeline filters to assembly_level == 'Complete Genome' before counting")
    print("(RASR_functions.R lines 82 and 97), and no row of its published")
    print("results_summary.csv has fewer than 10 complete genomes.\n")
    for _, r in summary.iterrows():
        nc, nt = r["n_complete"], r["n_genomes"]
        if nc < 0:
            verdict = "no assembly-level column; cannot judge eligibility"
        elif nc >= 25:
            verdict = "scoreable; n comparable to the pools of 30 used here"
        elif nc >= 10:
            verdict = "scoreable, but state its own n"
        else:
            verdict = "NOT eligible for the survey (<10 complete); heatmap only"
        print(f"  s__{r['species']:<30} complete={nc:<4} total={nt:<5} -> {verdict}")

    # Write outputs.
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    f1 = out / "gtdb_putida_candidate_clusters.csv"
    f2 = out / "gtdb_putida_cluster_genomes.csv"
    summary.to_csv(f1, index=False)
    keep = [c for c in (col_acc, "species", "genus", col_rep, col_repof,
                        col_type, col_mat, col_org, col_strain,
                        col_lvl) if c]
    cand[keep].sort_values(["species", col_acc]).to_csv(f2, index=False)
    print(f"\n[wrote] {f1}")
    print(f"[wrote] {f2}")
    print("\nNext: step 3, pull the accessions for the chosen cluster and dedup")
    print("with the same Mash threshold you used for the other two pools.")


if __name__ == "__main__":
    main()
