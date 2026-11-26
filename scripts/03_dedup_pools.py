"""Step 3: remove near-identical genomes and draw the two pools of 30.

Near-identical = Mash distance <= 0.0002 (about 99.98% identity), which catches
resequenced copies of the same strain (e.g. the many KT2440 copies).
One genome is kept per cluster: GCF before GCA, then the oldest accession.
Chromosomes outside 4-8 Mb are dropped as likely incomplete or wrong.

Outputs:
  data/lists/dedup_log.tsv     every genome and why it was kept or dropped
  data/lists/pool_mixed.tsv    30 genomes drawn from the mixed set
  data/lists/pool_alloputida.tsv
"""
import io
import os
import random
import subprocess
import sys
import pandas as pd

REPO = os.environ.get("REPO", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
WORK = os.environ.get("WORK", os.path.expanduser("~/work"))
SEED = int(os.environ.get("SEED", 469))
CORES = os.environ.get("CORES", "4")
LISTS = os.path.join(REPO, "data", "lists")
CHROM = os.path.join(WORK, "chrom")
MASH_DIR = os.path.join(WORK, "mash")
DIST_CUTOFF = 0.0002
POOL_SIZE = 30
MIN_BP, MAX_BP = 4_000_000, 8_000_000

cand = pd.read_csv(os.path.join(LISTS, "candidates.tsv"), sep="\t", dtype={"key": str})
dl = pd.read_csv(os.path.join(LISTS, "download_log.tsv"), sep="\t")

# Map each genome (by key) to the downloaded accession and its chromosome length
cand["key"] = cand["key"].astype(str)
dl["key"] = dl["accession"].str.split("_", n=1).str[1].str.split(".").str[0]
dl = dl.rename(columns={"accession": "file_accession"})
cand = cand.merge(dl[["key", "file_accession", "chromosome_bp", "status"]], on="key", how="left")

log = []
ok = cand["status"] == "ok"
for _, r in cand[~ok].iterrows():
    log.append({**r, "kept": False, "reason": "not_downloaded"})
cand = cand[ok].copy()
cand["chromosome_bp"] = cand["chromosome_bp"].astype(int)
bad = ~cand["chromosome_bp"].between(MIN_BP, MAX_BP)
for _, r in cand[bad].iterrows():
    log.append({**r, "kept": False, "reason": "chromosome_size_outside_4-8Mb"})
cand = cand[~bad].copy()

# Mash distances between every pair of remaining genomes
os.makedirs(MASH_DIR, exist_ok=True)
files = sorted({os.path.join(CHROM, f"{a}.fna") for a in cand["file_accession"]})
with open(os.path.join(MASH_DIR, "files.txt"), "w") as fh:
    fh.write("\n".join(files) + "\n")
sketch = os.path.join(MASH_DIR, "all")
subprocess.run(["mash", "sketch", "-p", CORES, "-s", "10000", "-o", sketch,
                "-l", os.path.join(MASH_DIR, "files.txt")], check=True, capture_output=True)
out = subprocess.run(["mash", "dist", "-p", CORES, sketch + ".msh", sketch + ".msh"],
                     check=True, capture_output=True, text=True).stdout
dist = pd.read_csv(io.StringIO(out), sep="\t", header=None,
                   names=["a", "b", "dist", "p", "shared"])
for c in ("a", "b"):
    dist[c] = dist[c].map(lambda p: os.path.basename(p).replace(".fna", ""))
close = dist[(dist["dist"] <= DIST_CUTOFF) & (dist["a"] < dist["b"])]


def rank(acc):
    """Lower is preferred: GCF first, then the oldest (lowest-numbered) accession."""
    return (0 if acc.startswith("GCF_") else 1, acc.split("_", 1)[1])


pools = {}
for set_name in ("mixed", "alloputida"):
    members = cand[cand["set"] == set_name]
    accs = set(members["file_accession"])
    # union-find clusters of near-identical genomes, within this set only
    parent = {a: a for a in accs}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for _, r in close.iterrows():
        if r["a"] in accs and r["b"] in accs:
            parent[find(r["a"])] = find(r["b"])
    clusters = {}
    for a in accs:
        clusters.setdefault(find(a), []).append(a)
    keep = {min(c, key=rank) for c in clusters.values()}

    for _, r in members.iterrows():
        kept = r["file_accession"] in keep
        log.append({**r, "kept": kept, "reason": "kept" if kept else "near_identical_duplicate"})

    unique = members[members["file_accession"].isin(keep)].sort_values("file_accession")
    rng = random.Random(SEED)
    n = min(POOL_SIZE, len(unique))
    if n < POOL_SIZE:
        print(f"WARNING: only {n} unique genomes in the {set_name} set (wanted {POOL_SIZE})")
    pick = rng.sample(list(unique["file_accession"]), n)
    pool = unique[unique["file_accession"].isin(pick)].sort_values("file_accession")
    pool.to_csv(os.path.join(LISTS, f"pool_{set_name}.tsv"), sep="\t", index=False)
    pools[set_name] = pool
    print(f"{set_name}: {len(members)} genomes, {len(unique)} after removing duplicates, pool of {n}")
    print("  GTDB species in pool:", pool["gtdb_species"].value_counts().to_dict())

pd.DataFrame(log).to_csv(os.path.join(LISTS, "dedup_log.tsv"), sep="\t", index=False)
