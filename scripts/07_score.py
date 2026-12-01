"""Step 7: group genomes into genoforms and score each pool.

Replicates Cluster_Genomes() and get_cluster_table() (RASR_functions.R) and the genoform
count in Clustering_script.R from D'Iorio and Dewar (2022), github.com/mdiorio371/RASR.

  1. Start from the genome most similar to all others (highest mean Mash identity).
  2. Every remaining genome collinear with it joins its cluster. Remove that cluster.
  3. Repeat on the genomes left until none remain. Clusters are lettered by size.
  4. For each pair of clusters, take their two most similar members. If those two
     show no inverted block over 10 kb, the later (smaller) cluster was split off by
     low coverage, not an inversion, and is labelled LOC.
  5. genoforms = clusters not labelled LOC.  score = genoforms / genomes.
     LOC genomes stay in the denominator, as in their results_summary.csv
     (P. putida: 31 genoforms / 50 synced genomes = 0.62).

Deviation: after round 1 they pick the next starting genome at random (set.seed(1234));
here it is the genome most similar to the others still left. Identity = 1 - Mash distance.

Main comparison: 100 random subsets of 20 genomes from each pool. Subsets overlap, so
ranges are reported, not p-values. Also reported: the same scores under the stricter
coverage rule from the first run (sensitivity check).

Outputs: results/clusters_<pool>.tsv, results/subsample_scores.csv,
         results/pair_outcomes.csv, results/summary.txt
"""
import io
import os
import random
import subprocess
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

REPO = os.environ.get("REPO", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
WORK = os.environ.get("WORK", os.path.expanduser("~/work"))
SEED = int(os.environ.get("SEED", 469))
CORES = os.environ.get("CORES", "4")
RESULTS = os.path.join(REPO, "results")
os.makedirs(RESULTS, exist_ok=True)
SUBSET_SIZE, N_SUBSETS, N_SHUFFLES = 20, 100, 1000
LETTERS = [chr(65 + i) for i in range(26)] + [a + b for a in map(chr, range(65, 91))
                                                for b in map(chr, range(65, 91))]

# Mash identity between every pair of chromosomes (sketch made in step 3)
sketch = os.path.join(WORK, "mash", "all.msh")
out = subprocess.run(["mash", "dist", "-p", CORES, sketch, sketch],
                     check=True, capture_output=True, text=True).stdout
md = pd.read_csv(io.StringIO(out), sep="\t", header=None, names=["a", "b", "dist", "p", "shared"])
for c in ("a", "b"):
    md[c] = md[c].map(lambda p: os.path.basename(p).replace(".fna", ""))
IDENT = {(a, b): 1 - d for a, b, d in zip(md["a"], md["b"], md["dist"])}


def ident(a, b):
    return IDENT.get((a, b), IDENT.get((b, a), 0.0))


def load_pairs(pool):
    p = pd.read_csv(os.path.join(RESULTS, f"pairs_{pool}.tsv"), sep="\t")
    look = {}
    for r in p.itertuples():
        look[frozenset((r.A, r.B))] = r
    sp = dict(zip(p["A"], p["species_A"])) | dict(zip(p["B"], p["species_B"]))
    return p, look, sp


def genoforms(genomes, look, verdict_col="verdict"):
    """Their Cluster_Genomes() then the LOC relabelling in get_cluster_table()."""
    remaining = sorted(genomes)
    clusters = []
    while remaining:
        if len(remaining) == 1:
            clusters.append(remaining)
            break
        pivot = max(remaining, key=lambda g: (np.mean([ident(g, h) for h in remaining if h != g]), g))
        members = [g for g in remaining if g != pivot
                   and getattr(look[frozenset((pivot, g))], verdict_col) == "collinear"]
        clusters.append([pivot] + sorted(members))
        remaining = [g for g in remaining if g not in clusters[-1]]
    clusters.sort(key=len, reverse=True)            # R order(..., decreasing = T) is stable

    loc = set()
    for i in range(len(clusters)):
        for j in range(i + 1, len(clusters)):
            best = max(((a, b) for a in clusters[i] for b in clusters[j]),
                       key=lambda ab: (ident(*ab), ab))
            if not look[frozenset(best)].inv10:
                loc.add(j)
    labels, k = {}, 0
    for i, c in enumerate(clusters):            # letters run on past LOC, as in their rleid step
        lab = "LOC" if i in loc else LETTERS[k]
        k += i not in loc
        for g in c:
            labels[g] = lab
    return len(clusters) - len(loc), len(clusters), labels


rng = random.Random(SEED)
rows, lines, sens = [], [], []
for pool in ("mixed", "alloputida"):
    pairs, look, sp = load_pairs(pool)
    genomes = sorted(sp)
    n_gf, n_cl, labels = genoforms(genomes, look)
    n_loc = sum(v == "LOC" for v in labels.values())
    pd.DataFrame({"accession": list(labels), "species": [sp[g] for g in labels],
                  "cluster": list(labels.values())}).sort_values("cluster").to_csv(
        os.path.join(RESULTS, f"clusters_{pool}.tsv"), sep="\t", index=False)
    lines.append(f"{pool} full pool: {n_gf} genoforms / {len(genomes)} genomes = {n_gf / len(genomes):.3f}  "
                 f"({n_cl} clusters, {n_cl - n_gf} labelled LOC holding {n_loc} genomes)")
    s_gf, _, _ = genoforms(genomes, look, "verdict_strict")
    sens.append(f"{pool} full pool, strict coverage rule: {s_gf / len(genomes):.3f}")

    comparable = pairs[pairs["verdict"] != "low_coverage"]
    if len(comparable):
        rate = (comparable["verdict"] == "inverted").mean()
        lines.append(f"{pool}: {rate:.3f} of comparable pairs are inverted "
                     f"({(comparable['verdict'] == 'inverted').sum()} of {len(comparable)})")

    for i in range(N_SUBSETS):
        pick = rng.sample(genomes, min(SUBSET_SIZE, len(genomes)))
        g, c, _ = genoforms(pick, look)
        gs, _, _ = genoforms(pick, look, "verdict_strict")
        rows.append({"pool": pool, "subset": i + 1, "score": g / len(pick), "genoforms": g,
                     "clusters": c, "genomes": len(pick), "n_species": len({sp[x] for x in pick}),
                     "score_strict": gs / len(pick)})

scores = pd.DataFrame(rows)
scores.to_csv(os.path.join(RESULTS, "subsample_scores.csv"), index=False)
for pool, d in scores.groupby("pool", sort=False):
    lo, med, hi = np.percentile(d["score"], [2.5, 50, 97.5])
    lines.append(f"{pool} subsets of {SUBSET_SIZE}: median {med:.3f}, middle 95% {lo:.3f}-{hi:.3f}")
    slo, smed, shi = np.percentile(d["score_strict"], [2.5, 50, 97.5])
    sens.append(f"{pool} subsets, strict coverage rule: median {smed:.3f}, middle 95% {slo:.3f}-{shi:.3f}")

# Does mixing in more species raise the score?
mixed = scores[scores["pool"] == "mixed"]
if mixed["n_species"].nunique() > 1:
    rho, _ = spearmanr(mixed["n_species"], mixed["score"])
    lines.append(f"mixed subsets: Spearman rho (species count vs score) = {rho:.3f} "
                 "(descriptive only; subsets overlap)")

# What happens to pairs within vs between species?
outcomes = []
for pool in ("mixed", "alloputida"):
    p = pd.read_csv(os.path.join(RESULTS, f"pairs_{pool}.tsv"), sep="\t")
    p["between"] = ~p["same_species"].astype(bool)
    outcomes.append(p.groupby(["verdict", "between"]).size().rename("n").reset_index().assign(pool=pool))
outcomes = pd.concat(outcomes)[["pool", "verdict", "between", "n"]]
outcomes.to_csv(os.path.join(RESULTS, "pair_outcomes.csv"), index=False)
mixed_pairs = pd.read_csv(os.path.join(RESULTS, "pairs_mixed.tsv"), sep="\t")
tab = (mixed_pairs.assign(between=~mixed_pairs["same_species"].astype(bool))
       .groupby(["verdict", "between"]).size().unstack(fill_value=0))
lines.append("mixed pairs by verdict (columns: between species False/True):\n" + tab.to_string())

_, _, sp = load_pairs("mixed")
names = sorted(sp)
base = np.mean([sp[a] != sp[b] for a, b in zip(mixed_pairs["A"], mixed_pairs["B"])])
lines.append(f"mixed: share of all pairs that are between species = {base:.3f}")
for v in ("low_coverage", "inverted"):
    sub = mixed_pairs[mixed_pairs["verdict"] == v]
    if sub.empty:
        lines.append(f"mixed: no '{v}' pairs, shuffle test skipped")
        continue

    def stat(lab):
        return np.mean([lab[a] != lab[b] for a, b in zip(sub["A"], sub["B"])])

    obs, labs, null = stat(sp), [sp[g] for g in names], []
    for _ in range(N_SHUFFLES):
        rng.shuffle(labs)
        null.append(stat(dict(zip(names, labs))))
    p = (1 + sum(x >= obs for x in null)) / (1 + N_SHUFFLES)
    lines.append(f"mixed: share of '{v}' pairs that are between species = {obs:.3f} "
                 f"(label-shuffle p = {p:.4f}, one-sided, {N_SHUFFLES} shuffles)")

text = "\n".join(lines + ["", "Sensitivity check (80% of each genome covered):"] + sens)
open(os.path.join(RESULTS, "summary.txt"), "w").write(text + "\n")
print(text)
