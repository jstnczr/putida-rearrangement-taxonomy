"""Step 7: score each genome set and run the two supporting checks.

Score (as in D'Iorio and Dewar 2022): number of distinct chromosome arrangements divided by
the number of genomes. Genomes linked by "same arrangement" verdicts form one arrangement
(connected groups). Genomes that reach 80% coverage with no other genome in the subset cannot
be placed and are left out of both counts.

  1. Main comparison: 100 random subsets of 20 genomes from each pool, scored the same way.
  2. More species, higher score? For each mixed subset, the number of GTDB species in it.
  3. Where do flips happen? Among mixed-pool pairs with enough coverage, the share of
     "different" pairs that are between species, compared against 1,000 label shuffles.

Subsets overlap, so no p-value is computed for the main comparison: report the ranges.

Outputs: results/subsample_scores.csv, results/flip_species.csv,
         results/flip_permutations.csv, results/summary.txt
"""
import os
import random
import networkx as nx
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

REPO = os.environ.get("REPO", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SEED = int(os.environ.get("SEED", 469))
RESULTS = os.path.join(REPO, "results")
os.makedirs(RESULTS, exist_ok=True)
SUBSET_SIZE = 20
N_SUBSETS = 100
N_SHUFFLES = 1000


def score(genomes, pairs):
    """Arrangements per genome for a set of genomes."""
    g = set(genomes)
    sub = pairs[pairs["A"].isin(g) & pairs["B"].isin(g)]
    usable = sub[sub["verdict"] != "low_coverage"]
    placed = set(usable["A"]) | set(usable["B"])
    if not placed:
        return np.nan, 0, 0
    graph = nx.Graph()
    graph.add_nodes_from(placed)
    same = usable[usable["verdict"] == "same"]
    graph.add_edges_from(zip(same["A"], same["B"]))
    n_arr = nx.number_connected_components(graph)
    return n_arr / len(placed), n_arr, len(placed)


rng = random.Random(SEED)
rows, lines = [], []
for pool in ("mixed", "alloputida"):
    pairs = pd.read_csv(os.path.join(RESULTS, f"pairs_{pool}.tsv"), sep="\t")
    sp = dict(zip(pairs["A"], pairs["species_A"])) | dict(zip(pairs["B"], pairs["species_B"]))
    genomes = sorted(sp)
    full, n_arr, n_placed = score(genomes, pairs)
    lines.append(f"{pool} full pool: {n_arr} arrangements / {n_placed} placed genomes "
                 f"= {full:.3f}  ({len(genomes)} genomes in pool)")
    for i in range(N_SUBSETS):
        pick = rng.sample(genomes, min(SUBSET_SIZE, len(genomes)))
        s, a, p = score(pick, pairs)
        rows.append({"pool": pool, "subset": i + 1, "score": s, "arrangements": a,
                     "placed_genomes": p, "n_species": len({sp[x] for x in pick})})

scores = pd.DataFrame(rows)
scores.to_csv(os.path.join(RESULTS, "subsample_scores.csv"), index=False)
for pool, d in scores.groupby("pool"):
    lo, med, hi = np.nanpercentile(d["score"], [2.5, 50, 97.5])
    lines.append(f"{pool} subsets of {SUBSET_SIZE}: median {med:.3f}, middle 95% {lo:.3f}-{hi:.3f}")

# Check 2: species count vs score in the mixed subsets
mixed = scores[scores["pool"] == "mixed"].dropna(subset=["score"])
if mixed["n_species"].nunique() > 1:
    rho, _ = spearmanr(mixed["n_species"], mixed["score"])
    lines.append(f"mixed subsets: Spearman rho (species count vs score) = {rho:.3f} "
                 "(descriptive only; subsets overlap)")
else:
    lines.append("mixed subsets: every subset has the same species count, check 2 not possible")

# Check 3: are flips concentrated between species?
pairs = pd.read_csv(os.path.join(RESULTS, "pairs_mixed.tsv"), sep="\t")
cov = pairs[pairs["verdict"] != "low_coverage"].copy()
table = (pairs.assign(between=~pairs["same_species"].astype(bool))
              .groupby(["verdict", "between"]).size().unstack(fill_value=0))
table.to_csv(os.path.join(RESULTS, "flip_species.csv"))
lines.append("mixed pairs by verdict (columns: between species False/True):\n" + table.to_string())

if len(cov) and (cov["verdict"] == "different").any():
    sp = dict(zip(pairs["A"], pairs["species_A"])) | dict(zip(pairs["B"], pairs["species_B"]))
    genomes = sorted(sp)

    def stat(labels):
        diff = cov[cov["verdict"] == "different"]
        return np.mean([labels[a] != labels[b] for a, b in zip(diff["A"], diff["B"])])

    observed = stat(sp)
    labels = [sp[g] for g in genomes]
    null = []
    for _ in range(N_SHUFFLES):
        rng.shuffle(labels)
        null.append(stat(dict(zip(genomes, labels))))
    p = (1 + sum(x >= observed for x in null)) / (1 + N_SHUFFLES)
    pd.DataFrame({"shuffled_share_between": null}).to_csv(
        os.path.join(RESULTS, "flip_permutations.csv"), index=False)
    all_between = np.mean([sp[a] != sp[b] for a, b in zip(cov["A"], cov["B"])])
    lines.append(f"mixed: share of all comparable pairs that are between species = {all_between:.3f}")
    lines.append(f"mixed: share of 'different' pairs that are between species = {observed:.3f} "
                 f"(label-shuffle p = {p:.4f}, {N_SHUFFLES} shuffles)")
else:
    lines.append("mixed: no 'different' pairs with enough coverage, check 3 not possible")

text = "\n".join(lines)
open(os.path.join(RESULTS, "summary.txt"), "w").write(text + "\n")
print(text)
