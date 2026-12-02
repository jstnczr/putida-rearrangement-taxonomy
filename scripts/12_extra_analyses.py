"""Step 12: two follow-up analyses built on the pair calls from step 6.

A. Dose-response (poster Figure S1). Take the 12 P. alloputida genomes and the 18
   other-species genomes in the mixed pool. For k = 0 to 12, draw groups of 12 genomes:
   k other-species genomes plus (12 - k) P. alloputida genomes, 100 random groups per k.
   Score each group with the survey method (genoforms / genomes). If mixing species is
   what raises the score, the score should climb as k goes up.

B. Coverage cutoff sweep (poster Figure 2b). The survey calls a pair comparable only if
   at least 80% of the two genomes align. Re-call every pair at cutoffs from 60% to 95%
   (inversion rule unchanged) and re-score both pools on 100 subsets of 20. This shows
   whether the gap between the two sets depends on the 80% choice.

Clustering, pivot choice and the LOC rule are imported unchanged from step 7.
Mash identities are read from results/mash_dist.tsv if present (written by
`mash dist ~/work/mash/all.msh ~/work/mash/all.msh`), otherwise computed from the sketch.

Outputs: results/dose_response.csv, results/cutoff_sweep.csv, results/extra_summary.txt
"""
import io
import os
import random
import subprocess
import numpy as np
import pandas as pd

REPO = os.environ.get("REPO", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
WORK = os.environ.get("WORK", os.path.expanduser("~/work"))
SEED = int(os.environ.get("SEED", 469))
CORES = os.environ.get("CORES", "4")
RESULTS = os.path.join(REPO, "results")
GROUP, N_DRAWS, SUBSET_SIZE, N_SUBSETS = 12, 100, 20, 100
CUTOFFS = [0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95]
FOCAL = "Aquipseudomonas alloputida"

# --- Mash identity, as in step 7 ------------------------------------------------------
cached = os.path.join(RESULTS, "mash_dist.tsv")
if os.path.exists(cached):
    text = open(cached).read()
else:
    text = subprocess.run(["mash", "dist", "-p", CORES, os.path.join(WORK, "mash", "all.msh"),
                           os.path.join(WORK, "mash", "all.msh")],
                          check=True, capture_output=True, text=True).stdout
md = pd.read_csv(io.StringIO(text), sep="\t", header=None, names=["a", "b", "dist", "p", "shared"])
for c in ("a", "b"):
    md[c] = md[c].map(lambda p: os.path.basename(p).replace(".fna", ""))
IDENT = {(a, b): 1 - d for a, b, d in zip(md["a"], md["b"], md["dist"])}


def ident(a, b):
    return IDENT.get((a, b), IDENT.get((b, a), 0.0))


LETTERS = [chr(65 + i) for i in range(26)] + [a + b for a in map(chr, range(65, 91))
                                                for b in map(chr, range(65, 91))]


def genoforms(genomes, look, verdict_col="verdict"):
    """Same as step 7: greedy star clustering from the Mash-central pivot, then LOC rule."""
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
    clusters.sort(key=len, reverse=True)
    loc = set()
    for i in range(len(clusters)):
        for j in range(i + 1, len(clusters)):
            best = max(((a, b) for a in clusters[i] for b in clusters[j]),
                       key=lambda ab: (ident(*ab), ab))
            if not look[frozenset(best)].inv10:
                loc.add(j)
    return len(clusters) - len(loc)


def load(pool):
    p = pd.read_csv(os.path.join(RESULTS, f"pairs_{pool}.tsv"), sep="\t")
    sp = dict(zip(p["A"], p["species_A"])) | dict(zip(p["B"], p["species_B"]))
    return p, sp


def lookup(p):
    return {frozenset((r.A, r.B)): r for r in p.itertuples()}


def recall(p, cutoff):
    """Survey rule: under the cutoff = low coverage; else inverted if any block over 50 kb."""
    v = np.where(p["cov"] < cutoff, "low_coverage",
                 np.where(p["inv50"].astype(bool), "inverted", "collinear"))
    return p.assign(verdict=v)


lines = []

# Check that the re-call reproduces step 6 at the survey's 80% cutoff
for pool in ("mixed", "alloputida"):
    p, _ = load(pool)
    agree = (recall(p, 0.80)["verdict"] == p["verdict"]).mean()
    lines.append(f"{pool}: re-call at 80% matches step 6 for {agree:.1%} of pairs")

# --- A. Dose-response -----------------------------------------------------------------
rng = random.Random(SEED)
p, sp = load("mixed")
look = lookup(p)
focal = sorted(g for g in sp if sp[g] == FOCAL)
other = sorted(g for g in sp if sp[g] != FOCAL)
rows = []
for k in range(0, min(GROUP, len(other)) + 1):
    if GROUP - k > len(focal):
        continue
    for d in range(N_DRAWS):
        pick = rng.sample(other, k) + rng.sample(focal, GROUP - k)
        g = genoforms(pick, look)
        rows.append({"n_other": k, "draw": d + 1, "genoforms": g, "genomes": GROUP,
                     "score": g / GROUP, "n_species": len({sp[x] for x in pick})})
dose = pd.DataFrame(rows)
dose.to_csv(os.path.join(RESULTS, "dose_response.csv"), index=False)
lines.append(f"\nDose-response: groups of {GROUP} from the mixed pool "
             f"({len(focal)} P. alloputida, {len(other)} other-species genomes), {N_DRAWS} draws per step")
for k, d in dose.groupby("n_other"):
    lo, med, hi = np.percentile(d["score"], [2.5, 50, 97.5])
    lines.append(f"  {k:2d} other-species genomes: median {med:.3f}, middle 95% {lo:.3f}-{hi:.3f}")

# --- B. Coverage cutoff sweep ---------------------------------------------------------
rows = []
for pool in ("mixed", "alloputida"):
    p, sp = load(pool)
    genomes = sorted(sp)
    subsets = [random.Random(SEED + i).sample(genomes, min(SUBSET_SIZE, len(genomes)))
               for i in range(N_SUBSETS)]       # same subsets at every cutoff
    for c in CUTOFFS:
        q = recall(p, c)
        look = lookup(q)
        full = genoforms(genomes, look) / len(genomes)
        comp = q[q["verdict"] != "low_coverage"]
        for i, pick in enumerate(subsets):
            rows.append({"pool": pool, "cutoff": c, "subset": i + 1,
                         "score": genoforms(pick, look) / len(pick), "full_pool_score": full,
                         "low_coverage_share": (q["verdict"] == "low_coverage").mean(),
                         "inverted_share_comparable": (comp["verdict"] == "inverted").mean()
                         if len(comp) else np.nan})
sweep = pd.DataFrame(rows)
sweep.to_csv(os.path.join(RESULTS, "cutoff_sweep.csv"), index=False)
lines.append("\nCoverage cutoff sweep (subsets of 20; full-pool score in brackets):")
for (pool, c), d in sweep.groupby(["pool", "cutoff"], sort=False):
    lo, med, hi = np.percentile(d["score"], [2.5, 50, 97.5])
    lines.append(f"  {pool:10s} {c:.0%}: median {med:.3f}, middle 95% {lo:.3f}-{hi:.3f} "
                 f"[{d['full_pool_score'].iloc[0]:.3f}]; pairs under cutoff "
                 f"{d['low_coverage_share'].iloc[0]:.1%}")

text = "\n".join(lines)
open(os.path.join(RESULTS, "extra_summary.txt"), "w").write(text + "\n")
print(text)
