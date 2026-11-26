"""Step 6: decide, for every aligned pair, whether the two chromosomes are collinear.

Replicates colinear_delta(), filter_delta() and read_delta() from D'Iorio and Dewar
(2022), github.com/mdiorio371/RASR, file RASR_functions.R.

  coverage  = mean(ref bases covered, query bases covered) / mean(ref length, query length)
  collinear = coverage >= 0.80 AND no minus-strand block longer than 50 kb

Blocks (their filter_delta): alignments are read in reference order and merged while
they stay on one strand, the gap to the previous alignment on that strand stays under
10 kb on both genomes, and the distance from the diagonal shifts by under 50 kb.
A block is kept if its summed alignment length is over the minimum (50 kb for the
collinearity call, 10 kb for the LOC check used in step 7).

Deviation: their genomes are rotated onto dnaA before alignment, which fixes strand and
start point. Here the strand carrying most aligned sequence is taken as forward. The
controls (step 4) check this gives the right answer for flipped and rotated genomes.

Also reported, as a sensitivity check: the stricter rule from this project's first run
(at least 80% of EACH genome covered).

Outputs: results/pairs_<pool>.tsv and results/controls_check.tsv
"""
import math
import os
import sys
import pandas as pd

REPO = os.environ.get("REPO", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
WORK = os.environ.get("WORK", os.path.expanduser("~/work"))
LISTS = os.path.join(REPO, "data", "lists")
RESULTS = os.path.join(REPO, "results")
os.makedirs(RESULTS, exist_ok=True)

MIN_COV = 0.80          # colinear_delta: cov_prop < 0.8 -> not collinear
MIN_INV = 50_000        # colinear_delta calls filter_delta(minlen = 5e4)
MIN_INV_LOC = 10_000    # low_cov_or_inverted calls filter_delta() with default minlen = 1e4
MAX_GAP = 10_000        # filter_delta default maxgap = 1e4
X_DIST_DIFF = 50_000    # filter_delta default X_dist_diff = 5e4
COLS = ["rs", "re", "qs", "qe", "len1", "len2", "idy", "rlen", "qlen", "covr", "covq", "tagr", "tagq"]


def union_width(starts, ends):
    """Bases covered by intervals, overlaps counted once (IRanges reduce + width)."""
    total, cs, ce = 0, None, None
    for s, e in sorted(zip(starts, ends)):
        if ce is None or s > ce + 1:
            if ce is not None:
                total += ce - cs + 1
            cs, ce = s, e
        else:
            ce = max(ce, e)
    if ce is not None:
        total += ce - cs + 1
    return total


def add_derived(co):
    """Columns their read_delta() adds: strand, meanlen, X_dist."""
    co = co.copy()
    co["strand"] = (co["qe"] - co["qs"] > 0).map({True: "+", False: "-"})
    rcov = (co["re"] - co["rs"] + 1).abs()
    qcov = (co["qe"] - co["qs"] + 1).abs()
    co["meanlen"] = ((rcov + qcov) / 2).apply(math.ceil)
    plus = co["strand"] == "+"
    co["X_dist"] = 0.0
    co.loc[plus, "X_dist"] = ((co.loc[plus, "rs"] - co.loc[plus, "qs"]) / math.sqrt(2)).abs()
    co.loc[~plus, "X_dist"] = ((co.loc[~plus, "qs"] + co.loc[~plus, "rs"] - co.loc[~plus, "qlen"])
                               / math.sqrt(2)).abs()
    return co


def blocks(co, minlen):
    """First pass of their filter_delta(): merge alignments into blocks, keep those over minlen.
    (The second pass only merges kept blocks further; it never removes a minus-strand block,
    so it cannot change the collinearity call and is skipped.)"""
    if co.empty:
        return co
    df = co.reset_index(drop=True).copy()
    g = df.groupby("strand", sort=False)
    prev_qe, prev_re = g["qe"].shift(1), g["re"].shift(1)
    qgap = (df["qs"] - prev_qe).fillna(0)          # lag(default = first value) -> gap 0
    rgap = (df["rs"] - prev_re).fillna(0)
    qgap = qgap.where(df["strand"] == "+", -qgap)
    up = (qgap >= MAX_GAP).astype(int).cumsum()
    down = (qgap <= -MAX_GAP).astype(int).cumsum()
    refg = (rgap.abs() >= MAX_GAP).astype(int).cumsum()
    xdd = df["X_dist"] - df["X_dist"].shift(1, fill_value=0)
    xdf = (xdd.abs() >= X_DIST_DIFF).astype(int).cumsum()
    key = list(zip(df["strand"], up, down, refg, xdf))
    rle, last = [], None
    for k in key:                                    # data.table::rleid
        if k != last:
            rle.append((rle[-1] + 1) if rle else 1)
            last = k
        else:
            rle.append(rle[-1])
    df["block"] = rle
    out = df.groupby(["block", "strand"], sort=True).agg(
        meanlen=("meanlen", "sum"), rs=("rs", "min"), re=("re", "max")).reset_index()
    return out[out["meanlen"] > minlen]


def call_pair(path):
    with open(path) as fh:
        if fh.readline().startswith("#no_alignments"):
            return {"cov": 0.0, "cov_ref": 0.0, "cov_qry": 0.0, "cov_min": 0.0,
                    "flipped": False, "longest_inv": 0, "inv50": False, "inv10": False,
                    "verdict": "low_coverage", "verdict_strict": "low_coverage"}
    co = pd.read_csv(path, sep="\t", header=None, names=COLS)
    rlen, qlen = int(co["rlen"].iloc[0]), int(co["qlen"].iloc[0])

    # Orientation (deviation from dnaA sync): majority strand = forward
    co = add_derived(co)
    by = co.groupby("strand")["meanlen"].sum()
    flipped = by.get("-", 0) > by.get("+", 0)
    if flipped:
        co["qs"], co["qe"] = qlen - co["qs"] + 1, qlen - co["qe"] + 1
        co = add_derived(co)
    co = co.sort_values(["rs", "re"], kind="stable")

    ref_cov = union_width(co["rs"], co["re"])
    qry_cov = union_width(co[["qs", "qe"]].min(axis=1), co[["qs", "qe"]].max(axis=1))
    cov = round(((ref_cov + qry_cov) / 2) / ((rlen + qlen) / 2), 3)
    cov_min = min(ref_cov / rlen, qry_cov / qlen)

    b50, b10 = blocks(co, MIN_INV), blocks(co, MIN_INV_LOC)
    minus50 = b50[b50["strand"] == "-"]
    inv50 = not minus50.empty
    inv10 = not b10[b10["strand"] == "-"].empty
    longest = int(minus50["meanlen"].max()) if inv50 else 0

    def verdict(c):
        return "low_coverage" if c < MIN_COV else ("inverted" if inv50 else "collinear")

    return {"cov": cov, "cov_ref": round(ref_cov / rlen, 4), "cov_qry": round(qry_cov / qlen, 4),
            "cov_min": round(cov_min, 4), "flipped": bool(flipped), "longest_inv": longest,
            "inv50": inv50, "inv10": inv10,
            "verdict": verdict(cov), "verdict_strict": verdict(cov_min)}


pairs = pd.read_csv(os.path.join(LISTS, "pairs.tsv"), sep="\t")
species = {}
for pool in ("mixed", "alloputida"):
    p = pd.read_csv(os.path.join(LISTS, f"pool_{pool}.tsv"), sep="\t")
    species.update(dict(zip(p["file_accession"], p["gtdb_species"])))

rows = []
for _, r in pairs.iterrows():
    path = os.path.join(WORK, "coords", r["pool"], f"{r['A']}__{r['B']}.coords")
    if not os.path.exists(path):
        sys.exit(f"Missing alignment: {path}. Rerun step 5.")
    sp_a, sp_b = species.get(r["A"], ""), species.get(r["B"], "")
    rows.append({"pool": r["pool"], "A": r["A"], "B": r["B"],
                 "species_A": sp_a, "species_B": sp_b,
                 "same_species": (sp_a == sp_b) if r["pool"] != "controls" else "",
                 **call_pair(path)})
calls = pd.DataFrame(rows)

for pool in ("mixed", "alloputida"):
    sub = calls[calls["pool"] == pool]
    sub.to_csv(os.path.join(RESULTS, f"pairs_{pool}.tsv"), sep="\t", index=False)
    print(f"{pool}: {len(sub)} pairs ->", sub["verdict"].value_counts().to_dict())
    print(f"  strict rule (80% of each genome) ->", sub["verdict_strict"].value_counts().to_dict())

# Controls must all match their expected answer
ctrl = pd.read_csv(os.path.join(LISTS, "controls.tsv"), sep="\t")
ctrl["expected_verdict"] = ctrl["expected"].map({"same": "collinear", "different": "inverted"})
check = calls[calls["pool"] == "controls"].merge(ctrl, left_on="B", right_on="control")
check["pass"] = check["verdict"] == check["expected_verdict"]
check[["control", "expected_verdict", "verdict", "longest_inv", "cov", "flipped", "pass"]].to_csv(
    os.path.join(RESULTS, "controls_check.tsv"), sep="\t", index=False)
print("\nControls:")
print(check[["control", "expected_verdict", "verdict", "longest_inv", "cov", "pass"]].to_string(index=False))
if not check["pass"].all():
    sys.exit("\nCONTROL FAILED: fix the pipeline before reading any results.")
print("\nAll controls passed.")
