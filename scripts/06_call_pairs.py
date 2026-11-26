"""Step 6: decide, for every aligned pair, whether the two chromosomes share an arrangement.

Rule (after D'Iorio and Dewar 2022):
  same arrangement      = at least 80% of each genome aligns AND no flipped stretch >= 50 kb
  different arrangement = at least 80% aligns AND a flipped stretch >= 50 kb exists
  low coverage          = under 80% aligns (set aside, as in the survey)

How a flip is found: whichever strand carries most of the aligned sequence is taken as
"forward". This makes a genome deposited on the opposite strand, or with a different start
point on the circle, count as unchanged (the Task 4 trap). Alignments on the other strand that
sit within 10 kb of each other are merged; a merged block holding >= 50 kb of aligned sequence
is a flip. Blocks touching both ends of the chromosome are joined, since the chromosome is circular.

Deviation from the survey: it oriented genomes using the dnaA gene and measured coverage on
the reference only. Here orientation comes from the alignment itself and coverage must reach
80% on both genomes. The controls (step 4) check that this gives the right answers.

Outputs: results/pairs_<pool>.tsv and results/controls_check.tsv
"""
import os
import sys
import pandas as pd

REPO = os.environ.get("REPO", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
WORK = os.environ.get("WORK", os.path.expanduser("~/work"))
LISTS = os.path.join(REPO, "data", "lists")
RESULTS = os.path.join(REPO, "results")
os.makedirs(RESULTS, exist_ok=True)
MIN_COV = 0.80
MIN_INV = 50_000
MERGE_GAP = 10_000
COLS = ["s1", "e1", "s2", "e2", "len1", "len2", "idy", "lenr", "lenq", "covr", "covq", "tagr", "tagq"]


def union_length(intervals):
    """Total bases covered by a set of (start, end) intervals, overlaps counted once."""
    total, cur_s, cur_e = 0, None, None
    for s, e in sorted(intervals):
        if cur_e is None or s > cur_e + 1:
            if cur_e is not None:
                total += cur_e - cur_s + 1
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    if cur_e is not None:
        total += cur_e - cur_s + 1
    return total


def flipped_blocks(minor, ref_len):
    """Merge minority-strand alignments (sorted by reference position) into blocks.
    Returns a list of aligned-bases-per-block."""
    if minor.empty:
        return []
    blocks = []  # [start, end, aligned_bases]
    for _, r in minor.sort_values("s1").iterrows():
        if blocks and r["s1"] - blocks[-1][1] <= MERGE_GAP:
            blocks[-1][1] = max(blocks[-1][1], r["e1"])
            blocks[-1][2] += r["len1"]
        else:
            blocks.append([r["s1"], r["e1"], r["len1"]])
    # circular chromosome: a flip crossing position 1 shows up as one block at each end
    if len(blocks) > 1 and blocks[0][0] <= MERGE_GAP and ref_len - blocks[-1][1] <= MERGE_GAP:
        blocks[0][2] += blocks[-1][2]
        blocks.pop()
    return [b[2] for b in blocks]


def call_pair(path):
    with open(path) as fh:
        first = fh.readline()
    if first.startswith("#no_alignments"):
        return {"cov_a": 0.0, "cov_b": 0.0, "longest_flip": 0, "verdict": "low_coverage"}
    co = pd.read_csv(path, sep="\t", header=None, names=COLS)
    ref_len, qry_len = int(co["lenr"].iloc[0]), int(co["lenq"].iloc[0])
    cov_a = union_length(zip(co["s1"], co["e1"])) / ref_len
    q_iv = [(min(s, e), max(s, e)) for s, e in zip(co["s2"], co["e2"])]
    cov_b = union_length(q_iv) / qry_len

    co["strand"] = (co["e2"] > co["s2"]).map({True: "+", False: "-"})
    by_strand = co.groupby("strand")["len1"].sum()
    major = by_strand.idxmax()
    minor = co[co["strand"] != major]
    blocks = flipped_blocks(minor, ref_len)
    longest = int(max(blocks)) if blocks else 0

    if min(cov_a, cov_b) < MIN_COV:
        verdict = "low_coverage"
    elif longest >= MIN_INV:
        verdict = "different"
    else:
        verdict = "same"
    return {"cov_a": round(cov_a, 4), "cov_b": round(cov_b, 4), "longest_flip": longest, "verdict": verdict}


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
    res = call_pair(path)
    sp_a, sp_b = species.get(r["A"], ""), species.get(r["B"], "")
    rows.append({"pool": r["pool"], "A": r["A"], "B": r["B"],
                 "species_A": sp_a, "species_B": sp_b,
                 "same_species": (sp_a == sp_b) if r["pool"] != "controls" else "",
                 **res})
calls = pd.DataFrame(rows)

for pool in ("mixed", "alloputida"):
    sub = calls[calls["pool"] == pool]
    sub.to_csv(os.path.join(RESULTS, f"pairs_{pool}.tsv"), sep="\t", index=False)
    print(f"{pool}: {len(sub)} pairs ->", sub["verdict"].value_counts().to_dict())

# Controls must all match their expected answer
ctrl = pd.read_csv(os.path.join(LISTS, "controls.tsv"), sep="\t")
check = calls[calls["pool"] == "controls"].merge(ctrl, left_on="B", right_on="control")
check["pass"] = check["verdict"] == check["expected"]
check[["control", "expected", "verdict", "longest_flip", "cov_a", "cov_b", "pass"]].to_csv(
    os.path.join(RESULTS, "controls_check.tsv"), sep="\t", index=False)
print("\nControls:")
print(check[["control", "expected", "verdict", "longest_flip", "pass"]].to_string(index=False))
if not check["pass"].all():
    sys.exit("\nCONTROL FAILED: fix the pipeline before reading any results.")
print("\nAll controls passed.")
