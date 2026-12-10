#!/usr/bin/env python3
"""
18_build_tree.py   (step 6)

Builds the ordering for the heatmap's rows and columns from Mash distances.

Outputs a square distance matrix and a Newick file. The Newick is a DISTANCE
DENDROGRAM, not a phylogeny. Label it that way in the caption. If you want a
real phylogeny, run GTDB-Tk's bac120 marker set instead and point script 19 at
that Newick with --tree; the rest of the pipeline is unchanged. The commands
are in the comments at the bottom of this file.

Usage
-----
  python 18_build_tree.py --manifest results/extension/genome_manifest.csv
  python 18_build_tree.py --manifest ... --method average

Requires: mash on PATH; scipy.
"""

import argparse
import subprocess
import sys
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, to_tree
from scipy.spatial.distance import squareform

MASH_SKETCH_SIZE = 10000
MASH_KMER = 21


def to_newick(node, labels, parent_height=None):
    """scipy tree -> Newick string with branch lengths."""
    if parent_height is None:
        parent_height = node.dist
    length = max(parent_height - node.dist, 0.0)
    if node.is_leaf():
        return f"{labels[node.id]}:{length:.6f}"
    left = to_newick(node.get_left(), labels, node.dist)
    right = to_newick(node.get_right(), labels, node.dist)
    return f"({left},{right}):{length:.6f}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--outdir", default=None)
    ap.add_argument("--method", default="average",
                    help="scipy linkage method: average (UPGMA), complete, ward")
    args = ap.parse_args()

    if not shutil.which("mash"):
        sys.exit("mash not on PATH.")

    outdir = Path(args.outdir) if args.outdir else Path(args.manifest).parent
    outdir.mkdir(parents=True, exist_ok=True)

    man = pd.read_csv(args.manifest)
    if "kept_after_dedup" in man.columns:
        man = man[man["kept_after_dedup"].astype(str).str.lower().isin(
            ("true", "1", "yes"))]
    man = man[man["genome_path"].astype(str).str.len() > 0]
    paths = dict(zip(man["ncbi_accession"], man["genome_path"]))
    accs = sorted(paths)
    print(f"[set] {len(accs)} genomes")

    lst = outdir / "_tree_input.txt"
    lst.write_text("\n".join(paths[a] for a in accs) + "\n")
    sketch = outdir / "tree_sketch"
    subprocess.run(["mash", "sketch", "-s", str(MASH_SKETCH_SIZE),
                    "-k", str(MASH_KMER), "-l", str(lst), "-o", str(sketch)],
                   check=True, capture_output=True)
    res = subprocess.run(["mash", "dist", f"{sketch}.msh", f"{sketch}.msh"],
                         check=True, capture_output=True, text=True)

    idx = {a: i for i, a in enumerate(accs)}
    D = np.zeros((len(accs), len(accs)))
    for line in res.stdout.splitlines():
        f = line.split("\t")
        if len(f) < 3:
            continue
        a, b = Path(f[0]).stem, Path(f[1]).stem
        if a in idx and b in idx:
            D[idx[a], idx[b]] = float(f[2])
    D = (D + D.T) / 2
    np.fill_diagonal(D, 0.0)

    dm = pd.DataFrame(D, index=accs, columns=accs)
    f_mat = outdir / "mash_distance_matrix.tsv"
    dm.to_csv(f_mat, sep="\t")
    print(f"[wrote] {f_mat}")

    Z = linkage(squareform(D, checks=False), method=args.method)
    tree = to_tree(Z)
    nwk = to_newick(tree, accs) + ";"
    f_nwk = outdir / "mash_dendrogram.newick"
    f_nwk.write_text(nwk + "\n")
    print(f"[wrote] {f_nwk}   (distance dendrogram, method={args.method})")

    # Sanity: do the GTDB species come out as blocks?
    sp = man.set_index("ncbi_accession")["gtdb_species"].to_dict()
    from scipy.cluster.hierarchy import fcluster
    for k in (2, 3, 4, 5):
        cl = fcluster(Z, k, criterion="maxclust")
        tab = pd.crosstab(pd.Series([sp.get(a, "?") for a in accs], name="species"),
                          pd.Series(cl, name=f"k={k}"))
        keep = tab.loc[tab.sum(axis=1).sort_values(ascending=False).index[:6]]
        print(f"\n[check] cutting the tree at k={k}:")
        print(keep.to_string())
    print("\nIf the GTDB species fall into clean blocks here, the clustering is")
    print("recovering species boundaries without being told the labels, which is")
    print("the point. If they do not, say so rather than forcing the ordering.")
    print("\n[next] Rscript 19_heatmap.R --manifest " + str(args.manifest))


if __name__ == "__main__":
    main()

# ---------------------------------------------------------------------------
# For a real phylogeny instead of a distance dendrogram:
#
#   gtdbtk identify --genome_dir data/extension_genomes --out_dir gtdbtk_out \
#          --extension fna --cpus 8
#   gtdbtk align --identify_dir gtdbtk_out --out_dir gtdbtk_out --cpus 8
#   gtdbtk infer --msa_file gtdbtk_out/align/*.user_msa.fasta.gz \
#          --out_dir gtdbtk_tree --cpus 8
#
# then pass gtdbtk_tree/*.unrooted.tree to script 19 with --tree, and call it a
# phylogeny in the caption. Expect hours, and GTDB-Tk needs its reference data
# package (tens of GB).
# ---------------------------------------------------------------------------
