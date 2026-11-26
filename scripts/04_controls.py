"""Step 4: build control genomes from KT2440 with known answers.

Each control is compared to the real KT2440 chromosome. If the pipeline gets any of
these wrong, nothing downstream can be trusted.

  self      identical copy                           -> same
  inv500k   500 kb section flipped                   -> different
  inv30k    30 kb section flipped (below 50 kb rule) -> same
  revcomp   whole chromosome on the other strand     -> same (the Task 4 trap)
  shift     start point moved by 1 Mb (it's a circle) -> same

Outputs: $WORK/controls/*.fna and data/lists/controls.tsv
"""
import os
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

REPO = os.environ.get("REPO", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
WORK = os.environ.get("WORK", os.path.expanduser("~/work"))
KT2440 = "GCF_000007565.2"
out_dir = os.path.join(WORK, "controls")
os.makedirs(out_dir, exist_ok=True)

ref = next(SeqIO.parse(os.path.join(WORK, "chrom", f"{KT2440}.fna"), "fasta")).seq


def flip(seq, start, end):
    return seq[:start] + seq[start:end].reverse_complement() + seq[end:]


controls = {
    "self": (ref, "same"),
    "inv500k": (flip(ref, 1_000_000, 1_500_000), "different"),
    "inv30k": (flip(ref, 2_000_000, 2_030_000), "same"),
    "revcomp": (ref.reverse_complement(), "same"),
    "shift": (ref[1_000_000:] + ref[:1_000_000], "same"),
}

rows = ["control\tfile\texpected"]
for name, (seq, expected) in controls.items():
    path = os.path.join(out_dir, f"ctrl_{name}.fna")
    SeqIO.write(SeqRecord(Seq(str(seq)), id=f"ctrl_{name}", description=""), path, "fasta")
    rows.append(f"ctrl_{name}\t{path}\t{expected}")

with open(os.path.join(REPO, "data", "lists", "controls.tsv"), "w") as fh:
    fh.write("\n".join(rows) + "\n")
print(f"Wrote {len(controls)} control genomes to {out_dir}")
