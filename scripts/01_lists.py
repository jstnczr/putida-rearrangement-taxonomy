"""Step 1: build the candidate genome lists from the two GTDB exports.

Inputs (put these in data/lists/):
  alloputida_gtdb.csv  GTDB search: GTDB species = Aquipseudomonas alloputida, complete genomes
  mixed_gtdb.csv       GTDB search: NCBI taxonomy contains "s__Pseudomonas putida", complete genomes

Outputs:
  data/lists/candidates.tsv          one row per genome per set, with NCBI and GTDB species
  data/lists/download_accessions.txt every unique genome to download
"""
import os
import sys
import pandas as pd

REPO = os.environ.get("REPO", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
LISTS = os.path.join(REPO, "data", "lists")

SETS = {"alloputida": "alloputida_gtdb.csv", "mixed": "mixed_gtdb.csv"}


def species(taxonomy):
    """Pull the species name out of a GTDB-style taxonomy string ('...;s__Genus species')."""
    if not isinstance(taxonomy, str) or "s__" not in taxonomy:
        return ""
    return taxonomy.split("s__")[-1].strip()


def key(accession):
    """GCA_014706535.1 and GCF_014706535.2 are the same genome: match on the number only."""
    return accession.split("_", 1)[1].split(".")[0]


rows = []
for set_name, fname in SETS.items():
    path = os.path.join(LISTS, fname)
    if not os.path.exists(path):
        sys.exit(f"Missing {path}. Download it from GTDB advanced search first.")
    df = pd.read_csv(path)
    df = df[df["Assembly Level"] == "Complete Genome"]
    for _, r in df.iterrows():
        rows.append({
            "set": set_name,
            "accession": r["Accession"],
            "key": key(r["Accession"]),
            "organism_name": r["Organism Name"],
            "ncbi_species": species(r["NCBI Taxonomy"]),
            "gtdb_species": species(r["GTDB Taxonomy"]),
        })

cand = pd.DataFrame(rows)
# The same genome can appear twice within a set (GCA and GCF copies): keep one, preferring GCF
cand["is_gcf"] = cand["accession"].str.startswith("GCF_")
cand = (cand.sort_values(["set", "key", "is_gcf"], ascending=[True, True, False])
            .drop_duplicates(["set", "key"])
            .drop(columns="is_gcf"))
cand.to_csv(os.path.join(LISTS, "candidates.tsv"), sep="\t", index=False)

# One download per genome, even if it is in both sets
dl = cand.assign(is_gcf=cand["accession"].str.startswith("GCF_"))
dl = dl.sort_values(["key", "is_gcf"], ascending=[True, False]).drop_duplicates("key")
dl["accession"].to_csv(os.path.join(LISTS, "download_accessions.txt"), index=False, header=False)

print("Genomes per set:")
print(cand["set"].value_counts().to_string())
print(f"\nUnique genomes to download: {len(dl)}")
print("\nTrue (GTDB) species inside the mixed set:")
print(cand.loc[cand["set"] == "mixed", "gtdb_species"].value_counts().to_string())
