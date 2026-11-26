# Is *P. putida* really that rearranged?

Code for a BIOL 469 (University of Waterloo) project. A survey of bacterial chromosome
rearrangement (D'Iorio and Dewar 2022) ranks *Pseudomonas putida* among the most rearranged
species, using NCBI species labels. Those labels span many species. This analysis re-scores
one true species (*P. alloputida*, as defined by GTDB) against the mixed NCBI set, using the
survey's rule: same arrangement = at least 80% aligned and no inversion of 50 kb or more.

## Run

Linux or WSL2 (Windows). Big files go to `~/work`, outside the repo.

```bash
mamba env create -f environment.yml
mamba activate putida-rasr
# put the two GTDB exports in data/lists/ (see scripts/01_lists.py)
bash run_all.sh
```

Set `CORES` in `scripts/config.sh` to your core count. The alignment step takes hours.

## Steps

| Script | Does |
| --- | --- |
| `01_lists.py` | Combine GTDB exports into candidate lists |
| `02_download.sh` | Download genomes from NCBI, keep the chromosome |
| `03_dedup_pools.py` | Remove near-identical genomes (Mash), draw two pools of 30 |
| `04_controls.py` | Build test genomes with known answers from KT2440 |
| `05_align.sh` | Align every pair with MUMmer |
| `06_call_pairs.py` | Same or different arrangement per pair; check controls |
| `07_score.py` | Scores on 100 subsets of 20; species checks |
| `08_figures.R` | Figures |

Random seed: 469. Data accessed from GTDB and NCBI in October to November 2026.

## References

- D'Iorio M, Dewar K (2022). *Life Science Alliance* 6(1): e202201434. https://doi.org/10.26508/lsa.202201434. Data: https://github.com/mdiorio371/RASR
- Udaondo Z, Ramos JL, Abram K (2024). *FEMS Microbiology Reviews* 48(6): fuae025. https://doi.org/10.1093/femsre/fuae025
- Keshavarz-Tohid V et al. (2019). *Systematic and Applied Microbiology* 42(4): 468–480. https://doi.org/10.1016/j.syapm.2019.04.004
- Parks DH et al. (2022). GTDB. *Nucleic Acids Research* 50(D1): D785–D794. https://doi.org/10.1093/nar/gkab776
- Marçais G et al. (2018). MUMmer4. *PLoS Computational Biology* 14(1): e1005944. https://doi.org/10.1371/journal.pcbi.1005944
- Ondov BD et al. (2016). Mash. *Genome Biology* 17: 132. https://doi.org/10.1186/s13059-016-0997-x
