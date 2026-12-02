# Is *P. putida* really that rearranged?

Code for a BIOL 469 (University of Waterloo) project. A survey of bacterial chromosome
rearrangement (D'Iorio and Dewar 2022) ranks *Pseudomonas putida* among the most rearranged
species, using NCBI species labels. Those labels span many species. This analysis reruns the
survey's method on the mixed NCBI set and on one true species (*P. alloputida*, as defined by
GTDB release R11-RS232), and compares the two.

## Method

Replicates the survey's own code (github.com/mdiorio371/RASR, `RASR_functions.R` and
`Clustering_script.R`):

- **Collinear pair:** mean coverage of the two genomes at least 80%, and no inverted block over 50 kb.
- **Clustering:** start from the genome most similar to all others; everything collinear with it forms a cluster; repeat on the rest.
- **LOC:** a cluster split off by low coverage rather than an inversion (no inverted block over 10 kb between the closest members of the two clusters) is not counted.
- **Score:** genoforms (clusters not labelled LOC) divided by genomes.

### Deviations from the survey

| Survey | Here | Why |
| --- | --- | --- |
| Genomes rotated onto *dnaA* before alignment | Strand with most aligned sequence taken as forward | Avoids 129 annotation downloads; controls show flipped and rotated genomes are handled |
| Later starting genomes picked at random (`set.seed(1234)`) | Most central remaining genome | Deterministic; matches how the first one is picked |
| All genomes of the species | Pools of 30 after removing near-identical copies (Mash distance ≤ 0.0002), scored on 100 subsets of 20 | Equal sample sizes for both sets; resequenced strains (e.g. KT2440) would otherwise count twice |
| Identity from Mash | 1 − Mash distance | Their length-adjusted identity is not documented |

Sensitivity check: scores are also reported under a stricter rule (80% of each genome covered).

## Run

Linux or WSL2 (Windows). Big files go to `~/work`, outside the repo.

```bash
mamba env create -f environment.yml
conda activate putida-rasr
# put the two GTDB exports in data/lists/ (see scripts/01_lists.py)
CORES=$(nproc) bash run_all.sh 2>&1 | tee run_log.txt
```

Alignment takes about 20 min on 8 cores. Finished pairs are skipped on a rerun; delete
`~/work/coords` after changing alignment settings.

## Steps

| Script | Does | Poster figure |
| --- | --- | --- |
| `01_lists.py` | Combine GTDB exports into candidate lists | |
| `02_download.sh` | Download genomes from NCBI, keep the chromosome | |
| `03_dedup_pools.py` | Remove near-identical genomes (Mash), draw two pools of 30 | |
| `04_controls.py` | Build test genomes with known answers from KT2440 | |
| `05_align.sh` | Align every pair with MUMmer (survey settings) | |
| `06_call_pairs.py` | Collinear, inverted or low coverage per pair; check controls | |
| `07_score.py` | Cluster into genoforms; score pools and 100 subsets of 20; species checks | |
| `12_extra_analyses.py` | Dose-response (swap other species in) and coverage cutoff sweep (60 to 95%) | |
| `08_figures.R` | Label overlap, scores, pair outcomes, species count vs score | Fig. 1, 2, 4; extra |
| `09_genoform_figure.R` | Genomes grouped by genoform | Fig. 3 |
| `10_dotplots.R` | Dot plots from the alignments (example pairs picked by fixed rules) | Fig. 5 |
| `11_qc_figure.R` | Data quality (chromosome sizes, genomes kept per step, alignment coverage) | Fig. S2 |
| `13_extra_figures.R` | Controls and dose-response | Table 1, Fig. S1 |
| `14_full_sets.sh` | Optional rerun on all genomes instead of pools of 30 (not part of `run_all.sh`) | |
| `theme_pub.R` | Shared figure style and colour key | |

## Figures

File names come from an earlier numbering; the table gives the poster number for each.

| Poster | Shows | File |
| --- | --- | --- |
| Fig. 1 | GTDB species behind the NCBI *P. putida* label | [`fig3_label_overlap.png`](figures/fig3_label_overlap.png) |
| Fig. 2 | Scores of the mixed and *P. alloputida* sets; scores across coverage cutoffs | [`fig4_scores.png`](figures/fig4_scores.png) |
| Table 1 | KT2440 controls | [`fig_controls.png`](figures/fig_controls.png) |
| Fig. 3 | One pool of 30 per set, grouped by genoform | [`fig5_genoform_groups.png`](figures/fig5_genoform_groups.png) |
| Fig. 4 | Pair outcomes, within vs between species | [`fig6_pair_outcomes.png`](figures/fig6_pair_outcomes.png) |
| Fig. 5 | Example dot plots: collinear, inversion, different species | [`fig7_dotplots.png`](figures/fig7_dotplots.png) |
| Fig. S1 | Dose-response: score as other-species genomes are swapped in | [`fig_dose_response.png`](figures/fig_dose_response.png) |
| Fig. S2 | Data quality | [`figS2_data_quality.png`](figures/figS2_data_quality.png) |
| Extra | Number of species vs score across subsets (Spearman, descriptive) | [`figS1_species_vs_score.png`](figures/figS1_species_vs_score.png) |

### Figure S1: dose-response

![Figure S1. Median score of groups of 12 genomes as P. alloputida genomes are replaced by other-species genomes, 100 groups per step.](figures/fig_dose_response.png)

Groups of 12 genomes, starting with 12 *P. alloputida* and swapping in other-species genomes from the mixed pool one at a time (100 random groups per step). The median score rises from 0.33 with no other species to 1.00 with 11 to 12. Scores here use groups of 12, so compare the trend, not the values, with the survey.

### Figure S2: data quality

![Figure S2. Chromosome sizes, genomes kept per step, and alignment coverage.](figures/figS2_data_quality.png)

Random seed: 469. Data accessed from GTDB (R11-RS232) and NCBI in November 2026.

## References

- D'Iorio M, Dewar K (2022). *Life Science Alliance* 6(1): e202201434. https://doi.org/10.26508/lsa.202201434. Code and data: https://github.com/mdiorio371/RASR
- Udaondo Z, Ramos JL, Abram K (2024). *FEMS Microbiology Reviews* 48(6): fuae025. https://doi.org/10.1093/femsre/fuae025
- Keshavarz-Tohid V et al. (2019). *Systematic and Applied Microbiology* 42(4): 468–480. https://doi.org/10.1016/j.syapm.2019.04.004
- Parks DH et al. (2022). GTDB. *Nucleic Acids Research* 50(D1): D785–D794. https://doi.org/10.1093/nar/gkab776
- Marçais G et al. (2018). MUMmer4. *PLoS Computational Biology* 14(1): e1005944. https://doi.org/10.1371/journal.pcbi.1005944
- Ondov BD et al. (2016). Mash. *Genome Biology* 17: 132. https://doi.org/10.1186/s13059-016-0997-x
