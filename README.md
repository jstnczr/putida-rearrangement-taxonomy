# Reassessment of chromosomal rearrangement in *Pseudomonas putida*

Code for a BIOL 469 (University of Waterloo) project. A survey of bacterial chromosome
rearrangement (D'Iorio and Dewar 2022) ranks *Pseudomonas putida* 15th of 247 species at 0.62
genoforms per genome, grouping genomes by NCBI species label. That label covers 24 GTDB species.
This analysis reruns the survey's method on the mixed NCBI set and on one genome-defined
species (*P. alloputida*, as delimited by GTDB release R11-RS232), then compares all 85
genomes of the three groups (NCBI label, GTDB *P. alloputida*, GTDB *P. putida*) against
each other.

This repository is the computational part only. It is supplementary to the poster and the
written report, which interpret the same results in different ways.

## Method

Replicates the survey's own code (github.com/mdiorio371/RASR, `RASR_functions.R` and
`Clustering_script.R`):

- **Collinear pair:** mean coverage of the two genomes at least 80%, and no inverted block over 50 kb.
- **Clustering:** start from the genome most similar to all others (highest mean Mash identity); everything collinear with it forms a cluster; repeat on the rest.
- **LOC:** a cluster split off by low coverage rather than an inversion (no inverted block over 10 kb between the closest members of the two clusters) is not counted.
- **Score:** genoforms (clusters not labelled LOC) divided by genomes.

Both sets are restricted to complete assemblies, which is what the survey's code does
(`RASR_functions.R` lines 82 and 97). That filter also decides eligibility: the survey's
10-genome threshold counts complete genomes, and no row of its published
`curated_data/results_summary.csv` has fewer than 10.

### Deviations from the survey

| Survey | Here | Why |
| --- | --- | --- |
| Genomes rotated onto *dnaA* before alignment | Strand with most aligned sequence taken as forward | Avoids downloading annotations for every genome; controls show flipped and rotated genomes are handled |
| Later starting genomes picked at random (`set.seed(1234)`) | Most central remaining genome | Deterministic; matches how the first one is picked |
| All genomes of the species | Pools of 30 after removing near-identical copies (Mash distance ≤ 0.0002), scored on 100 subsets of 20 | Equal sample sizes for both sets; resequenced strains (e.g. KT2440) would otherwise count twice |
| Identity from Mash | 1 − Mash distance | Their length-adjusted identity is not documented |

Where the survey's paper and its published code disagree, the code was followed.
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

The three-group extension is a separate, longer run (about 1.5 h on 8 cores, 3,570 pairs).
It needs the GTDB metadata table in `~/work`:

```bash
bash scripts/run_extension.sh
```

## Steps

Two-set analysis (`run_all.sh`):

| Script | Does |
| --- | --- |
| `01_lists.py` | Combine GTDB exports into candidate lists |
| `02_download.sh` | Download genomes from NCBI, keep the chromosome |
| `03_dedup_pools.py` | Remove near-identical genomes (Mash), draw two pools of 30 |
| `04_controls.py` | Build test genomes with known answers from KT2440 |
| `05_align.sh` | Align every pair with MUMmer (survey settings) |
| `06_call_pairs.py` | Collinear, inverted or low coverage per pair; check controls |
| `07_score.py` | Cluster into genoforms; score pools and 100 subsets of 20; species checks |
| `12_extra_analyses.py` | Dose-response (swap other species in) and coverage cutoff sweep (60 to 95%) |
| `08_figures.R` | Label overlap, scores, pair outcomes, species count vs score |
| `09_genoform_figure.R` | Genomes grouped by genoform |
| `10_dotplots.R` | Dot plots from the alignments (example pairs picked by fixed rules) |
| `11_qc_figure.R` | Data quality (chromosome sizes, genomes kept per step, alignment coverage) |
| `13_extra_figures.R` | Controls and dose-response |
| `14_full_sets.sh` | Optional rerun on all genomes instead of pools of 30 (not part of `run_all.sh`) |

Three-group extension (`scripts/run_extension.sh`):

| Script | Does |
| --- | --- |
| `15_gtdb_putida_clusters.py` | Find the GTDB cluster holding the *P. putida* type strain; count genomes and complete assemblies; report eligibility |
| `16_build_three_group_set.py` | Union of the three groups, restricted to complete assemblies, Mash-deduplicated, capped at 40 per species (85 genomes) |
| `17_allvsall_align.py` | All-against-all nucmer over 3,570 pairs; resumable; one thread per worker |
| `18_build_tree.py` | Mash distance matrix and average-linkage dendrogram (a clustering, not a phylogeny) |
| `19_heatmap.R` | ComplexHeatmap figure: percent aligned, and largest inverted block |
| `theme_pub.R` | Shared figure style and colour key |

The extension calls pairs by the same rules as the two-set analysis (80% coverage, 50 kb
inversions) but aligns with nucmer's defaults rather than the survey's `--mum
--maxgap=500 --mincluster=100`. The survey's settings are the stricter of the two, so the
between-species coverage failures it reports are conservative. To match them exactly:
`--nucmer-opts "--mum --maxgap=500 --mincluster=100"` on `17_allvsall_align.py`.

Outputs of the extension go to `results/extension/`; its figures go to `figures/`.

## Figures

File names come from an earlier numbering, so the table maps each file to its number in the
poster and in the report.

| File | Poster | Report | Shows |
| --- | --- | --- | --- |
| [`fig3_label_overlap.png`](figures/fig3_label_overlap.png) | Fig. 1 | Fig. 1 | GTDB species behind the NCBI *P. putida* label |
| [`fig4_scores.png`](figures/fig4_scores.png) | Fig. 2 | Fig. 2 | Scores of the two sets; scores across coverage cutoffs |
| [`fig6_pair_outcomes.png`](figures/fig6_pair_outcomes.png) | Fig. 4 | Fig. 3 | Pair outcomes, within vs between species |
| [`fig_heatmap_three_groups.png`](figures/fig_heatmap_three_groups.png) | n/a | Fig. 4 | Percent aligned across all 85 genomes of the three groups |
| [`fig5_genoform_groups.png`](figures/fig5_genoform_groups.png) | Fig. 3 | Fig. S1 | One pool of 30 per set, grouped by genoform |
| [`fig_dose_response.png`](figures/fig_dose_response.png) | Fig. S1 | Fig. S2 | Score as other-species genomes are swapped in |
| [`fig_heatmap_panelB.png`](figures/fig_heatmap_panelB.png) | n/a | Fig. S3 | Largest inverted block, comparable pairs only |
| [`figS2_data_quality.png`](figures/figS2_data_quality.png) | Fig. S2 | Fig. S4 | Data quality |
| [`fig_controls.png`](figures/fig_controls.png) | Table 1 | n/a | KT2440 controls (the report typesets these as a table) |
| [`fig7_dotplots.png`](figures/fig7_dotplots.png) | Fig. 5 | n/a | Example dot plots: collinear, inversion, different species |
| [`figS1_species_vs_score.png`](figures/figS1_species_vs_score.png) | Extra | n/a | Number of species vs score across subsets (Spearman, descriptive) |

### Dose-response

![Median score of groups of 12 genomes as P. alloputida genomes are replaced by other-species genomes, 100 groups per step.](figures/fig_dose_response.png)

Groups of 12 genomes, starting with 12 *P. alloputida* and swapping in other-species genomes from the mixed pool one at a time (100 random groups per step). The median score rises from 0.33 with no other species to 1.00 with 11 to 12. Scores here use groups of 12, so compare the trend, not the values, with the survey.

### Three-group comparison

![Percent aligned for 85 complete assemblies spanning the NCBI P. putida label, GTDB P. alloputida and GTDB P. putida.](figures/fig_heatmap_three_groups.png)

Rows and columns ordered by a Mash distance dendrogram. Dark blocks on the diagonal are GTDB
species, recovered from sequence similarity alone. Within a species, 679 of 821 pairs align
well enough to judge gene order; between species, 2,727 of 2,749 do not.

Random seed: 469. Data accessed from GTDB (R11-RS232) and NCBI in November 2026.

## References

- D'Iorio M, Dewar K (2022). *Life Science Alliance* 6(1): e202201434. https://doi.org/10.26508/lsa.202201434. Code and data: https://github.com/mdiorio371/RASR
- Udaondo Z, Ramos JL, Abram K (2024). *FEMS Microbiology Reviews* 48(6): fuae025. https://doi.org/10.1093/femsre/fuae025
- Keshavarz-Tohid V et al. (2019). *Systematic and Applied Microbiology* 42(4): 468–480. https://doi.org/10.1016/j.syapm.2019.04.004
- Parks DH et al. (2022). GTDB. *Nucleic Acids Research* 50(D1): D785–D794. https://doi.org/10.1093/nar/gkab776
- Marçais G et al. (2018). MUMmer4. *PLoS Computational Biology* 14(1): e1005944. https://doi.org/10.1371/journal.pcbi.1005944
- Ondov BD et al. (2016). Mash. *Genome Biology* 17: 132. https://doi.org/10.1186/s13059-016-0997-x
- Gu Z, Eils R, Schlesner M (2016). ComplexHeatmap. *Bioinformatics* 32(18): 2847–2849. https://doi.org/10.1093/bioinformatics/btw313
