# Gut microbiome and dietary fiber: re-analysis of a published dataset

An R re-analysis of the 16S and metabolite data from Murga-Garrido et al., "Gut microbiome variation modulates the effects of dietary fiber on host metabolism", *Microbiome* 2021 ([DOI](https://doi.org/10.1186/s40168-021-01061-6), [PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC7593586/)). I used the authors' processed ASV table, taxonomy and metadata to plot diversity, phylum composition, short-chain fatty acids (SCFAs) and host phenotypes by diet.

## What this is and is not

- **It is** a practice re-analysis in R (phyloseq, vegan, tidyverse) of data the authors already processed.
- **It is not** a reproduction of their 16S pipeline. I downloaded the raw reads (88 paired-end runs, ENA PRJEB40242), but I did not run DADA2 or QIIME 2 on them, so every figure here comes from the authors' processed tables.
- **No statistical tests were run.** Everything under "Observations" is read off plots or taken from medians of the committed tables. Nothing has been tested with PERMANOVA, ANOVA or similar.
- **The groups are small.** The 16S table has 45 samples: 12 cellulose, 12 assorted fiber, 11 inulin and 10 pectin. The SCFA table has 40 samples, 10 per diet.

## Observations (from plots and medians, untested)

- **Alpha diversity (Shannon).** Read off the plot, median Shannon was lowest for inulin (about 2.3), then pectin (about 2.8), with assorted fiber and cellulose highest (about 3.1). The inulin and pectin boxes are wide, and with 10 to 12 samples per group I would not call any of these differences established.
- **Beta diversity (Jaccard PCoA).** The points sit in tight clusters rather than diffuse clouds, and every diet appears in more than one cluster, so the groups do not separate cleanly by diet. The metadata has two human donors (`WLS` 147 and 165) and six cohorts, and the plot is not colored by either, so I cannot say how much of this structure is diet and how much is donor or cohort. The `stat_ellipse` ellipses are very elongated because of the clustering and should not be read as group boundaries. The distance is computed with `binary = FALSE`, so it is the abundance-weighted version of Jaccard, not presence/absence.
- **Phylum composition.** Bacteroidetes and Firmicutes make up most of every diet. The cellulose stack has the largest Verrucomicrobia segment (roughly a fifth), inulin is next, and pectin has the smallest. Pectin has the largest Bacteroidetes segment. See the known issue below about the y-axis of this plot.
- **SCFAs.** Pectin has the highest median for acetate, propionate, butyrate and total SCFA (total about 36, against 23 to 25 for the other three diets). Inulin has the widest spread and the lowest median propionate (about 5.9, against 7.9 to 9.2 for the others). Cellulose has the lowest median acetate and butyrate. The provided `meta_scfa.csv` does not include every SCFA and BCFA in the paper's Figure S9 (for example isobutyrate, valerate, isovalerate).
- **Host phenotypes.** Cellulose has the highest median epididymal fat pad (% body weight), liver triglycerides and glucose. Assorted fiber has the lowest median on all three. Inulin and pectin sit in between and are close to each other on glucose. Spreads are wide and the boxes overlap for most pairs.

## Results

| Figure | File |
|---|---|
| Shannon diversity by diet | `results/16S_results/figures/alpha_diversity_shannon.png` |
| Jaccard PCoA by diet | `results/16S_results/figures/beta_diversity_jaccard.png` |
| Phylum bar plot by diet | `results/16S_results/figures/phylum_barplot.png` |
| SCFA boxplots | `results/metabolomics_results/figures/scfa_boxplot.png` |
| Host phenotype boxplots | `results/metabolomics_results/figures/host_phenotypes_boxplot.png` |

![Shannon diversity](results/16S_results/figures/alpha_diversity_shannon.png)
![Jaccard PCoA](results/16S_results/figures/beta_diversity_jaccard.png)

## Known issues

- **Phylum plot y-axis.** The plot stacks one relative-abundance bar per sample inside each diet, so the stack height equals the number of samples (about 10 to 12) instead of 1. The proportions inside a stack are readable, but the axis label is misleading. The fix is to plot one bar per sample, not one per diet.
- **Boxplot outliers are drawn twice**, once by the boxplot and once as a jittered point. This is cosmetic.
- **Phylogenetic metrics are not in the scripts.** `ape` is loaded and the tree files are in `data/processed/16S_processed/`, but the committed scripts compute only Shannon and Jaccard. No Faith's PD or UniFrac results are included.

## Data

Processed files come from the authors' repository, [KiRinHong/fiberNmicrobiome](https://github.com/KiRinHong/fiberNmicrobiome/tree/main/extdata) (`extdata/`):

- `meta_full.csv`: sample metadata and host phenotypes (also saved as `meta_full.tsv`, which the 16S script reads, by `convert_metadata.py`)
- `asv_table_full.csv`: ASV counts (45 samples, 257 ASVs)
- `taxonomy_table_full.csv`: ASV taxonomy. All 257 IDs match the ASV table.
- `meta_scfa.csv`: SCFA concentrations
- `meta_subset.csv`: loaded in the metabolomics script but not used for any figure

The phylogenetic tree (`tree.nwk`) was exported from the authors' `rooted-tree.qza` through view.qiime2.org.

The raw reads are in `data/raw/ena_data/` (176 files, about 1.1 GB). They were not used for any figure. I did not map the 88 downloaded runs to the 45 samples in the processed table.

## How to run

Run from the repository root, since the scripts use relative paths.

```r
install.packages(c("tidyverse", "vegan", "ape"))
BiocManager::install("phyloseq")
```

```bash
Rscript scripts/16S_analysis/16S_DownstreamAnalysis.R
Rscript scripts/metabolomics_analysis/Metabolomics_analysis.R
```

The 16S script rarefies to 26,971 reads per sample (80% of the smallest library, 33,714 reads; seed 123), then writes the figures and `.rds` objects into `results/` and `data/processed/16S_processed/`.

## Workflow

1. Load counts, taxonomy and metadata. R prepends "X" to numeric column names, so ASV IDs are cleaned to match.
2. Build a phyloseq object from the counts and metadata.
3. Rarefy to 26,971 reads per sample (`rarefy_even_depth`).
4. Alpha diversity: Shannon index, boxplots by diet.
5. Beta diversity: quantitative Jaccard distance, then PCoA colored by diet.
6. Composition: aggregate to phylum, convert to relative abundance, draw stacked bars.
7. Metabolites: boxplots of SCFAs and host phenotypes by diet, modeled on the paper's Figure S9 and Figure 2.

## Environment

- R 4.5.1 and RStudio, with phyloseq, vegan, ape and tidyverse (conda environment `bioinfo_R`).
- A second conda environment, `bioinfo_general`, holds sra-tools, FastQC and MultiQC. They were split because their dependencies conflicted with the MultiQC and QIIME 2 packages.
- Developed on macOS.

## Limitations and next steps

- Color the PCoA by donor (`WLS`) and cohort, then test diet with PERMANOVA (`adonis2`) while accounting for donor.
- Add Kruskal-Wallis or ANOVA for alpha diversity and for the SCFAs, with multiple-testing correction.
- Rebuild the phyloseq object with taxonomy included, since the IDs match, and add differential abundance testing (ANCOM-BC, DESeq2 or LEfSe).
- Run DADA2 on the raw reads so the pipeline starts from FASTQ.
- The paper also had RNA-seq, which I did not attempt.

## About the AI assistance

I used Google Gemini to help me understand the workflow and packages, and to help draft the first version of this README. I ran the code, debugged it and made the analysis choices myself.

## Contact

Atharva Bandekar, [LinkedIn](https://www.linkedin.com/in/atharva-bandekar/)
