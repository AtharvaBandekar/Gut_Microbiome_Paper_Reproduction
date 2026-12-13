# Gut microbiome and dietary fiber: re-analysis of a published 16S dataset

An R re-analysis of the 16S and metabolite data from Murga-Garrido et al., "Gut microbiome variation modulates the effects of dietary fiber on host metabolism", *Microbiome* 2021 ([DOI](https://doi.org/10.1186/s40168-021-01061-6), [PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC7593586/)). I used the authors' processed ASV table, taxonomy and metadata to make diversity, composition, short-chain fatty acid (SCFA) and host phenotype plots by diet.

## What this is and is not

- **It is** a practice re-analysis in R (phyloseq, vegan, tidyverse) of data the authors already processed.
- **It is not** a reproduction of their 16S pipeline. I downloaded the 88 raw FASTQ files (ENA PRJEB40242), but DADA2 denoising and a working QIIME 2 install were not feasible on my laptop's RAM, so every figure here comes from the authors' processed tables.
- **The taxonomy plot has a known problem.** The feature IDs in the authors' `asv_table_full.csv` and `taxonomy_table_full.csv` did not fully match, so I could not build one phyloseq object with taxonomy. The phylum bar plot uses only the ASVs that appear in both tables. I do not know how much of the community that leaves out, so treat it as illustrative.
- **No statistical tests were run.** Everything under "Observations" is read off plots. I have not tested any of it with ANOVA, PERMANOVA or similar.

## Observations (from the plots, untested)

- **Alpha diversity (Shannon).** The inulin group looked slightly lower in median diversity, with a narrower spread, than assorted fiber, cellulose and pectin.
- **Beta diversity (Jaccard PCoA).** Samples grouped partly by diet. Inulin and pectin overlapped less with the other groups than assorted fiber and cellulose overlapped with each other.
- **Phylum composition.** Firmicutes and Bacteroidetes dominated all diets. Inulin showed a thin extra band of Verrucomicrobia. This is the plot affected by the ID mismatch above.
- **SCFAs.** Pectin and assorted fiber generally had higher acetate, propionate, butyrate and total SCFA than cellulose and inulin. Inulin had the lowest median propionate. The provided `meta_scfa.csv` did not include every SCFA and BCFA in the paper's Figure S9 (for example isobutyrate, valerate, isovalerate).
- **Host phenotypes.** Epididymal fat pad (% body weight) and liver triglycerides were higher for cellulose and assorted fiber and lower for pectin and inulin. Median glucose was highest for cellulose and lowest for inulin.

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

Faith's PD, unweighted UniFrac and weighted UniFrac were also calculated, but I did not include them in the figures above.

## Data

Processed files come from the authors' repository, [KiRinHong/fiberNmicrobiome](https://github.com/KiRinHong/fiberNmicrobiome/tree/main/extdata) (`extdata/`):

- `meta_full.csv`: sample metadata
- `asv_table_full.csv`: ASV counts
- `taxonomy_table_full.csv`: ASV taxonomy
- `meta_scfa.csv`: SCFA concentrations
- `meta_subset.csv`: host metabolic phenotypes

The phylogenetic tree (`tree.nwk`) was exported from the authors' `rooted-tree.qza` through view.qiime2.org. Raw reads (88 paired-end FASTQ) are at ENA under PRJEB40242 and were not used for the figures.

## Workflow

1. Load counts, taxonomy and metadata. R prepends "X" to numeric column names, so ASV IDs were cleaned to match.
2. Build a phyloseq object from the counts and metadata, then add the tree.
3. Rarefy to 2,671 reads per sample (`rarefy_even_depth`).
4. Alpha diversity: Shannon index and Faith's PD, as boxplots by diet.
5. Beta diversity: Jaccard, unweighted UniFrac and weighted UniFrac, then PCoA colored by diet.
6. Composition: keep ASVs present in both the count and taxonomy tables, aggregate to phylum, convert to relative abundance, draw stacked bars.
7. Metabolites: boxplots of SCFAs and host phenotypes by diet, modeled on the paper's Figure S9 and Figure 2.

## Environment

- R 4.5.1 and RStudio, with phyloseq, vegan, ape and tidyverse (conda environment `bioinfo_R`).
- A second conda environment, `bioinfo_general`, holds sra-tools, FastQC and MultiQC. They were split because their dependencies conflicted (LibMambaUnsatisfiableError with MultiQC and QIIME 2 packages).
- Developed on macOS.

[FILL IN: how to run, for example the R script or Rmd name that produces the figures, and a `renv` or `sessionInfo()` file if you have one.]

## Limitations and next steps

- Run DADA2 on the raw reads (on an HPC cluster or in R with more memory) so the pipeline starts from FASTQ.
- Fix or explain the ASV ID mismatch, then redo the taxonomy plot on the full set of ASVs.
- Add PERMANOVA for beta diversity and ANOVA or Kruskal-Wallis for alpha diversity, with multiple-testing correction.
- Add differential abundance testing (ANCOM-BC, DESeq2 or LEfSe).
- The paper also had RNA-seq, which I did not attempt.

## About the AI assistance

I am new to computational biology. I used Google Gemini to help me understand the workflow and packages, and to help draft the first version of this README. I ran the code, debugged it and made the analysis choices myself.

## Contact

Atharva Bandekar, [LinkedIn](https://www.linkedin.com/in/atharva-bandekar/)
