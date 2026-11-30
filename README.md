# RUNX1 Alternative Transcription in AML

R analysis of *RUNX1* exon-bin usage in 174 acute myeloid leukemia (AML) samples, used to study alternative transcription from the two *RUNX1* promoters. The input data are HTSeq exon-bin counts from RNA-seq. Promoter-specific exon bins are used as an indirect measure of the relative expression of the P1- and P2-derived isoforms, and exon-bin usage is tested for association with genetic alterations in AML.

This repository contains the analysis code only. Patient data and results are not included.

## Background

Oncogenic signaling mutations may change the alternative transcription of cancer-associated genes and shift the balance between their isoforms (isoform disequilibrium). *RUNX1*, a key regulator of normal and malignant hematopoiesis, is used here as a model gene. It is transcribed from two promoters: the distal promoter P1 gives rise to RUNX1c, and the proximal promoter P2 to RUNX1a and RUNX1b. These isoforms have distinct functions in hematopoiesis.

This project asks which genetic alterations in AML are associated with an imbalance between P1- and P2-derived *RUNX1* transcripts.

Exon bins are assigned as follows (GRCh37/hg19, chr21, minus strand):

| Exon bins | Assignment |
| --- | --- |
| RUNX1:009–011 | P1-associated (RUNX1c) |
| RUNX1:008 | P2-associated (RUNX1a/b) |
| RUNX1:003–007 | Shared (RUNX1a, b and c) |
| RUNX1:001–002 | 3′ region (RUNX1b/c) |

## Workflow

1. Read the per-sample *RUNX1* exon-bin counts.
2. Normalize counts for sequencing depth (library size from genome-wide count files).
3. Normalize by bin length (reads per kilobase, RPK).
4. Convert each bin to a fraction of the total *RUNX1* signal in the sample.
5. Calculate Pearson and Spearman correlations between exon bins across patients.
6. For each bin, split patients at the median and test 45 genetic categories (gene mutations and cytogenetic abnormalities) with two-sided Fisher's exact tests (11 × 45 = 495 tests), followed by Benjamini–Hochberg FDR correction.
7. Plot significance heatmaps, mutation counts in low and high groups, mutation status of patients ordered by RUNX1:008 and RUNX1:009 fractions, and RUNX1:008 by European LeukemiaNet (ELN) risk group.
8. Draw *RUNX1* gene models from the exon-bin coordinates (`ggplot2` and `Gviz`), including exon-bin expression of example samples and the cohort mean.

## Requirements

R with the following packages:

```r
install.packages(c("reshape2", "dplyr", "ggplot2", "gplots", "scales"))

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("Gviz", "GenomicRanges"))
```

## Notes and limitations

- Exon-bin fractions are an indirect measure of promoter-associated transcript usage. They are not direct isoform quantification or a measure of promoter activity.
- Fractions are compositional (they sum to one within each sample), so negative correlations between bins are partly expected.
- Patients whose value equals the median are not included in the low or high group.
- Some steps select columns by position and assume the column order of the input files.

## Acknowledgements

This work was carried out during an Erasmus+ Traineeship (November 2025 – April 2026) at the Department of Hematology, Erasmus MC, Rotterdam. I thank Dr. Ningqing Liu for supervision and help throughout this project. The statistical workflow is adapted from R code written by Dr. Ningqing Liu.

## Author

Mojtaba Ranjbari ([@MojtabaRanjbari](https://github.com/MojtabaRanjbari))
