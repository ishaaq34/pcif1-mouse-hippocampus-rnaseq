# PCIF1 mouse hippocampal RNA-seq

RNA sequencing was performed on hippocampal tissue from wild-type (WT) and PCIF1 knockout (KO) mice to study how PCIF1 deletion and fear conditioning affect gene expression. Mice were sampled under three conditions: without fear conditioning (control), 1 hour after conditioning, and 24 hours after conditioning.

## Sample design

- **Batch 1 (poly(A)-enriched mRNA).** Eighteen libraries, with three biological replicates for each genotype at each of the three time points.
- **Batch 2 (rRNA-depleted RNA).** Twelve libraries, with three libraries per genotype for the control and 1-hour groups. These libraries were sequenced on Illumina with 150 bp paired-end reads.

Differential gene expression analysis used both batches. Alternative splicing analysis used batch 2 to compare KO with WT under control conditions and each genotype's 1-hour group with its own control.

## Folder layout

| Folder | Contents |
| --- | --- |
| [`gene-expression/`](gene-expression/) | HISAT2, featureCounts, DESeq2, and expression plots (scripts 01–06) |
| [`alternative-splicing/`](alternative-splicing/) | STAR, rMATS, maser, and splicing plots (scripts 11–19) |

Run each workflow from its own folder so its relative paths resolve. Both alignment scripts look for trimmed reads under `Trim_galore/` relative to that folder.

## Gene expression

The 30 sample prefixes are listed in [`sample_id.txt`](gene-expression/sample_id.txt). FastQC was used for read quality checks, and Trim Galore was used for trimming. The alignment and counting scripts use the GRCm39 primary-assembly genome and GENCODE M36 primary-assembly annotation.

1. [`01_HISAT2_FeatureCounts_RNAseq.sh`](gene-expression/01_HISAT2_FeatureCounts_RNAseq.sh) aligns trimmed reads with HISAT2, counts fragments per gene with featureCounts, and summarizes alignment quality with Qualimap and MultiQC.
2. [`02_DESeq2_Differential_Gene_Expression.R`](gene-expression/02_DESeq2_Differential_Gene_Expression.R) annotates genes and fits DESeq2 models using raw counts with batch in the design and ComBat-seq-adjusted counts. It generates PCA plots before and after correction and exports differential expression results from the corrected model to CSV and Excel.
3. [`04_DESeq2_PCA_Analysis.R`](gene-expression/04_DESeq2_PCA_Analysis.R) creates a separate PCA figure, and [`03_DESeq2_Volcano_Plots.R`](gene-expression/03_DESeq2_Volcano_Plots.R) generates volcano plots for the five expression contrasts.
4. [`05_DESeq2_Gene_Expression_Heatmap.R`](gene-expression/05_DESeq2_Gene_Expression_Heatmap.R) generates a clustered heatmap of normalized gene expression.
5. [`06_DESeq2_Treatment_Effect_Analysis.R`](gene-expression/06_DESeq2_Treatment_Effect_Analysis.R) selects genes that respond to fear conditioning in WT at 1 hour, then ranks those genes by the absolute difference in mean normalized expression between WT and KO at 1 hour. It visualizes the top 10 across the experimental groups. 

## Alternative splicing

1. [`11_STAR_GRCm39_Alignment.sh`](alternative-splicing/11_STAR_GRCm39_Alignment.sh) builds the STAR index, performs two-pass alignment on the trimmed reads listed in [`Sample_id2.txt`](alternative-splicing/Sample_id2.txt), and produces sorted, indexed BAMs.
2. [`12_rMATS_Differential_Splicing.sh`](alternative-splicing/12_rMATS_Differential_Splicing.sh) runs rMATS-turbo for KO vs WT under control conditions using the BAM group lists [`pcif.txt`](alternative-splicing/pcif.txt) and [`wt.txt`](alternative-splicing/wt.txt). See the [rMATS-turbo protocol](https://www.nature.com/articles/s41596-023-00944-2#Sec13).
3. The following R scripts use maser to summarize differential splicing events and clusterProfiler for Gene Ontology (GO) enrichment:
   - [`13_rMATS_maser_PCIF1_KO_vs_WT.R`](alternative-splicing/13_rMATS_maser_PCIF1_KO_vs_WT.R) — KO control vs WT control.
   - [`14_rMATS_maser_WT_1hr_vs_WT.R`](alternative-splicing/14_rMATS_maser_WT_1hr_vs_WT.R) — WT at 1 hour vs WT control.
   - [`15_rMATS_maser_PCIF1_KO_1hr_vs_PCIF1_KO.R`](alternative-splicing/15_rMATS_maser_PCIF1_KO_1hr_vs_PCIF1_KO.R) — KO at 1 hour vs KO control.
4. [`16_rMATS_maser_PSI_Quadrant_Top5_Analysis.R`](alternative-splicing/16_rMATS_maser_PSI_Quadrant_Top5_Analysis.R) compares percent spliced in (PSI) between KO and WT controls and highlights the events with the largest differences.
5. [`17_rMATS_maser_Unified_GO_Enrichment_Bubble_Plot.R`](alternative-splicing/17_rMATS_maser_Unified_GO_Enrichment_Bubble_Plot.R) summarizes GO enrichment across the three comparisons in a single bubble plot.
6. [`18_rMATS_maser_ThreeRing_Splicing_Events_Donut.R`](alternative-splicing/18_rMATS_maser_ThreeRing_Splicing_Events_Donut.R) shows the proportions of different splicing event types in the three comparisons as a three-ring donut plot.
7. [`19_rMATS_Sashimi_Plot.sh`](alternative-splicing/19_rMATS_Sashimi_Plot.sh) generates sashimi plots for selected skipped-exon events in *C4b* and *St6galnac6*.



