# BIOL 404L Tomato Project

Authors: Rebecca Huang, Annie Yan

## Summary

This project analyzed RNA-seq data from tomato leaves on days 0 (mock), 1, 2, and 3 after infection (GEO GSE140537 / BioProject PRJNA590146, 4 replicates per group, for a total of 16 samples). We identified differentially expressed genes each day relative to day 0 and performed GO enrichment analysis and NLR gene analysis.

## Data

Sample information and SRR numbers: Tomato_Stress.csv  
Reference genome: NCBI RefSeq GCF_036512215.1 (SLM_r2.1), https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/036/512/215/GCF_036512215.1_SLM_r2.1/  
Required files: _genomic.fna.gz, _genomic.gff.gz, _genomic.gtf (unzipped, for R), _protein.faa.gz. They are not in this repo; download them from the link above.

## Repository structure

Tomato_Stress.csv: sample table  
Salmon_Quant/: Salmon quantification results for 16 samples  
scripts/: analysis code  
results/: final results  
figures/: figures

## Software

HPC: sra-tools, fastp, gffread, biopython, Salmon 2.7.0  
R: tximport, readr, DESeq2, apeglm, txdbmaker, AnnotationDbi, AnnotationHub, ashr, clusterProfiler, enrichplot, pheatmap, ggplot2, dplyr, tidyr, tibble, scales, RColorBrewer  
Python: Pillow, pyhmmer 0.12.3

## Steps

1. HPC upstream processing: Steps are recorded in scripts/final-project.qmd: prefetch download data --> fastp quality control (-q 20 -l 80) --> Create a Salmon index with decoy --> salmon quant. Results are in Salmon_Quant/.
2. Differential expression and GO enrichment: Run scripts/Tomato_Project_Rebecca.R. Change the gtf path (line 13) and dir (line 19) to your own folder. DESeq2 compared days 1, 2, and 3 with day 0. Differentially expressed genes: \|log2FC\| > 1 and padj < 0.05; GO enrichment uses clusterProfiler enrichGO (BP, OrgDb AH119847, BH, q < 0.05).
3. Day 2 vs Day 3: Run scripts/day2_vs_day3.R and scripts/go_day2_vs_day3.R (change dir in lines 8 and 10, respectively).
4. NLR scan: python scripts/nlr_domain_scan.py \<protein.faa.gz\> \<genomic.gff.gz\> \<hmm folder\> \<output.tsv\>. The 11 Pfam HMMs are listed in results/NLR_domain_scan_README.txt.

## Outputs

results/: differential expression tables (\*.DGE.csv), GO enrichment tables (\*.GOEnrichment.csv), NLR table, DESeq2 object (Slyc.DDS.rda)  
figures/: PCA, heatmaps, volcano plots, MA plots, GO dot plots and network plots, NLR heatmap

## AI Use Disclosure

Following the BIOL 404L AI policy, this table lists the code that was generated or changed by AI. AI tool: Claude (Anthropic).

| File | Lines | What the AI did |
|---|---|---|
| scripts/Tomato_Project_Rebecca.R | 12–13, 19 | Changed file paths to Rebecca's computer |
| | 15 | Changed select() to AnnotationDbi::select() (dplyr also has select()) |
| | 45 | Re-added the missing rlog() line, copied from the instructor's diff-gene-expression lab |
| | 109, 146, 174, 202 | Create the figures folder and save the volcano plots |
| | 138, 166, 194 | Removed xlim(-2, 2), which dropped genes with \|log2FC\| > 2 from the volcano plots |
| | 204–246 | Normalized-count heatmap and saving results: adapted from the instructor's dge-wrap-up-viz lab to the tomato data (lines 206 and 233–236 newly written) |
| | 248–414 | GO enrichment: adapted from the instructor's dge-wrap-up-viz lab to the tomato data (OrgDb AH119847, SYMBOL keys, each day and up/down sets); lines 261–270 newly written |
| | 416–423 | Count GO terms for each set |
| | 425–436 | GO network plots: code from the instructor's lab (Step 12), run by the AI; lines 428, 432 and 436 (saving) newly written |
| | 438–485 | NLR table and NLR heatmap |
| scripts/day2_vs_day3.R | whole file | Written by AI |
| scripts/go_day2_vs_day3.R | whole file | Written by AI |
| scripts/nlr_domain_scan.py | whole file | Written by AI. The scan was first run step by step during the analysis; this file repeats those steps and reproduces results/NLR_domain_scan.tsv |
| scripts/combine_go_day2.py, combine_go_day2_3AB.py, label_go_day2_vs_day3.py, combine_go_day2_vs_day3.py | whole files | Written by AI |

All of this code was run; its outputs are in results/ and figures/. Figures that only repeat a panel of a combined figure were not kept in figures/.
