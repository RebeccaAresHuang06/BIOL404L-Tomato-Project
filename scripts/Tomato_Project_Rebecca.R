## Tomato Porject
## Preparing R Studio and data for DESeq2
library("tximport")
library("readr")
library("DESeq2")
library("apeglm")
library("txdbmaker")
library("AnnotationDbi")
library("pheatmap")

# Trasncript-to-Gene-Name Table
# Path to gtf file: /Users/rebeccahuang/Desktop/Tomato_DGE
txdb <- makeTxDbFromGFF(file = "/Users/rebeccahuang/Desktop/Tomato_DGE/GCF_036512215.1_SLM_r2.1_genomic.gtf", format = "gtf")
k <- keys(txdb, keytype = "TXNAME")
tx2gene <- AnnotationDbi::select(txdb, keys = k, columns = "GENEID", keytype = "TXNAME")  # changed by Claude (AI): dplyr (loaded later) also has select(); naming the package lets the script run again in the same R session
head(tx2gene)

# Making Metadata Table
dir <- "/Users/rebeccahuang/Desktop/Tomato_DGE/"
samples <- read.csv(file.path(dir, "Tomato_Stress.csv"))
head(samples)

quant_files <- file.path(dir, samples$Quant_Folders, "quant.sf")
head(quant_files)

quant_files

txi <- tximport(quant_files, type = "salmon", tx2gene = tx2gene)

samples$day <- factor(samples$Days.Post.Infection)
samples$day

samples$day_numeric <- as.numeric(
  as.character(samples$Days.Post.Infection)
)

samples$day_numeric

dds <- DESeqDataSetFromTximport(txi, colData = samples, design = ~ day_numeric)

## Quality Checking
View(counts(dds))

# Normalize the data
rld = rlog(dds, blind = TRUE)  # added back: this line is from the teacher's diff-gene-expression lab; it was missing in the original script
rld$day_numeric <- as.numeric(
  as.character(rld$Days.Post.Infection)
)

plotPCA(rld, intgroup = c('day_numeric'))
### Meaning that the data are super clean and well-clustered!

# Hierarchical clustering
meta <- data.frame(samples$Days.Post.Infection, row.names = colnames(txi$counts))

# converts the dataframe to a matrix
rld_mat <- assay(rld)

# generates the pairwise correlation matrix from the raw matrix
rld_corr <- cor(rld_mat)

pheatmap(rld_corr, annotation = meta)


## Running DGE analysis
good_rows <- rowSums(counts(dds)) >= 10
dds <- dds[good_rows,]

# Preparing to compare any combination of days
# make a list of days, sorted by days post infection
sorted_days <- as.numeric(c(0,1,2,3))

dds$Days.Post.Infection <- factor(dds$Days.Post.Infection, levels = sorted_days)

design(dds) <- ~ Days.Post.Infection

# dds$Days.Post.Infection <- as.numeric(dds$Days.Post.Infection)


dds <- DESeq(dds)
dds
## Accessing DGE Results
resultsNames(dds)

result_day0_day1 <- results(dds, contrast = c("Days.Post.Infection","1","0"), test = "Wald")

result_day0_day2 <- results(dds, contrast = c("Days.Post.Infection","2","0"), test = "Wald")

result_day0_day3 <- results(dds, contrast = c("Days.Post.Infection","3","0"), test = "Wald")


result_day0_day1_apeglm <- lfcShrink(dds, coef = "Days.Post.Infection_1_vs_0", type = 'apeglm', res = result_day0_day1)
summary(result_day0_day1_apeglm)

result_day0_day2_apeglm <- lfcShrink(dds, coef = "Days.Post.Infection_2_vs_0", type = 'apeglm', res = result_day0_day2)
summary(result_day0_day2_apeglm)

result_day0_day3_apeglm <- lfcShrink(dds, coef = "Days.Post.Infection_3_vs_0", type = 'apeglm', res = result_day0_day3)
summary(result_day0_day3_apeglm)

plotMA(result_day0_day1_apeglm, ylim=c(-2,2), main = "Day0 vs Day1")

plotMA(result_day0_day2_apeglm, ylim=c(-2,2), main = "Day0 vs Day2")

plotMA(result_day0_day3_apeglm, ylim=c(-2,2), main = "Day0 vs Day3")


## Volcano
dir.create(file.path(dir, "figures"), showWarnings = FALSE)  # added by Claude (AI): folder for saved figures
library("AnnotationHub")
library("ashr")
library("clusterProfiler")
library("enrichplot")

library("scales")
library("ggplot2")
library("dplyr")
library("tidyr")
library("tibble")
library("RColorBrewer")

res_df <- as.data.frame(result_day0_day1_apeglm) %>%
  tibble::rownames_to_column("gene")

res_df <- res_df %>% filter(!is.na(padj))

# Define significance threshold
res_df <- res_df %>%
  mutate(diffexpressed = case_when(
    log2FoldChange > 1 & padj < 0.05 ~ "UP",
    log2FoldChange < -1 & padj < 0.05 ~ "DOWN",
    TRUE ~ "NOT"
  ))

head(res_df)

ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj), color = diffexpressed)) + # plots the points and colors them based on their "type" of expression
  geom_point(alpha = 0.6, size = 1.5) + # xlim(-2, 2) removed: it dropped every gene with |log2FC| > 2 from the plot. defines the size and opacity (alpha) of the points. alpha is NOT the p-value
  scale_color_manual(values = c("DOWN" = "blue", "NOT" = "grey", "UP" = "red")) + # manually setting the colors for our DEGs
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") + # makes the x-axis log2-fold change lines at x = -1 and x = 1
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") + # makes the y-axis adjusted p-value line
  theme_minimal() + # keeps the plot less crowded
  labs(x = "log2 Fold Change",
       y = "-log10 Adjusted p-value",
       color = "Expression", title = "Day0 vs Day1") # labeles the axes and legend
ggsave(file.path(dir, "figures", "Volcano_day0_day1_full.png"), plot = last_plot(), width = 7, height = 6, dpi = 300)  # added by Claude (AI): save this volcano plot


## Volcano Day0 Day2
res_df2 <- as.data.frame(result_day0_day2_apeglm) %>%
  tibble::rownames_to_column("gene")

res_df2 <- res_df2 %>% filter(!is.na(padj))

# Define significance threshold
res_df2 <- res_df2 %>%
  mutate(diffexpressed = case_when(
    log2FoldChange > 1 & padj < 0.05 ~ "UP",
    log2FoldChange < -1 & padj < 0.05 ~ "DOWN",
    TRUE ~ "NOT"
  ))

head(res_df2)

ggplot(res_df2, aes(x = log2FoldChange, y = -log10(padj), color = diffexpressed)) + # plots the points and colors them based on their "type" of expression
  geom_point(alpha = 0.6, size = 1.5) + # xlim(-2, 2) removed: it dropped every gene with |log2FC| > 2 from the plot. defines the size and opacity (alpha) of the points. alpha is NOT the p-value
  scale_color_manual(values = c("DOWN" = "blue", "NOT" = "grey", "UP" = "red")) + # manually setting the colors for our DEGs
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") + # makes the x-axis log2-fold change lines at x = -1 and x = 1
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") + # makes the y-axis adjusted p-value line
  theme_minimal() + # keeps the plot less crowded
  labs(x = "log2 Fold Change",
       y = "-log10 Adjusted p-value",
       color = "Expression", title = "Day0 vs Day2") # labeles the axes and legend
ggsave(file.path(dir, "figures", "Volcano_day0_day2_full.png"), plot = last_plot(), width = 7, height = 6, dpi = 300)  # added by Claude (AI): save this volcano plot


## Volcano Day0 Day3
res_df3 <- as.data.frame(result_day0_day3_apeglm) %>%
  tibble::rownames_to_column("gene")

res_df3 <- res_df3 %>% filter(!is.na(padj))

# Define significance threshold
res_df3 <- res_df3 %>%
  mutate(diffexpressed = case_when(
    log2FoldChange > 1 & padj < 0.05 ~ "UP",
    log2FoldChange < -1 & padj < 0.05 ~ "DOWN",
    TRUE ~ "NOT"
  ))

head(res_df3)

ggplot(res_df3, aes(x = log2FoldChange, y = -log10(padj), color = diffexpressed)) + # plots the points and colors them based on their "type" of expression
  geom_point(alpha = 0.6, size = 1.5) + # xlim(-2, 2) removed: it dropped every gene with |log2FC| > 2 from the plot. defines the size and opacity (alpha) of the points. alpha is NOT the p-value
  scale_color_manual(values = c("DOWN" = "blue", "NOT" = "grey", "UP" = "red")) + # manually setting the colors for our DEGs
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") + # makes the x-axis log2-fold change lines at x = -1 and x = 1
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") + # makes the y-axis adjusted p-value line
  theme_minimal() + # keeps the plot less crowded
  labs(x = "log2 Fold Change",
       y = "-log10 Adjusted p-value",
       color = "Expression", title = "Day0 vs Day3") # labeles the axes and legend
ggsave(file.path(dir, "figures", "Volcano_day0_day3_full.png"), plot = last_plot(), width = 7, height = 6, dpi = 300)  # added by Claude (AI): save this volcano plot

## Normalized-count heatmap + saving results
## (from the teacher's dge-wrap-up-viz lab, adapted to the tomato data)
dir.create(file.path(dir, "results"), showWarnings = FALSE)  # added by Claude (AI): folder for result tables

# name each sample by day and replicate (teacher: Location_Temperature_Replicate)
samples$sample_name <- paste(paste0("Day", samples$Days.Post.Infection), samples$Replicate, sep = "_")
colnames(dds) <- samples$sample_name

normalized_counts <- counts(dds, normalized=T) %>%
  data.frame() %>%
  rownames_to_column(var="gene") %>%
  as_tibble()

head(normalized_counts)

heat_colors <- rev(brewer.pal(6, "RdYlBu"))

# columns 2:17 = the 16 samples (teacher's fly data had 12, so 2:13)
norm_heatmap <- pheatmap(normalized_counts[2:17],
         color = heat_colors,
         cluster_rows = T,
         cluster_cols = T,
         show_rownames = F,
         border_color = NA,
         fontsize = 10,
         scale = "row",
         treeheight_row = 0,
         height = 20)

# added by Claude (AI): save the heatmap as a png
png(file.path(dir, "figures", "Heatmap_normalized_counts.png"), width = 7, height = 8, units = "in", res = 300)
grid::grid.draw(norm_heatmap$gtable)
dev.off()

# save tables (teacher's lab saves the result table, the normalized counts and the dds object)
# res_df / res_df2 / res_df3 are used here because they keep the gene names in a "gene" column
write.csv(res_df,  file.path(dir, "results", "Day0_Day1.DGE.csv"), row.names = FALSE)
write.csv(res_df2, file.path(dir, "results", "Day0_Day2.DGE.csv"), row.names = FALSE)
write.csv(res_df3, file.path(dir, "results", "Day0_Day3.DGE.csv"), row.names = FALSE)

write.csv(normalized_counts, file.path(dir, "results", "Slyc_NormCounts.DGE.csv"), row.names = FALSE)

save(dds, file = file.path(dir, "results", "Slyc.DDS.rda"))

## Gene Ontology Enrichment Analyses
## (from the teacher's dge-wrap-up-viz lab, adapted to the tomato data)

ah <- AnnotationHub()
query(ah, c("Solanum lycopersicum", "OrgDb"))
# retrieve record AH119847 = org.Solanum_lycopersicum.eg.sqlite
org_db <- ah[["AH119847"]]

# keyType: our gene names come from the NCBI GTF gene_id (e.g. "2-CP1", "GAD3"),
# which match the SYMBOL keys of this OrgDb (checked: 2379 of 2483 genes match).
# The teacher's gsub("Dmel_", ...) step is not needed for tomato.
# readable = FALSE because SYMBOL keys are already gene names.

# added by Claude (AI): run a dotplot only when at least one GO term is enriched (dotplot stops with an error otherwise)
save_dotplot <- function(ego, out_png) {
  if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
    p <- dotplot(ego, showCategory = 50)
    print(p)
    ggsave(out_png, plot = p, width = 9, height = 14, dpi = 300)
  } else {
    cat("No enriched GO terms for", out_png, "\n")
  }
}

### GO: Day0 vs Day1
sig_degs_d1 <- res_df %>% filter(diffexpressed != "NOT")
only_up_degs_d1 <- res_df %>% filter(diffexpressed == "UP")
only_down_degs_d1 <- res_df %>% filter(diffexpressed == "DOWN")

all_gene_names_d1 <- c(res_df$gene)
sig_deg_names_d1 <- c(sig_degs_d1$gene)
sig_up_names_d1 <- c(only_up_degs_d1$gene)
sig_down_names_d1 <- c(only_down_degs_d1$gene)

ego_d1 <- enrichGO(
  gene = sig_deg_names_d1,
  universe = all_gene_names_d1,
  OrgDb = org_db,
  keyType = "SYMBOL",
  ont = "BP",
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05,
  readable = FALSE)

sig_up_ego_d1 <- enrichGO(
  gene = sig_up_names_d1,
  universe = all_gene_names_d1,
  OrgDb = org_db,
  keyType = "SYMBOL",
  ont = "BP",
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05,
  readable = FALSE)

sig_down_ego_d1 <- enrichGO(
  gene = sig_down_names_d1,
  universe = all_gene_names_d1,
  OrgDb = org_db,
  keyType = "SYMBOL",
  ont = "BP",
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05,
  readable = FALSE)

save_dotplot(ego_d1, file.path(dir, "figures", "GO_dotplot_day0_day1_all.png"))
save_dotplot(sig_up_ego_d1, file.path(dir, "figures", "GO_dotplot_day0_day1_up.png"))
save_dotplot(sig_down_ego_d1, file.path(dir, "figures", "GO_dotplot_day0_day1_down.png"))

write.csv(data.frame(ego_d1), file.path(dir, "results", "Day0_Day1.All_DEGs.GOEnrichment.csv"))
write.csv(data.frame(sig_up_ego_d1), file.path(dir, "results", "Day0_Day1.UpReg_DEGs.GOEnrichment.csv"))
write.csv(data.frame(sig_down_ego_d1), file.path(dir, "results", "Day0_Day1.DownReg_DEGs.GOEnrichment.csv"))

### GO: Day0 vs Day2
sig_degs_d2 <- res_df2 %>% filter(diffexpressed != "NOT")
only_up_degs_d2 <- res_df2 %>% filter(diffexpressed == "UP")
only_down_degs_d2 <- res_df2 %>% filter(diffexpressed == "DOWN")

all_gene_names_d2 <- c(res_df2$gene)
sig_deg_names_d2 <- c(sig_degs_d2$gene)
sig_up_names_d2 <- c(only_up_degs_d2$gene)
sig_down_names_d2 <- c(only_down_degs_d2$gene)

ego_d2 <- enrichGO(
  gene = sig_deg_names_d2,
  universe = all_gene_names_d2,
  OrgDb = org_db,
  keyType = "SYMBOL",
  ont = "BP",
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05,
  readable = FALSE)

sig_up_ego_d2 <- enrichGO(
  gene = sig_up_names_d2,
  universe = all_gene_names_d2,
  OrgDb = org_db,
  keyType = "SYMBOL",
  ont = "BP",
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05,
  readable = FALSE)

sig_down_ego_d2 <- enrichGO(
  gene = sig_down_names_d2,
  universe = all_gene_names_d2,
  OrgDb = org_db,
  keyType = "SYMBOL",
  ont = "BP",
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05,
  readable = FALSE)

save_dotplot(ego_d2, file.path(dir, "figures", "GO_dotplot_day0_day2_all.png"))
save_dotplot(sig_up_ego_d2, file.path(dir, "figures", "GO_dotplot_day0_day2_up.png"))
save_dotplot(sig_down_ego_d2, file.path(dir, "figures", "GO_dotplot_day0_day2_down.png"))

write.csv(data.frame(ego_d2), file.path(dir, "results", "Day0_Day2.All_DEGs.GOEnrichment.csv"))
write.csv(data.frame(sig_up_ego_d2), file.path(dir, "results", "Day0_Day2.UpReg_DEGs.GOEnrichment.csv"))
write.csv(data.frame(sig_down_ego_d2), file.path(dir, "results", "Day0_Day2.DownReg_DEGs.GOEnrichment.csv"))

### GO: Day0 vs Day3
sig_degs_d3 <- res_df3 %>% filter(diffexpressed != "NOT")
only_up_degs_d3 <- res_df3 %>% filter(diffexpressed == "UP")
only_down_degs_d3 <- res_df3 %>% filter(diffexpressed == "DOWN")

all_gene_names_d3 <- c(res_df3$gene)
sig_deg_names_d3 <- c(sig_degs_d3$gene)
sig_up_names_d3 <- c(only_up_degs_d3$gene)
sig_down_names_d3 <- c(only_down_degs_d3$gene)

ego_d3 <- enrichGO(
  gene = sig_deg_names_d3,
  universe = all_gene_names_d3,
  OrgDb = org_db,
  keyType = "SYMBOL",
  ont = "BP",
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05,
  readable = FALSE)

sig_up_ego_d3 <- enrichGO(
  gene = sig_up_names_d3,
  universe = all_gene_names_d3,
  OrgDb = org_db,
  keyType = "SYMBOL",
  ont = "BP",
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05,
  readable = FALSE)

sig_down_ego_d3 <- enrichGO(
  gene = sig_down_names_d3,
  universe = all_gene_names_d3,
  OrgDb = org_db,
  keyType = "SYMBOL",
  ont = "BP",
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05,
  readable = FALSE)

save_dotplot(ego_d3, file.path(dir, "figures", "GO_dotplot_day0_day3_all.png"))
save_dotplot(sig_up_ego_d3, file.path(dir, "figures", "GO_dotplot_day0_day3_up.png"))
save_dotplot(sig_down_ego_d3, file.path(dir, "figures", "GO_dotplot_day0_day3_down.png"))

write.csv(data.frame(ego_d3), file.path(dir, "results", "Day0_Day3.All_DEGs.GOEnrichment.csv"))
write.csv(data.frame(sig_up_ego_d3), file.path(dir, "results", "Day0_Day3.UpReg_DEGs.GOEnrichment.csv"))
write.csv(data.frame(sig_down_ego_d3), file.path(dir, "results", "Day0_Day3.DownReg_DEGs.GOEnrichment.csv"))

# added by Claude (AI): record how many GO terms each set has
go_counts <- data.frame(
  comparison = c("Day0_Day1", "Day0_Day2", "Day0_Day3"),
  all_DEGs = c(nrow(data.frame(ego_d1)), nrow(data.frame(ego_d2)), nrow(data.frame(ego_d3))),
  up = c(nrow(data.frame(sig_up_ego_d1)), nrow(data.frame(sig_up_ego_d2)), nrow(data.frame(sig_up_ego_d3))),
  down = c(nrow(data.frame(sig_down_ego_d1)), nrow(data.frame(sig_down_ego_d2)), nrow(data.frame(sig_down_ego_d3))))
print(go_counts)
write.csv(go_counts, file.path(dir, "results", "GO_term_counts.csv"), row.names = FALSE)

## GO network plots (teacher's Step 12: pairwise_termsim + emapplot on the all-DEG GO results)
ego_sim_d1 <- enrichplot::pairwise_termsim(ego_d1)
emapplot(ego_sim_d1, showCategory = 50)
ggsave(file.path(dir, "figures", "GO_emapplot_day0_day1_all.png"), plot = last_plot(), width = 10, height = 9, dpi = 300)  # ggsave line added by Claude (AI)

ego_sim_d2 <- enrichplot::pairwise_termsim(ego_d2)
emapplot(ego_sim_d2, showCategory = 50)
ggsave(file.path(dir, "figures", "GO_emapplot_day0_day2_all.png"), plot = last_plot(), width = 10, height = 9, dpi = 300)  # ggsave line added by Claude (AI)

ego_sim_d3 <- enrichplot::pairwise_termsim(ego_d3)
emapplot(ego_sim_d3, showCategory = 50)
ggsave(file.path(dir, "figures", "GO_emapplot_day0_day3_all.png"), plot = last_plot(), width = 10, height = 9, dpi = 300)  # ggsave line added by Claude (AI)

## NLR genes (added by Claude, AI)
## Gene list and types come from a protein-domain scan (Pfam NB-ARC + LRR, pyhmmer);
## details in results/NLR_domain_scan.tsv and results/NLR_domain_scan_README.txt
nlr_genes <- c("Mi-1B", "Mi-1C", "Mi-1E", "Mi-1F", "Mi-1G",
               "LOC100037731", "LOC101055591", "NRC4a", "help1", "tm-2",
               "Bs4", "LOC100037491")
nlr_type <- c("CC-NLR", "CC-NLR", "CC-NLR", "CC-NLR", "CC-NB (no LRR found)",
              "CC-NLR", "CC-NLR", "CC-NLR", "CC-NLR", "CC-NLR",
              "TIR-NLR", "NLR (N-term not found)")

# table: log2FC and UP/DOWN/NOT for each day
nlr_table <- data.frame(
  gene = nlr_genes,
  type = nlr_type,
  Day1_log2FC = res_df$log2FoldChange[match(nlr_genes, res_df$gene)],
  Day1 = res_df$diffexpressed[match(nlr_genes, res_df$gene)],
  Day2_log2FC = res_df2$log2FoldChange[match(nlr_genes, res_df2$gene)],
  Day2 = res_df2$diffexpressed[match(nlr_genes, res_df2$gene)],
  Day3_log2FC = res_df3$log2FoldChange[match(nlr_genes, res_df3$gene)],
  Day3 = res_df3$diffexpressed[match(nlr_genes, res_df3$gene)])
print(nlr_table)
write.csv(nlr_table, file.path(dir, "results", "NLR_genes_DGE.csv"), row.names = FALSE)

# heatmap: 12 NLR genes x 16 samples, samples ordered by day, row z-score (same scaling as the teacher's heatmap)
nlr_mat <- as.data.frame(normalized_counts[normalized_counts$gene %in% nlr_genes, ])
rownames(nlr_mat) <- nlr_mat$gene
sample_order <- c(paste0("Day0_", 1:4), paste0("Day1_", 1:4), paste0("Day2_", 1:4), paste0("Day3_", 1:4))
nlr_mat <- nlr_mat[nlr_genes, sample_order]

col_annot <- data.frame(Day = factor(sub("_.*", "", sample_order)), row.names = sample_order)
row_annot <- data.frame(Type = nlr_type, row.names = nlr_genes)

nlr_heatmap <- pheatmap(nlr_mat,
         color = heat_colors,
         cluster_rows = F,
         cluster_cols = F,
         show_rownames = T,
         border_color = NA,
         fontsize = 10,
         scale = "row",
         annotation_col = col_annot,
         annotation_row = row_annot,
         gaps_col = c(4, 8, 12),
         main = "NLR genes: normalized counts (row z-score)")

png(file.path(dir, "figures", "Heatmap_NLR_genes.png"), width = 9, height = 5, units = "in", res = 300)
grid::grid.draw(nlr_heatmap$gtable)
dev.off()
