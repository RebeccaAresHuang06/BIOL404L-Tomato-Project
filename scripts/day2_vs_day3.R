# day2_vs_day3.R -- written by Claude (AI)
# Directly compares Day 3 with Day 2 (all other comparisons in the project are each day vs Day 0 = mock).
# Uses the dds object saved by Tomato_Project_Rebecca.R, the same DESeq2 + apeglm steps,
# and the same cut-offs (|log2FC| > 1 and padj < 0.05).
library("DESeq2")
library("apeglm")

dir <- "/Users/rebeccahuang/Desktop/Tomato_DGE/"
load(file.path(dir, "results", "Slyc.DDS.rda"))

# make Day 2 the reference level so that apeglm can shrink the "3 vs 2" coefficient
dds23 <- dds
dds23$Days.Post.Infection <- relevel(dds23$Days.Post.Infection, ref = "2")
dds23 <- DESeq(dds23)
print(resultsNames(dds23))

res23 <- results(dds23, contrast = c("Days.Post.Infection", "3", "2"), test = "Wald")
res23_ape <- lfcShrink(dds23, coef = "Days.Post.Infection_3_vs_2", type = "apeglm", res = res23)

res23_df <- as.data.frame(res23_ape)
res23_df$gene <- rownames(res23_df)
res23_df <- res23_df[!is.na(res23_df$padj), ]
res23_df$diffexpressed <- ifelse(res23_df$log2FoldChange > 1 & res23_df$padj < 0.05, "UP",
                          ifelse(res23_df$log2FoldChange < -1 & res23_df$padj < 0.05, "DOWN", "NOT"))

write.csv(res23_df[, c("gene", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj", "diffexpressed")],
          file.path(dir, "results", "Day2_Day3.DGE.csv"), row.names = FALSE)

sink(file.path(dir, "results", "Day2_Day3_summary.txt"))
print(resultsNames(dds23))
print(table(res23_df$diffexpressed))
sink()
