# go_day2_vs_day3.R -- written by Claude (AI)
# GO enrichment of the genes that differ between Day 3 and Day 2 (direct comparison from day2_vs_day3.R).
# Same settings as the per-day GO analysis in Tomato_Project_Rebecca.R:
# Biological Process, tomato OrgDb (AH119847), SYMBOL keys, universe = all tested genes, BH, q < 0.05.
library("AnnotationHub")
library("clusterProfiler")
library("enrichplot")
library("ggplot2")

dir <- "/Users/rebeccahuang/Desktop/Tomato_DGE/"
ah <- AnnotationHub()
org_db <- ah[["AH119847"]]

res23 <- read.csv(file.path(dir, "results", "Day2_Day3.DGE.csv"))
all_names <- res23$gene
higher_d3 <- res23$gene[res23$diffexpressed == "UP"]    # higher on Day 3 than Day 2
lower_d3  <- res23$gene[res23$diffexpressed == "DOWN"]  # lower on Day 3 than Day 2

run_go <- function(genes) {
  enrichGO(gene = genes, universe = all_names, OrgDb = org_db, keyType = "SYMBOL",
           ont = "BP", pAdjustMethod = "BH", qvalueCutoff = 0.05, readable = FALSE)
}
ego_hi <- run_go(higher_d3)
ego_lo <- run_go(lower_d3)

write.csv(data.frame(ego_hi), file.path(dir, "results", "Day2_Day3.HigherOnDay3.GOEnrichment.csv"))
write.csv(data.frame(ego_lo), file.path(dir, "results", "Day2_Day3.LowerOnDay3.GOEnrichment.csv"))

save_plot <- function(ego, out_png) {
  if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
    p <- dotplot(ego, showCategory = 50)
    ggsave(out_png, plot = p, width = 9, height = 14, dpi = 300)
  } else {
    cat("No enriched GO terms for", out_png, "\n")
  }
}
save_plot(ego_hi, file.path(dir, "figures", "GO_dotplot_day2_day3_higher_on_day3.png"))
save_plot(ego_lo, file.path(dir, "figures", "GO_dotplot_day2_day3_lower_on_day3.png"))

sink(file.path(dir, "results", "Day2_Day3_GO_summary.txt"))
cat("genes higher on Day 3:", length(higher_d3), " lower on Day 3:", length(lower_d3), "\n")
cat("GO terms (higher on Day 3):", nrow(as.data.frame(ego_hi)), "\n")
cat("GO terms (lower on Day 3):", nrow(as.data.frame(ego_lo)), "\n")
sink()
