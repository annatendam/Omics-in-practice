# ==========================================
# Differential expression analysis: 4d vs 0h
# ==========================================

# 1. Load packages
library(DESeq2)
library(ggplot2)

# 2. Read UMI counts
umi_counts <- read.table(
  "/scratch/Omics_in_practice/Anna/projects/brbseq/results/umi_counts.txt",
  header = TRUE,
  sep = "\t",
  row.names = 1,
  check.names = FALSE
)

# 3. Create timepoints
timepoints <- c("0h", "6h", "1d", "2d",
                "3d", "4d", "7d", "8d")

# Assign timepoints based on sample numbers
sample_numbers <- as.numeric(colnames(umi_counts))
sample_timepoints <- rep(timepoints, times = 3)

colData <- data.frame(
  timepoint = factor(
    sample_timepoints[match(sample_numbers, 1:24)],
    levels = timepoints
  ),
  row.names = colnames(umi_counts)
)

# 4. Create DESeq2 dataset
DESeq2_K562 <- DESeqDataSetFromMatrix(
  countData = as.matrix(umi_counts),
  colData = colData,
  design = ~ timepoint
)

# 5. Filter genes
keep <- rowSums(counts(DESeq2_K562)) > 10
DESeq2_K562 <- DESeq2_K562[keep, ]

# 6. Set 0h as reference
DESeq2_K562$timepoint <- relevel(
  DESeq2_K562$timepoint,
  ref = "0h"
)

# 7. Run DESeq2
DESeq2_K562 <- DESeq(DESeq2_K562)

# 8. Compare 4d vs 0h
res_4d <- results(
  DESeq2_K562,
  contrast = c("timepoint", "4d", "0h"),
  alpha = 0.05
)

# 9. View results
summary(res_4d)

# 10. Convert results to dataframe
res_df <- as.data.frame(res_4d)
res_df$gene <- rownames(res_df)

# Remove missing values
res_df <- res_df[
  !is.na(res_df$padj) &
  !is.na(res_df$log2FoldChange),
]

# 11. Classify genes
# Only significant genes with |log2FoldChange| >= 1 are colored
res_df$significance <- "Not significant"

res_df$significance[
  res_df$padj < 0.05 &
  res_df$log2FoldChange >= 1
] <- "Upregulated"

res_df$significance[
  res_df$padj < 0.05 &
  res_df$log2FoldChange <= -1
] <- "Downregulated"

# 12. Count genes in each category
table(res_df$significance)

# 13. Create volcano plot
ggplot(res_df, aes(
  x = log2FoldChange,
  y = -log10(padj),
  color = significance
)) +
  geom_point(size = 1.5, alpha = 0.7) +
  scale_color_manual(values = c(
    "Not significant" = "grey",
    "Upregulated" = "red",
    "Downregulated" = "blue"
  )) +
  geom_vline(
    xintercept = c(-1, 1),
    linetype = "dashed"
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed"
  ) +
  theme_classic() +
  labs(
    title = "Differential gene expression: 4d vs 0h",
    x = "Log2 Fold Change",
    y = "-log10(adjusted p-value)",
    color = "Significance"
  )

# 14. Save results
write.csv(
  res_df,
  "/scratch/Omics_in_practice/Anna/DESeq2_4d_vs_0h_results.csv",
  row.names = FALSE
)
