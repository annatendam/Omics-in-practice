
# ============================================================
# INTEGRATIVE RNA-PROTEIN ANALYSIS
# Drug vs No drug (4d vs 0h)
# ============================================================


# 1. LOAD LIBRARIES
library(DESeq2)
library(ggplot2)


# 2. LOAD DATA

# RNA-seq results
rna <- read.csv(
  "/scratch/Omics_in_practice/Anna/DESeq2_4d_vs_0h_results.csv",
  header = TRUE
)

# Proteomics results
prot <- read.delim(
  "/scratch/Omics_in_practice/Anna/proteomics_cleaned.tsv",
  header = TRUE,
  check.names = FALSE
)

# Gene mapping
mapping <- read.delim(
  "/scratch/Omics_in_practice/Anna/projects/brbseq/results/starsolo/Solo.out/Gene/raw/features.tsv",
  header = FALSE
)

colnames(mapping) <- c("gene_id", "gene_symbol", "gene_type")


# 3. MAP RNA GENE IDS TO GENE SYMBOLS

# Remove version numbers
rna$gene_id <- sub("\\..*", "", rna$gene)
mapping$gene_id <- sub("\\..*", "", mapping$gene_id)

# Merge RNA data with gene mapping
rna <- merge(
  rna,
  mapping[, c("gene_id", "gene_symbol")],
  by = "gene_id"
)

# Check number of mapped genes
nrow(rna)


# 4. DETERMINE RNA SIGNIFICANCE

# RNA significant:
# padj < 0.05 and |log2FoldChange| >= 1

rna$rna_significant <- !is.na(rna$padj) &
  rna$padj < 0.05 &
  abs(rna$log2FoldChange) >= 1

table(rna$rna_significant)


# 5. CLEAN PROTEOMICS DATA

# Remove missing gene symbols and ambiguous symbols
prot <- prot[
  !is.na(prot$gene_symbol) &
  prot$gene_symbol != "" &
  !grepl("[;,]", prot$gene_symbol),
]

# Keep only unique gene symbols
gene_counts <- table(prot$gene_symbol)

unique_genes <- names(
  gene_counts[gene_counts == 1]
)

prot_unique <- prot[
  prot$gene_symbol %in% unique_genes,
]


# 6. DETERMINE PROTEIN SIGNIFICANCE

# Protein significant:
# q < 0.05, without an additional fold-change cutoff

prot_unique$protein_significant <-
  !is.na(prot_unique$protein_q) &
  prot_unique$protein_q < 0.05

table(prot_unique$protein_significant)


# 7. CORRECT PROTEIN LOG2 FOLD CHANGE DIRECTION

# Original protein_log2FC has the opposite direction.
# We want Drug - No drug.

prot_unique$protein_log2FC_corrected <-
  -prot_unique$protein_log2FC


# 8. MATCH RNA AND PROTEIN DATA

matched <- merge(
  rna,
  prot_unique,
  by = "gene_symbol"
)

# Number of matched genes
nrow(matched)


# 9. CALCULATE CORRELATIONS

# Spearman correlation (primary analysis)
cor.test(
  matched$log2FoldChange,
  matched$protein_log2FC_corrected,
  method = "spearman",
  exact = FALSE
)

# Pearson correlation (complementary analysis)
cor.test(
  matched$log2FoldChange,
  matched$protein_log2FC_corrected,
  method = "pearson"
)


# 10. CLASSIFY GENES INTO FIVE CATEGORIES

matched$category <- "neither"

# Both significant, same direction
matched$category[
  matched$rna_significant &
  matched$protein_significant &
  sign(matched$log2FoldChange) ==
  sign(matched$protein_log2FC_corrected)
] <- "both, same direction"

# Both significant, opposite direction
matched$category[
  matched$rna_significant &
  matched$protein_significant &
  sign(matched$log2FoldChange) !=
  sign(matched$protein_log2FC_corrected)
] <- "both, opposite direction"

# RNA only
matched$category[
  matched$rna_significant &
  !matched$protein_significant
] <- "RNA only"

# Protein only
matched$category[
  !matched$rna_significant &
  matched$protein_significant
] <- "protein only"

# Check category counts
table(matched$category)


# 11. CREATE FINAL RNA-PROTEIN SCATTERPLOT

p <- ggplot(matched, aes(
  x = log2FoldChange,
  y = protein_log2FC_corrected,
  colour = category
)) +
  geom_hline(
    yintercept = 0,
    colour = "grey75"
  ) +
  geom_vline(
    xintercept = 0,
    colour = "grey75"
  ) +
  geom_point(
    alpha = 0.6,
    size = 1.5
  ) +
  scale_colour_manual(values = c(
    "both, same direction" = "darkgreen",
    "both, opposite direction" = "red",
    "RNA only" = "orange",
    "protein only" = "blue",
    "neither" = "grey70"
  )) +
  labs(
    title = "RNA-protein comparison: Drug vs No drug",
    x = "RNA log2FoldChange (Drug - No drug)",
    y = "Protein log2FoldChange (Drug - No drug)",
    colour = "Category"
  ) +
  theme_classic()

# Display plot
print(p)


# 12. SAVE RESULTS

# Save matched dataset
write.table(
  matched,
  "/scratch/Omics_in_practice/Anna/results/matched_RNA_protein.tsv",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# Save scatterplot
ggsave(
  "/scratch/Omics_in_practice/Anna/results/figures/RNA_protein_scatterplot.png",
  plot = p,
  width = 8,
  height = 6,
  dpi = 300
)
