
# 1. Load packages

library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)

# 2. Read input files

protein_up <- readLines(
  "C:\\Users\\Ten Dam\\OneDrive\\OneDrive - Radboud Universiteit\\Omics in practice\\protein_up.txt"
)

protein_down <- readLines(
  "C:\\Users\\Ten Dam\\OneDrive\\OneDrive - Radboud Universiteit\\Omics in practice\\protein_down.txt"
)

protein_background <- readLines(
  "C:\\Users\\Ten Dam\\OneDrive\\OneDrive - Radboud Universiteit\\Omics in practice\\protein_background.txt"
)

rna_up <- readLines(
  "C:\\Users\\Ten Dam\\OneDrive\\OneDrive - Radboud Universiteit\\Omics in practice\\rna_up.txt"
)

rna_down <- readLines(
  "C:\\Users\\Ten Dam\\OneDrive\\OneDrive - Radboud Universiteit\\Omics in practice\\rna_down.txt"
)

rna_background <- readLines(
  "C:\\Users\\Ten Dam\\OneDrive\\OneDrive - Radboud Universiteit\\Omics in practice\\rna_background.txt"
)

# 3. Convert gene symbols to Entrez IDs

protein_up_mapped <- bitr(
  protein_up,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

protein_down_mapped <- bitr(
  protein_down,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

protein_background_mapped <- bitr(
  protein_background,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

rna_up_mapped <- bitr(
  rna_up,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

rna_down_mapped <- bitr(
  rna_down,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

rna_background_mapped <- bitr(
  rna_background,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

# 4. Prepare gene lists and backgrounds

protein_up_genes <- unique(protein_up_mapped$ENTREZID)
protein_down_genes <- unique(protein_down_mapped$ENTREZID)
protein_bg <- unique(protein_background_mapped$ENTREZID)

protein_up_genes_in_bg <- intersect(protein_up_genes, protein_bg)
protein_down_genes_in_bg <- intersect(protein_down_genes, protein_bg)

rna_up_genes <- unique(rna_up_mapped$ENTREZID)
rna_down_genes <- unique(rna_down_mapped$ENTREZID)
rna_bg <- unique(rna_background_mapped$ENTREZID)

rna_up_genes_in_bg <- intersect(rna_up_genes, rna_bg)
rna_down_genes_in_bg <- intersect(rna_down_genes, rna_bg)

# 5. Run GO enrichment analyses

go_protein_up <- enrichGO(
  gene = protein_up_genes_in_bg,
  universe = protein_bg,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05,
  readable = TRUE
)

go_protein_down <- enrichGO(
  gene = protein_down_genes_in_bg,
  universe = protein_bg,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05,
  readable = TRUE
)

go_rna_up <- enrichGO(
  gene = rna_up_genes_in_bg,
  universe = rna_bg,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05,
  readable = TRUE
)

go_rna_down <- enrichGO(
  gene = rna_down_genes_in_bg,
  universe = rna_bg,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05,
  readable = TRUE
)

# 6. Convert results to data frames

go_protein_up_df <- as.data.frame(go_protein_up)
go_protein_down_df <- as.data.frame(go_protein_down)
go_rna_up_df <- as.data.frame(go_rna_up)
go_rna_down_df <- as.data.frame(go_rna_down)

# 7. Select 10 best GO terms

protein_up_plot_data <- head(
  go_protein_up_df[order(go_protein_up_df$p.adjust), ],
  10
)

protein_down_plot_data <- head(
  go_protein_down_df[order(go_protein_down_df$p.adjust), ],
  10
)

rna_up_plot_data <- head(
  go_rna_up_df[order(go_rna_up_df$p.adjust), ],
  10
)

rna_down_plot_data <- head(
  go_rna_down_df[order(go_rna_down_df$p.adjust), ],
  10
)

# 8. Plot protein upregulated genes

protein_up_plot <- ggplot(
  protein_up_plot_data,
  aes(
    x = Count,
    y = reorder(Description, -p.adjust),
    fill = p.adjust
  )
) +
  geom_col() +
  scale_fill_gradient(low = "red", high = "blue") +
  labs(
    title = "GO enrichment - Protein upregulated genes",
    x = "Gene count",
    y = "GO term",
    fill = "Adjusted p-value"
  ) +
  theme_minimal()

print(protein_up_plot)

# 9. Plot protein downregulated genes

protein_down_plot <- ggplot(
  protein_down_plot_data,
  aes(
    x = Count,
    y = reorder(Description, -p.adjust),
    fill = p.adjust
  )
) +
  geom_col() +
  scale_fill_gradient(low = "red", high = "blue") +
  labs(
    title = "GO enrichment - Protein downregulated genes",
    x = "Gene count",
    y = "GO term",
    fill = "Adjusted p-value"
  ) +
  theme_minimal()

print(protein_down_plot)

# 10. Plot RNA upregulated genes

rna_up_plot <- ggplot(
  rna_up_plot_data,
  aes(
    x = Count,
    y = reorder(Description, -p.adjust),
    fill = p.adjust
  )
) +
  geom_col() +
  scale_fill_gradient(low = "red", high = "blue") +
  labs(
    title = "GO enrichment - RNA upregulated genes",
    x = "Gene count",
    y = "GO term",
    fill = "Adjusted p-value"
  ) +
  theme_minimal()

print(rna_up_plot)

# 11. Plot RNA downregulated genes

rna_down_plot <- ggplot(
  rna_down_plot_data,
  aes(
    x = Count,
    y = reorder(Description, -p.adjust),
    fill = p.adjust
  )
) +
  geom_col() +
  scale_fill_gradient(low = "red", high = "blue") +
  labs(
    title = "GO enrichment - RNA downregulated genes",
    x = "Gene count",
    y = "GO term",
    fill = "Adjusted p-value"
  ) +
  theme_minimal()

print(rna_down_plot)

