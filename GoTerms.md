

# Load ggplot2
library(ggplot2)
library(dplyr)

# 6. Convert RNA results to data frames

go_rna_up_df <- as.data.frame(go_rna_up)
go_rna_down_df <- as.data.frame(go_rna_down)


# 7. Calculate Rich factor

go_rna_up_df$RichFactor <- go_rna_up_df$Count /
  as.numeric(sub("/.*", "", go_rna_up_df$BgRatio))

go_rna_down_df$RichFactor <- go_rna_down_df$Count /
  as.numeric(sub("/.*", "", go_rna_down_df$BgRatio))


# 8. Select top 10 GO terms based on adjusted p-value

rna_up_plot_data <- head(
  go_rna_up_df[order(go_rna_up_df$p.adjust), ],
  10
)

rna_down_plot_data <- head(
  go_rna_down_df[order(go_rna_down_df$p.adjust), ],
  10
)


# 9. Plot RNA upregulated genes

rna_up_plot <- ggplot(
  rna_up_plot_data,
  aes(
    x = RichFactor,
    y = reorder(Description, RichFactor),
    fill = p.adjust
  )
) +
  geom_col() +
  scale_fill_gradient(low = "red", high = "blue") +
  labs(
    title = "GO enrichment - RNA upregulated genes",
    x = "Rich factor",
    y = "GO term",
    fill = "Adjusted p-value"
  ) +
  theme_minimal()

print(rna_up_plot)


# 10. Plot RNA downregulated genes

rna_down_plot <- ggplot(
  rna_down_plot_data,
  aes(
    x = RichFactor,
    y = reorder(Description, RichFactor),
    fill = p.adjust
  )
) +
  geom_col() +
  scale_fill_gradient(low = "red", high = "blue") +
  labs(
    title = "GO enrichment - RNA downregulated genes",
    x = "Rich factor",
    y = "GO term",
    fill = "Adjusted p-value"
  ) +
  theme_minimal()

print(rna_down_plot)
