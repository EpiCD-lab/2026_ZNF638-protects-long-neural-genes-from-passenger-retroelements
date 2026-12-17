# Total intronic length per gene ID, compared between two gene groups:
# Inputs: two BED files of introns (chrom, start, end, gene ID), no header

# Set global variables:
GROUP1_BED <- ""   # introns of the genes of interest (brain_enriched)
GROUP2_BED <- ""   # introns of the comparison genes (other_genes)
OUTPUT_DIR <- ""   # folder for the results

GROUP1_NAME <- "Brain enriched genes"
GROUP2_NAME <- "Other genes"

# Load required packages:
for (pkg in c("dplyr", "ggplot2", "scales", "rstatix", "coin")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

library(dplyr)
library(ggplot2)
library(scales)
library(rstatix)

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# 1. Read BED files:
group1_bed <- read.delim(GROUP1_BED, header = FALSE)
group2_bed <- read.delim(GROUP2_BED, header = FALSE)

# 2. Total intronic length per gene ID (V4):
gene_level_df <- bind_rows(
  group1_bed %>% mutate(group = GROUP1_NAME),
  group2_bed %>% mutate(group = GROUP2_NAME)
) %>%
  group_by(group, V4) %>% # Group by gene group and unique gene ID
  summarise(
    total_intron_length = sum(V3 - V2, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(log10_total_length = log10(total_intron_length),
         group = factor(group, levels = c(GROUP1_NAME, GROUP2_NAME)))

# 3. Gene counts (n) and y-positions for labels per group:
n_labels <- gene_level_df %>%
  group_by(group) %>%
  summarise(
    n_genes = n_distinct(V4),
    max_length = max(log10_total_length, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    label = paste0(comma(n_genes), " ENSEMBL IDs"),
    y_pos = max_length + 0.3
  )

max_val <- max(gene_level_df$log10_total_length, na.rm = TRUE)

# 4. Plot:
intron_plot <- ggplot(gene_level_df, aes(x = group, y = log10_total_length, fill = group)) +
  geom_violin(alpha = 0.5, width = 0.5, color = "black", trim = FALSE) +
  geom_boxplot(alpha = 0.5, outlier.alpha = 0.2, width = 0.15,
               color = "black", show.legend = FALSE) +
  geom_text(
    data = n_labels,
    aes(x = group, y = y_pos, label = label),
    size = 2.8,
    fontface = "bold",
    vjust = 0,
    inherit.aes = FALSE
  ) +
  scale_y_continuous(
    labels = label_math(10^.x), # Format ticks as 10^3, 10^4, 10^5, etc.
    limits = c(NA, max_val + 0.6)
  ) +
  scale_fill_manual(values = setNames(c("pink3", "grey50"), c(GROUP1_NAME, GROUP2_NAME))) +
  theme_classic() +
  labs(y = expression(bold("Total Intronic Length (log10(bp))")), x = "", fill = "") +
  theme(axis.text = element_text(size = 10),
        legend.position = "none")

ggsave(file.path(OUTPUT_DIR, "total_intronic_length.png"), intron_plot)
ggsave(file.path(OUTPUT_DIR, "total_intronic_length.pdf"), intron_plot)

# 5. Wilcoxon test & effect size:
stat_test <- gene_level_df %>%
  wilcox_test(log10_total_length ~ group) %>%
  add_significance()

effect_size <- gene_level_df %>% wilcox_effsize(log10_total_length ~ group)

write.csv(left_join(stat_test, effect_size, by = c(".y.", "group1", "group2", "n1", "n2")),
          file.path(OUTPUT_DIR, "total_intronic_length_stats.csv"), row.names = FALSE)