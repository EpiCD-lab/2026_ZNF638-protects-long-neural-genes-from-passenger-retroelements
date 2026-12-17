# TE counts per gene, sense vs antisense, compared between two gene groups:
# Inputs: one BED file per orientation x TE category x gene group, named
#   <sense|antisense>_<category>_<group tag><suffix>.bed
# Tab-separated, no header: column 3 = feature type ("gene" rows are used),
# column 9 = GTF attributes (with gene_name), column 10 = TE count

# Set global variables:
BED_DIR    <- ""   # folder containing the BED files
OUTPUT_DIR <- ""   # folder for the results

GROUP1_TAG  <- ""   # group tag in file names, genes of interest
GROUP2_TAG  <- ""   # group tag in file names, comparison genes
GROUP1_NAME <- "Genes of interest"
GROUP2_NAME <- "Other genes"
FILE_SUFFIX <- ""   # anything between the group tag and .bed

# Panel title = tag used in the file names
categories <- c(Retrogenes = "retro", Pseudogenes = "pseudo",
                LINEs = "LINE", SINEs = "SINE", LTRs = "LTR")

y_axis_label <- "Retroelement count per gene (log10)"

# Load required packages:
for (pkg in c("ggplot2", "patchwork", "scales", "dplyr")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
  library(pkg, character.only = TRUE)
}

# 1. Functions:
# Read one BED file, keep "gene" rows and sum the counts per gene_name
read_counts <- function(orientation, category, group_tag, group_name) {
  filepath <- file.path(BED_DIR, paste0(tolower(orientation), "_", categories[[category]], "_",
                                        group_tag, FILE_SUFFIX, ".bed"))
  if (file.size(filepath) %in% 0) return(NULL)   # empty file = no data

  read.table(filepath, header = FALSE, sep = "\t", quote = "", stringsAsFactors = FALSE) %>%
    filter(tolower(trimws(V3)) == "gene") %>%
    mutate(Gene_Name = ifelse(grepl('gene_name "', V9),
                              sub('.*gene_name "([^"]+)".*', "\\1", V9), V9)) %>%
    group_by(Gene_Name) %>%
    summarise(count = sum(as.numeric(V10), na.rm = TRUE), .groups = "drop") %>%
    mutate(Orientation = orientation, Gene_Group = group_name, Category = category)
}

# Violin/box plot for one TE category (genes with a count of 0 are excluded: log scale)
plot_violin_box <- function(df, plot_title) {
  df <- df %>%
    filter(count > 0) %>%
    mutate(Gene_Group = factor(Gene_Group, levels = c(GROUP1_NAME, GROUP2_NAME)))

  n_labels <- df %>%
    group_by(Orientation, Gene_Group) %>%
    summarise(n = n(), y_pos = max(count) * 1.5, .groups = "drop") %>%
    mutate(label = paste0("n=", n))

  ggplot(df, aes(x = Orientation, y = count, fill = Gene_Group)) +
    geom_violin(alpha = 0.5, width = 0.5, color = "black",
                position = position_dodge(width = 0.8, preserve = "total")) +
    geom_boxplot(alpha = 0.5, outlier.alpha = 0.2, width = 0.3, color = "black",
                 position = position_dodge(width = 0.8, preserve = "total"),
                 show.legend = FALSE) +
    geom_text(data = n_labels,
              aes(x = Orientation, y = y_pos, label = label, group = Gene_Group),
              position = position_dodge(width = 0.8),
              size = 2.8, fontface = "bold", vjust = 0, inherit.aes = FALSE) +
    scale_y_log10(labels = comma_format(), limits = c(NA, max(n_labels$y_pos) * 2)) +
    scale_fill_manual(values = setNames(c("pink3", "grey50"), c(GROUP1_NAME, GROUP2_NAME)),
                      drop = FALSE) +
    theme_classic() +
    labs(title = plot_title, y = y_axis_label, x = "", fill = "") +
    theme(axis.text = element_text(size = 10))
}

# 2. Read all BED files:
file_grid <- expand.grid(orientation = c("Sense", "Antisense"),
                         category = names(categories),
                         group = 1:2, stringsAsFactors = FALSE)

counts_df <- bind_rows(Map(read_counts,
                           file_grid$orientation,
                           file_grid$category,
                           c(GROUP1_TAG, GROUP2_TAG)[file_grid$group],
                           c(GROUP1_NAME, GROUP2_NAME)[file_grid$group]))

# 3. Multipanel plot:
panels <- lapply(names(categories), function(cat_name) {
  plot_violin_box(filter(counts_df, Category == cat_name), cat_name)
})

p_combined <- wrap_plots(panels) +
  plot_layout(guides = "collect", axes = "collect_y") &
  theme(legend.position = "bottom",
        legend.text     = element_text(size = 9),
        legend.title    = element_text(size = 9),
        legend.key.size = unit(0.4, "cm"))

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(OUTPUT_DIR, "TE_counts_multi_panel.pdf"), p_combined, width = 14, height = 6)
ggsave(file.path(OUTPUT_DIR, "TE_counts_multi_panel.png"), p_combined, width = 14, height = 6)