# FIMO motif positions mapped onto a consensus sequence:
# Inputs per group:
#   - alignment fasta with the consensus as FIRST record, sequences added with
#     MAFFT --add --keeplength, headers like >chr1:1000-7000(-)
#   - FIMO results table (.tsv), sequence_name = chromosome, genomic coordinates
# Check once that extracted sequences are not off by one against your annotation
# (e.g. compare one element with: samtools faidx genome.fa chr:start-stop)

# Set global variables:
OUTPUT_DIR <- ""   # folder for the results

# One entry per group; use the same names, in the same order, in both lists
alignment_files <- c(
  group1 = "",
  group2 = ""
)

fimo_files <- c(
  group1 = "",
  group2 = ""
)

# One colour per group
group_colours <- setNames(c("orange", "#8C8C8C"), names(alignment_files))

consensus_name      <- "L1HS"  # used in axis titles
consensus_fimo_file <- NULL    # FIMO results on the consensus itself (NULL = skip motif track)

# Load required packages:
for (pkg in c("dplyr", "tidyr", "ggplot2", "readr", "BiocManager")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
for (pkg in c("Biostrings", "IRanges")) {
  if (!requireNamespace(pkg, quietly = TRUE)) BiocManager::install(pkg, update = FALSE)
}

library(Biostrings)
library(dplyr)
library(tidyr)
library(ggplot2)
library(readr)
library(IRanges)

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
out_path <- function(x) file.path(OUTPUT_DIR, x)
x_title  <- paste("Position along", consensus_name, "consensus (bp)")

# 1. Functions:
# --- parse alignment headers like >chr1:1000-7000(-) (an optional "name::" prefix is allowed) ---
# The consensus record (first in the file) is flagged and dropped downstream
parse_headers <- function(alignment_fasta) {
  hdr <- names(readDNAStringSet(alignment_fasta))
  
  tibble(
    header       = hdr,
    is_consensus = seq_along(hdr) == 1,
    chrom        = sub("^([^:]*::)?([^:]+):.*", "\\2", hdr),
    seq_start    = suppressWarnings(as.numeric(sub(".*:(\\d+)-\\d+.*", "\\1", hdr))),
    seq_stop     = suppressWarnings(as.numeric(sub(".*-([0-9]+)\\(.*", "\\1", hdr))),
    elem_strand  = sub(".*\\(([+-])\\).*", "\\1", hdr)
  )
}

# --- assign each motif to its element by chrom + range ---
assign_motifs_to_elements <- function(fimo_df, headers, group_label) {
  headers_real <- headers %>%
    filter(!is_consensus, !is.na(chrom), !is.na(seq_start), !is.na(seq_stop))
  
  fimo_df %>%
    left_join(headers_real, by = c("sequence_name" = "chrom"),
              relationship = "many-to-many") %>%
    filter(!is.na(seq_start), start >= seq_start & stop <= seq_stop) %>%
    mutate(group = group_label)
}

# --- genomic -> local, strand-corrected, 1-based coordinates ---
add_local_coords <- function(df) {
  df %>%
    mutate(
      local_start = if_else(elem_strand == "+", start - seq_start, seq_stop - stop),
      local_stop  = if_else(elem_strand == "+", stop  - seq_start, seq_stop - start)
    ) %>%
    mutate(local_start = local_start + 1,
           local_stop  = local_stop + 1)
}

# --- local position -> consensus position via keeplength alignment ---
map_group_to_consensus <- function(alignment_fasta, motifs_df) {
  aln_seqs <- readDNAStringSet(alignment_fasta)[-1]  # drop consensus record
  
  results <- vector("list", length(aln_seqs))
  
  for (i in seq_along(aln_seqs)) {
    nm <- names(aln_seqs)[i]
    seq_chars <- strsplit(as.character(aln_seqs[[i]]), "")[[1]]
    is_gap    <- seq_chars == "-"
    local_pos <- cumsum(!is_gap)
    local_pos[is_gap] <- NA
    
    lookup <- tibble(local_pos = local_pos, consensus_pos = seq_along(seq_chars)) %>%
      filter(!is.na(local_pos))
    
    seq_motifs <- motifs_df %>% filter(header == nm)
    if (nrow(seq_motifs) == 0) next
    
    results[[i]] <- seq_motifs %>%
      left_join(lookup, by = c("local_start" = "local_pos")) %>%
      rename(consensus_start = consensus_pos) %>%
      left_join(lookup, by = c("local_stop" = "local_pos")) %>%
      rename(consensus_stop = consensus_pos)
  }
  
  bind_rows(results)
}

# --- full per-group pipeline ---
process_group <- function(group_label, fimo_path, alignment_path) {
  fimo_df <- read_tsv(fimo_path, comment = "#", show_col_types = FALSE)
  headers <- parse_headers(alignment_path)
  
  motifs <- assign_motifs_to_elements(fimo_df, headers, group_label)
  if (nrow(motifs) == 0) return(NULL)
  
  map_group_to_consensus(alignment_path, add_local_coords(motifs))
}

# 2. Run pipeline for all groups:
all_results <- lapply(names(alignment_files), function(g) {
  process_group(g, fimo_files[[g]], alignment_files[[g]])
})

fimo_consensus_df <- bind_rows(all_results) %>%
  filter(!is.na(consensus_start), !is.na(consensus_stop)) %>%
  mutate(consensus_mid = (consensus_start + consensus_stop) / 2,
         group = factor(group, levels = names(alignment_files)))

# 3. Motif positions along the consensus:
write_csv(fimo_consensus_df, out_path("motifs_consensus_coords.csv"))

# n_seq = total sequences per group (minus consensus), n_motif = mapped motif hits
n_seq_df <- tibble(
  group = names(alignment_files),
  n_seq = sapply(alignment_files, function(f) length(readDNAStringSet(f)) - 1)
)

n_motif_df <- fimo_consensus_df %>%
  mutate(group = as.character(group)) %>%
  count(group, name = "n_motif")

group_counts <- n_seq_df %>%
  left_join(n_motif_df, by = "group") %>%
  mutate(n_motif = replace_na(n_motif, 0))

legend_labels <- setNames(
  paste0(group_counts$group,
         "\n(Nseq=", group_counts$n_seq, ", Nmotif=", group_counts$n_motif, ")"),
  group_counts$group
)

ggplot(fimo_consensus_df, aes(x = consensus_mid, fill = group)) +
  geom_histogram(alpha = 0.5, position = "identity", bins = 50) +
  scale_fill_manual(values = group_colours, labels = legend_labels) +
  labs(x = x_title, y = "Motif count (FIMO)", fill = "") +
  theme_classic() +
  theme(legend.position = "bottom",
        legend.key.height = unit(0.5, "cm"),
        legend.text       = element_text(size = 9, lineheight = 1),
        axis.text         = element_text(size = 14),
        axis.title        = element_text(size = 14),
        aspect.ratio      = 1) +
  guides(fill = guide_legend(byrow = TRUE))

ggsave(out_path("motif_positions_consensus_overlay.pdf"))
ggsave(out_path("motif_positions_consensus_overlay.png"), width = 8)

# 4. Sequence spans along consensus (per-group facets):
get_sequence_spans <- function(alignment_fasta, group_label) {
  aln_seqs <- readDNAStringSet(alignment_fasta)[-1]  # drop consensus record
  
  bind_rows(lapply(seq_along(aln_seqs), function(i) {
    seq_chars   <- strsplit(as.character(aln_seqs[[i]]), "")[[1]]
    nongap_cols <- which(seq_chars != "-")
    
    tibble(
      group           = group_label,
      seq_name        = names(aln_seqs)[i],
      seq_index       = i,
      consensus_start = min(nongap_cols),
      consensus_stop  = max(nongap_cols),
      n_bases         = length(nongap_cols)
    )
  }))
}

# order sequences within each group by where they start (waterfall)
seq_spans_df <- bind_rows(lapply(names(alignment_files), function(g) {
  get_sequence_spans(alignment_files[[g]], g)
})) %>%
  group_by(group) %>%
  arrange(consensus_start, .by_group = TRUE) %>%
  mutate(plot_y = row_number()) %>%
  ungroup() %>%
  mutate(group = factor(group, levels = names(alignment_files)),
         consensus_mid = (consensus_start + consensus_stop) / 2)

write_csv(seq_spans_df, out_path("sequence_spans_consensus_coords.csv"))

ggplot(seq_spans_df, aes(y = plot_y, colour = group)) +
  geom_segment(aes(x = consensus_start, xend = consensus_stop, yend = plot_y),
               linewidth = 0.3) +
  scale_colour_manual(values = group_colours, guide = "none") +
  facet_wrap(~ group, scales = "free_y") +
  labs(x = x_title, y = "Sequence (ordered by start position)") +
  theme_classic() +
  theme(strip.text   = element_text(size = 10),
        axis.text.y  = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.x  = element_text(size = 12),
        axis.title   = element_text(size = 14))

ggsave(out_path("sequence_spans_consensus_facets.pdf"))
ggsave(out_path("sequence_spans_consensus_facets.png"), width = 10, height = 8)

# 5. Merged histogram of sequence midpoints along consensus (density, per group):
ggplot(seq_spans_df, aes(x = consensus_mid, y = after_stat(density), fill = group)) +
  geom_histogram(alpha = 0.5, position = "identity", bins = 50) +
  scale_fill_manual(values = group_colours) +
  labs(x = x_title, y = "Frequency", fill = "") +
  theme_classic() +
  theme(legend.position = "bottom",
        axis.text       = element_text(size = 14),
        axis.title      = element_text(size = 14),
        aspect.ratio    = 1)

ggsave(out_path("sequence_freq_consensus_overlay.pdf"))
ggsave(out_path("sequence_freq_consensus_overlay.png"), width = 8)

# 6. Sequence length summary per group:
seq_length_summary <- seq_spans_df %>%
  group_by(group) %>%
  summarise(
    n_seq      = n(),
    mean_len   = mean(n_bases),
    median_len = median(n_bases),
    sd_len     = sd(n_bases),
    min_len    = min(n_bases),
    max_len    = max(n_bases),
    .groups    = "drop"
  )

write_csv(seq_length_summary, out_path("sequence_length_summary_per_group.csv"))

# 7. Motif track along the consensus sequence:
if (!is.null(consensus_fimo_file)) {
  # overlapping motifs are placed on separate rows
  consensus_motifs <- read_tsv(consensus_fimo_file, comment = "#", show_col_types = FALSE) %>%
    mutate(track_row = disjointBins(IRanges(start = start, end = stop)))
  
  track_plot <- ggplot(consensus_motifs,
                       aes(x = start, xend = stop, y = track_row, yend = track_row, colour = strand)) +
    geom_segment(linewidth = 1,
                 arrow = arrow(length = unit(0.08, "cm"), type = "closed"),
                 lineend = "butt") +
    scale_colour_manual(values = c("+" = "#D55E00", "-" = "#0072B2")) +
    labs(x = x_title, y = NULL, colour = "Strand") +
    theme_classic() +
    theme(axis.text.y     = element_blank(),
          axis.ticks.y    = element_blank(),
          axis.text.x     = element_text(size = 12),
          axis.title.x    = element_text(size = 14),
          legend.position = "bottom")
  
  ggsave(out_path("motif_track_consensus.pdf"), track_plot, width = 10, height = 4)
  ggsave(out_path("motif_track_consensus.png"), track_plot, width = 10, height = 4)
}