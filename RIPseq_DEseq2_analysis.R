# Set global variables:
OUTPUT_DIR     <- ""   # folder for the results
TE_COUNTS_FILE <- ""   # full path to the combined TE featureCounts table
GENE_DIR       <- ""   # folder containing the per-sample gene featureCounts files

GENE_FC_PATTERN <- "\\.txt$"   # regex matching the per-sample gene count files
BAM_SUFFIX      <- "_Aligned\\.sortedByCoord\\.out\\.bam$"  # removed from TE column names
# Sample names must be identical in both tables (gene file name without .txt = BAM name without suffix)

# Condition tags as written in the sample names, e.g. <ID>_<tag>_..._Rep1_...
CTRL_TAG <- ""
TRT1_TAG <- ""
TRT2_TAG <- ""

# Condition names used in comparisons and outputs (letters, numbers and _ only)
CTRL_NAME <- ""
TRT1_NAME <- ""
TRT2_NAME <- ""

retroelement_gtf <- NULL   # GTF of features to keep for the After_filtering outputs (NULL = skip)
PADJ     <- 0.05

# Load required packages:
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

for (pkg in c("DESeq2", "org.Hs.eg.db", "rtracklayer")) {
  if (!requireNamespace(pkg, quietly = TRUE)) BiocManager::install(pkg, update = FALSE)
  library(pkg, character.only = TRUE)
}

strip_ver <- function(x) sub("^(ENS[A-Z]*[0-9]+)\\.[0-9]+$", "\\1", x)

# 1. Import & process featureCounts data:
# --- 1a. TE counts ---

fc_df <- read.table(TE_COUNTS_FILE, header = TRUE, skip = 1, sep = "\t", quote = "",
                    comment.char = "", stringsAsFactors = FALSE, check.names = FALSE)

rownames(fc_df) <- fc_df$Geneid
countdata <- fc_df[, 7:ncol(fc_df), drop = FALSE]

colnames(countdata) <- sub("^.*/", "", colnames(countdata))
colnames(countdata) <- sub(BAM_SUFFIX, "", colnames(countdata))
countdata[] <- lapply(countdata, function(x) as.numeric(as.character(x)))

# --- 1b. Gene counts ---
fc_files <- list.files(path = GENE_DIR, pattern = GENE_FC_PATTERN, full.names = TRUE)

counts_list <- lapply(fc_files, function(f) {
  df <- read.table(f, header = TRUE, skip = 1, sep = "\t", quote = "",
                   comment.char = "", stringsAsFactors = FALSE, check.names = FALSE)
  sample_name <- sub("\\.txt$", "", basename(f))
  df <- df[, c(1, 7)]
  colnames(df) <- c("GeneID", sample_name)
  return(df)
})

gene_counts <- Reduce(function(x, y) merge(x, y, by = "GeneID"), counts_list)

rownames(gene_counts) <- gene_counts$GeneID
gene_counts <- gene_counts[, -1]
gene_counts[] <- lapply(gene_counts, function(x) as.numeric(as.character(x)))

# --- 1c. Merge TE and gene counts ---
gene_counts <- gene_counts[, colnames(countdata), drop = FALSE]

countdata <- rbind(countdata, gene_counts)

# 2. Metadata setup:
sample_names <- colnames(countdata)

has_tag <- function(tag) grepl(paste0("_", tag, "(_|$)"), sample_names)
group <- ifelse(has_tag(CTRL_TAG), CTRL_NAME,
                ifelse(has_tag(TRT1_TAG), TRT1_NAME,
                       ifelse(has_tag(TRT2_TAG), TRT2_NAME, "Unknown")))

coldata <- data.frame(row.names = sample_names,
                      group = factor(group, levels = c(CTRL_NAME, TRT1_NAME, TRT2_NAME)),
                      condition = factor(ifelse(group == CTRL_NAME, CTRL_NAME, "Treatment"),
                                         levels = c(CTRL_NAME, "Treatment")))

# 3. DESeq2 run (full matrix) & contrasts:
# Both treatments pooled vs control
dds <- DESeqDataSetFromMatrix(countData = countdata, colData = coldata, design = ~ condition)
dds <- DESeq(dds)

# Each condition separately
dds_grp <- DESeqDataSetFromMatrix(countData = countdata, colData = coldata, design = ~ group)
dds_grp <- DESeq(dds_grp)

norm_dds <- counts(dds, normalized = TRUE)
norm_grp <- counts(dds_grp, normalized = TRUE)

res           <- results(dds, alpha = PADJ)
res_TRT1      <- results(dds_grp, contrast = c("group", TRT1_NAME, CTRL_NAME), alpha = PADJ)
res_TRT2      <- results(dds_grp, contrast = c("group", TRT2_NAME, CTRL_NAME), alpha = PADJ)
res_TRT2_TRT1 <- results(dds_grp, contrast = c("group", TRT2_NAME, TRT1_NAME), alpha = PADJ)
res_TRT1_TRT2 <- results(dds_grp, contrast = c("group", TRT1_NAME, TRT2_NAME), alpha = PADJ)

# Everything needed for one stage of outputs
s_full <- list(res = res, res_TRT1 = res_TRT1, res_TRT2 = res_TRT2, res_TRT2_TRT1 = res_TRT2_TRT1,
               res_TRT1_TRT2 = res_TRT1_TRT2, norm_dds = norm_dds, norm_grp = norm_grp)

subset_set <- function(s, keep) lapply(s, function(x) x[keep, , drop = FALSE])

# Contrast definitions for all comparisons (built per stage)
ctrl_samples <- rownames(coldata)[coldata$group == CTRL_NAME]
trt1_samples <- rownames(coldata)[coldata$group == TRT1_NAME]
trt2_samples <- rownames(coldata)[coldata$group == TRT2_NAME]

make_contrast <- function(res, norm, trt_name, ref_name, trt, ref) {
  list(res = res, norm = norm, label = gsub("_", " ", trt_name),
       ref_label = gsub("_", " ", ref_name), ref = ref, ref_group = ref_name, trt = trt)
}

build_contrasts <- function(s) {
  contrasts <- list(
    make_contrast(s$res, s$norm_dds, "Treatment", CTRL_NAME,
                  rownames(coldata)[coldata$group != CTRL_NAME], ctrl_samples),
    make_contrast(s$res_TRT1, s$norm_grp, TRT1_NAME, CTRL_NAME, trt1_samples, ctrl_samples),
    make_contrast(s$res_TRT2, s$norm_grp, TRT2_NAME, CTRL_NAME, trt2_samples, ctrl_samples),
    make_contrast(s$res_TRT2_TRT1, s$norm_grp, TRT2_NAME, TRT1_NAME, trt2_samples, trt1_samples),
    make_contrast(s$res_TRT1_TRT2, s$norm_grp, TRT1_NAME, TRT2_NAME, trt1_samples, trt2_samples)
  )
  names(contrasts) <- paste0(c("Treatment", TRT1_NAME, TRT2_NAME, TRT2_NAME, TRT1_NAME), "_vs_",
                             c(CTRL_NAME, CTRL_NAME, CTRL_NAME, TRT1_NAME, TRT2_NAME))
  contrasts
}

# Gene symbols (TE IDs are kept as they are)
ids <- rownames(countdata)
gene_symbols <- suppressMessages(mapIds(org.Hs.eg.db, keys = sub("\\..*$", "", ids), keytype = "ENSEMBL",
                                        column = "SYMBOL", multiVals = "first"))
labels <- ifelse(is.na(gene_symbols), ids, gene_symbols)

# 4. Export result tables:
write_results <- function(s, keep, stage) {
  out <- file.path(OUTPUT_DIR, stage)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  contrasts <- build_contrasts(s)
  for (name in names(contrasts)) {
    tab <- data.frame(feature_id = ids[keep], label = labels[keep], as.data.frame(contrasts[[name]]$res))
    write.table(tab, file.path(out, paste0(name, ".txt")), sep = "\t", quote = FALSE, row.names = FALSE)
  }
}

write_results(s_full, rep(TRUE, length(ids)), "Before_filtering")

# --- Filter results by retroelement_gtf (AFTER DESeq2 normalisation and testing) ---
if (!is.null(retroelement_gtf)) {
  gtf_keep  <- rtracklayer::import(retroelement_gtf)
  mcols_gtf <- S4Vectors::mcols(gtf_keep)

  keep_targets <- c()
  if ("transcript_id" %in% colnames(mcols_gtf)) keep_targets <- c(keep_targets, gtf_keep$transcript_id)
  if ("gene_id" %in% colnames(mcols_gtf))       keep_targets <- c(keep_targets, gtf_keep$gene_id)

  keep_gtf <- strip_ver(ids) %in% strip_ver(unique(na.omit(as.character(keep_targets))))

  write_results(subset_set(s_full, keep_gtf), keep_gtf, "After_filtering")
}