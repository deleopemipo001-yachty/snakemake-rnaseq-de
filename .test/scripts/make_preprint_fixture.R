set.seed(20261130)
suppressPackageStartupMessages(library(limma))

script_argument <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_argument) != 1L) {
  stop("Run this generator with Rscript .test/scripts/make_preprint_fixture.R.", call. = FALSE)
}
script_path <- normalizePath(sub("^--file=", "", script_argument))
test_dir <- normalizePath(file.path(dirname(script_path), ".."))
config_path <- file.path(test_dir, "config", "config.yaml")
gtf_path <- file.path(test_dir, "ref", "real_windows.gtf.gz")
data_dir <- file.path(test_dir, "data")

config_lines <- readLines(config_path, warn = FALSE)
preprint_start <- grep("^preprint:[[:space:]]*$", config_lines)
if (length(preprint_start) != 1L) {
  stop("Could not locate the preprint block in .test/config/config.yaml.", call. = FALSE)
}
next_section <- which(
  seq_along(config_lines) > preprint_start & grepl("^[^[:space:]#].*:", config_lines)
)
preprint_end <- if (length(next_section)) min(next_section) - 1L else length(config_lines)
preprint_lines <- config_lines[seq.int(preprint_start + 1L, preprint_end)]

read_preprint_scalar <- function(key) {
  matching <- grep(paste0("^  ", key, ":[[:space:]]*"), preprint_lines, value = TRUE)
  if (length(matching) != 1L) {
    stop(paste("Expected one preprint config value for", key), call. = FALSE)
  }
  value <- sub(paste0("^  ", key, ":[[:space:]]*"), "", matching)
  value <- sub("[[:space:]]+#.*$", "", value)
  suppressWarnings(as.numeric(value))
}

sample_line <- grep("^  samples:[[:space:]]*", preprint_lines, value = TRUE)
if (length(sample_line) != 1L) {
  stop("Expected the preprint sample list to be an inline YAML list.", call. = FALSE)
}
sample_text <- sub("^  samples:[[:space:]]*", "", sample_line)
sample_text <- sub("^\\[", "", sample_text)
sample_text <- sub("\\][[:space:]]*(#.*)?$", "", sample_text)
selected <- trimws(strsplit(sample_text, ",", fixed = TRUE)[[1]])
selected <- gsub("^[\"']|[\"']$", "", selected)
selected <- selected[nzchar(selected)]
if (!length(selected)) {
  stop("The preprint sample list is empty.", call. = FALSE)
}

min_mean_log2 <- read_preprint_scalar("min_mean_log2")
padj_threshold <- read_preprint_scalar("padj")
lfc_threshold <- read_preprint_scalar("lfc")

if (!file.exists(gtf_path)) {
  stop(paste("Missing mini-reference GTF:", gtf_path), call. = FALSE)
}
gtf_connection <- gzfile(gtf_path, open = "rt")
gtf_lines <- readLines(gtf_connection, warn = FALSE)
close(gtf_connection)
gtf_fields <- strsplit(gtf_lines[grepl("\\tgene\\t", gtf_lines)], "\t", fixed = TRUE)
get_attribute <- function(attributes, key) {
  pattern <- paste0("(?:^|; )", key, ' "([^"]+)"')
  matches <- regexec(pattern, attributes, perl = TRUE)
  values <- regmatches(attributes, matches)
  vapply(values, function(value) {
    if (length(value) >= 2L) value[[2]] else NA_character_
  }, character(1))
}
gene_attributes <- vapply(gtf_fields, `[[`, character(1), 9L)
gene_ids <- get_attribute(gene_attributes, "gene_id")
gene_names <- get_attribute(gene_attributes, "gene_name")
if (anyNA(gene_ids) || any(!nzchar(gene_ids)) || anyDuplicated(gene_ids)) {
  stop("Mini GTF gene IDs must be present and unique.", call. = FALSE)
}
if (anyDuplicated(selected)) {
  stop("The configured preprint sample list contains duplicates.", call. = FALSE)
}
required_markers <- c("KLK6", "TCN1", "MS4A12", "B4GALNT2")
missing_markers <- setdiff(required_markers, gene_names)
if (length(missing_markers)) {
  stop(
    paste("Mini GTF is missing expected marker genes:", paste(missing_markers, collapse = ", ")),
    call. = FALSE
  )
}

gene_count <- length(gene_ids)
base_fpkm <- stats::runif(gene_count, min = 30, max = 150)
patient_scale <- c(0.75, 1.35)
paired_jitter <- stats::runif(gene_count, min = 0.005, max = 0.015)
tumor_effect <- cbind(paired_jitter, -paired_jitter)
marker_direction <- c(KLK6 = 1, TCN1 = 1, MS4A12 = -1, B4GALNT2 = -1)
for (marker in names(marker_direction)) {
  gene_index <- match(marker, gene_names)
  tumor_effect[gene_index, ] <- marker_direction[[marker]] * c(2.35, 2.45)
}

expression <- matrix(
  NA_real_,
  nrow = gene_count,
  ncol = length(selected) + 2L,
  dimnames = list(gene_ids, c(selected, "EXTRA_A", "EXTRA_B"))
)
patient_ids <- unique(sub("_[TN]$", "", selected))
if (length(patient_ids) != 2L || any(!grepl("_[NT]$", selected))) {
  stop("The preprint fixture requires two paired patients with _N/_T samples.", call. = FALSE)
}
for (patient_index in seq_along(patient_ids)) {
  patient_mask <- sub("_[TN]$", "", selected) == patient_ids[[patient_index]]
  normal_name <- selected[patient_mask & grepl("_N$", selected)]
  tumor_name <- selected[patient_mask & grepl("_T$", selected)]
  if (length(normal_name) != 1L || length(tumor_name) != 1L) {
    stop(paste("Sample pair is incomplete for", patient_ids[[patient_index]]), call. = FALSE)
  }
  normal_values <- base_fpkm * patient_scale[[patient_index]]
  tumor_values <- normal_values * 2^tumor_effect[, patient_index]
  expression[, normal_name] <- normal_values
  expression[, tumor_name] <- tumor_values
}
expression[, "EXTRA_A"] <- base_fpkm * stats::runif(gene_count, 0.5, 1.5)
expression[, "EXTRA_B"] <- base_fpkm * stats::runif(gene_count, 0.5, 1.5)
fixture <- data.frame(gene_id = gene_ids, expression, check.names = FALSE)
write.table(
  fixture,
  file.path(data_dir, "preprint_fpkm.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

mat <- as.matrix(fixture[, selected, drop = FALSE])
storage.mode(mat) <- "numeric"
rownames(mat) <- fixture$gene_id
log_expression <- log2(mat + 1)
keep <- rowMeans(log_expression) >= min_mean_log2
log_expression <- log_expression[keep, , drop = FALSE]
if (anyDuplicated(rownames(log_expression))) {
  log_expression <- limma::avereps(log_expression, ID = rownames(log_expression))
}
group <- ifelse(grepl("_T$", selected), "Tumor", "Normal")
pair_id <- factor(sub("_[TN]$", "", selected))
group <- factor(group, levels = c("Normal", "Tumor"))
design <- model.matrix(~0 + group + pair_id)
colnames(design)[1:2] <- c("Normal", "Tumor")
contrast <- limma::makeContrasts(Tumor_vs_Normal = Tumor - Normal, levels = design)
fit <- limma::lmFit(log_expression, design)
top <- limma::topTable(
  limma::eBayes(limma::contrasts.fit(fit, contrast), trend = TRUE),
  number = Inf,
  sort.by = "P"
)
top$gene <- rownames(top)
top <- top[, c("gene", setdiff(names(top), "gene")), drop = FALSE]
deg <- top[
  !is.na(top$adj.P.Val) & top$adj.P.Val <= padj_threshold &
    abs(top$logFC) >= lfc_threshold,
  ,
  drop = FALSE
]
expected_direction <- c(KLK6 = 1, TCN1 = 1, MS4A12 = -1, B4GALNT2 = -1)
expected_gene_ids <- gene_ids[match(names(expected_direction), gene_names)]
marker_rows <- top[match(expected_gene_ids, top$gene), , drop = FALSE]
marker_pass <- !is.na(marker_rows$gene) &
  !is.na(marker_rows$adj.P.Val) & marker_rows$adj.P.Val <= padj_threshold &
  abs(marker_rows$logFC) >= lfc_threshold &
  sign(marker_rows$logFC) == unname(expected_direction)
if (any(!marker_pass)) {
  stop("Generated fixture did not reproduce the configured marker directions.", call. = FALSE)
}
utils::write.csv(
  top,
  file.path(data_dir, "preprint_original_degs.csv"),
  row.names = TRUE
)

original_kegg <- data.frame(
  Description = c(
    "Cell cycle",
    "p53 signaling pathway",
    "DNA replication",
    "Cytokine-cytokine receptor interaction",
    "Progesterone-mediated oocyte maturation",
    "Hematopoietic cell lineage",
    "Nitrogen metabolism",
    "Cell adhesion molecules",
    "A made up pathway"
  ),
  p.adjust = c(0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.9),
  stringsAsFactors = FALSE
)
utils::write.csv(
  original_kegg,
  file.path(data_dir, "preprint_original_kegg.csv"),
  row.names = FALSE
)

cat(
  sprintf(
    "genes_in_model=%d\nDEGs_total=%d\nDEGs_up=%d\nDEGs_down=%d\n",
    nrow(top), nrow(deg), sum(deg$logFC > 0), sum(deg$logFC < 0)
  )
)
