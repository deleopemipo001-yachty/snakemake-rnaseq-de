set.seed(1)
suppressPackageStartupMessages(library(utils))

all_genes <- read.delim(
  snakemake@input[[1]],
  check.names = FALSE,
  stringsAsFactors = FALSE
)
required <- c("gene_name", "log2FoldChange", "padj")
if (!all(required %in% colnames(all_genes))) {
  stop("DE results must contain gene_name, log2FoldChange, and padj.", call. = FALSE)
}

expected <- data.frame(
  gene_name = as.character(unlist(snakemake@params[["expected_gene_names"]])),
  direction = as.character(unlist(snakemake@params[["expected_directions"]])),
  stringsAsFactors = FALSE
)
observed_index <- match(expected$gene_name, all_genes$gene_name)
observed_lfc <- all_genes$log2FoldChange[observed_index]
observed_padj <- all_genes$padj[observed_index]
observed_direction <- ifelse(
  is.na(observed_lfc), NA_character_,
  ifelse(observed_lfc > 0, "up", ifelse(observed_lfc < 0, "down", "zero"))
)
pass <- !is.na(observed_index) &
  !is.na(observed_padj) & observed_padj < as.numeric(snakemake@params[["padj"]]) &
  observed_direction == expected$direction
result <- data.frame(
  gene = expected$gene_name,
  expected_direction = expected$direction,
  observed_unshrunken_log2FC = observed_lfc,
  padj = observed_padj,
  result = ifelse(pass, "PASS", "FAIL"),
  stringsAsFactors = FALSE
)
output_path <- snakemake@output[[1]]
dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
write.table(result, output_path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
writeLines(capture.output(sessionInfo()), snakemake@output[["session_info"]])
if (any(!pass)) {
  failed <- paste(expected$gene_name[!pass], collapse = ", ")
  stop(paste("Expected DE validation failed for:", failed), call. = FALSE)
}
