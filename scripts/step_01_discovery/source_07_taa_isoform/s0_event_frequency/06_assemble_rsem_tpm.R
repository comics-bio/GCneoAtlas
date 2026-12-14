#!/usr/bin/env Rscript
# Biological logic | Tumor-associated isoforms | S0 Event frequency
# Assemble ordered tumor–normal TPM columns for the same transcript and gene rows
# across RSEM files.
# Require tumor TPM + 1 > 2 × (normal TPM + 1) for each positive pair.
# Use all complete pairs for recurrence but only the positive subset for its tumor median.


# Parallel RSEM matrix assembly for the formal TAA S0 stage.
# Paths and the sole parallelism setting are supplied by the Python stage
# through environment variables; this script has no independent CLI.

suppressPackageStartupMessages(library(data.table))

if (!requireNamespace("matrixStats", quietly = TRUE)) {
  stop("R package matrixStats is required for vectorized row medians", call. = FALSE)
}

required_env <- c(
  "TAA_RSEM_PAIR_MANIFEST",
  "TAA_RSEM_TPM_OUTPUT",
  "TAA_RSEM_METRICS_OUTPUT",
  "TAA_CORES"
)
environment <- Sys.getenv(required_env, unset = NA_character_)
names(environment) <- required_env
if (anyNA(environment) || any(!nzchar(environment))) {
  stop(
    sprintf(
      "Missing required environment variables: %s",
      paste(names(environment)[is.na(environment) | !nzchar(environment)], collapse = ",")
    ),
    call. = FALSE
  )
}

cores <- suppressWarnings(as.integer(environment[["TAA_CORES"]]))
if (is.na(cores) || cores < 1L || cores > 40L) {
  stop("TAA_CORES must be an integer within 1-40", call. = FALSE)
}
setDTthreads(cores)

pair_manifest_path <- environment[["TAA_RSEM_PAIR_MANIFEST"]]
matrix_output_path <- environment[["TAA_RSEM_TPM_OUTPUT"]]
metrics_output_path <- environment[["TAA_RSEM_METRICS_OUTPUT"]]

expected_pair_header <- c(
  "sample_index", "patient_id", "condition", "matrix_column", "file_path"
)
expected_rsem_header <- c(
  "transcript_id", "gene_id", "length", "effective_length",
  "expected_count", "TPM", "FPKM", "IsoPct"
)
numeric_fields <- expected_rsem_header[3:8]

pair_manifest <- fread(
  pair_manifest_path,
  sep = "\t",
  header = TRUE,
  colClasses = "character",
  nThread = 1L,
  showProgress = FALSE
)
if (!identical(names(pair_manifest), expected_pair_header)) {
  stop("RSEM pair work manifest schema mismatch", call. = FALSE)
}
if (nrow(pair_manifest) == 0L || nrow(pair_manifest) %% 2L != 0L) {
  stop("RSEM pair work manifest must contain a non-empty even sample count", call. = FALSE)
}
expected_indices <- as.character(seq_len(nrow(pair_manifest)))
if (!identical(pair_manifest$sample_index, expected_indices)) {
  stop("RSEM pair work manifest sample_index is not exact sequential order", call. = FALSE)
}
if (any(!file.exists(pair_manifest$file_path))) {
  stop("RSEM pair work manifest contains missing files", call. = FALSE)
}
if (anyDuplicated(pair_manifest$file_path) || anyDuplicated(pair_manifest$matrix_column)) {
  stop("RSEM pair work manifest contains duplicate paths or matrix columns", call. = FALSE)
}
if (!identical(pair_manifest$condition, rep(c("Tumor", "Normal"), nrow(pair_manifest) / 2L))) {
  stop("RSEM pair work manifest must alternate Tumor then Normal", call. = FALSE)
}
if (!identical(pair_manifest$patient_id[c(TRUE, FALSE)], pair_manifest$patient_id[c(FALSE, TRUE)])) {
  stop("RSEM pair work manifest patient pairing is not adjacent and exact", call. = FALSE)
}

parse_compound_id <- function(values, kind) {
  pattern <- if (identical(kind, "transcript")) {
    "^ENST[0-9]+\\.[0-9]+(_[^[:space:]]+)?$"
  } else {
    "^ENSG[0-9]+\\.[0-9]+(_[^[:space:]]+)?$"
  }
  if (anyNA(values) || any(!grepl(pattern, values, perl = TRUE))) {
    stop(sprintf("Invalid RSEM %s identifier", kind), call. = FALSE)
  }
  stable <- sub("_.*$", "", values, perl = TRUE)
  symbol <- ifelse(values == stable, NA_character_, sub("^[^_]+_", "", values, perl = TRUE))
  if (identical(kind, "transcript") && anyDuplicated(stable)) {
    stop(sprintf("Duplicate versioned %s identifier", kind), call. = FALSE)
  }
  list(stable = stable, symbol = symbol)
}

read_rsem <- function(path, reference_transcript = NULL, reference_gene = NULL) {
  header <- names(fread(
    path,
    sep = "\t",
    header = TRUE,
    nrows = 0L,
    nThread = 1L,
    showProgress = FALSE
  ))
  if (!identical(header, expected_rsem_header)) {
    stop(sprintf("RSEM schema mismatch: %s", path), call. = FALSE)
  }
  table <- fread(
    path,
    sep = "\t",
    header = TRUE,
    colClasses = list(character = c("transcript_id", "gene_id")),
    nThread = 1L,
    showProgress = FALSE,
    fill = FALSE
  )
  if (nrow(table) == 0L || !identical(names(table), expected_rsem_header)) {
    stop(sprintf("RSEM data rows or schema invalid: %s", path), call. = FALSE)
  }
  for (field in numeric_fields) {
    values <- table[[field]]
    if (!is.numeric(values) || anyNA(values) || any(!is.finite(values)) || any(values < 0)) {
      stop(sprintf("RSEM numeric field invalid: %s field=%s", path, field), call. = FALSE)
    }
  }
  if (!is.null(reference_transcript)) {
    if (!identical(table$transcript_id, reference_transcript)) {
      stop(sprintf("RSEM transcript identity/order mismatch: %s", path), call. = FALSE)
    }
    if (!identical(table$gene_id, reference_gene)) {
      stop(sprintf("RSEM gene identity/order mismatch: %s", path), call. = FALSE)
    }
  }
  list(
    transcript_id = table$transcript_id,
    gene_id = table$gene_id,
    tpm = table$TPM
  )
}

reference <- read_rsem(pair_manifest$file_path[[1L]])
parsed_transcript <- parse_compound_id(reference$transcript_id, "transcript")
parsed_gene <- parse_compound_id(reference$gene_id, "gene")

read_index <- function(index) {
  result <- read_rsem(
    pair_manifest$file_path[[index]],
    reference$transcript_id,
    reference$gene_id
  )
  result$tpm
}

remaining_indices <- if (nrow(pair_manifest) > 1L) 2:nrow(pair_manifest) else integer()
remaining_tpm <- if (length(remaining_indices) == 0L) {
  list()
} else if (cores > 1L && .Platform$OS.type != "windows") {
  parallel::mclapply(
    remaining_indices,
    read_index,
    mc.cores = min(cores, length(remaining_indices)),
    mc.preschedule = TRUE
  )
} else {
  lapply(remaining_indices, read_index)
}
failed_workers <- which(vapply(remaining_tpm, inherits, logical(1), what = "try-error"))
if (length(failed_workers) > 0L) {
  stop(
    sprintf("Parallel RSEM worker failed: %s", as.character(remaining_tpm[[failed_workers[[1L]]]])),
    call. = FALSE
  )
}
tpm_vectors <- c(list(reference$tpm), remaining_tpm)

matrix_table <- data.table(
  transcript_id = parsed_transcript$stable,
  gene_id = parsed_gene$stable
)
for (index in seq_along(tpm_vectors)) {
  set(
    matrix_table,
    j = pair_manifest$matrix_column[[index]],
    value = tpm_vectors[[index]]
  )
}
rm(tpm_vectors, remaining_tpm)
invisible(gc())

tumor_columns <- pair_manifest[condition == "Tumor", matrix_column]
normal_columns <- pair_manifest[condition == "Normal", matrix_column]
tumor_matrix <- as.matrix(matrix_table[, ..tumor_columns])
normal_matrix <- as.matrix(matrix_table[, ..normal_columns])
positive <- (tumor_matrix + 1.0) > (2.0 * (normal_matrix + 1.0))
n_positive <- rowSums(positive)
n_evaluable <- ncol(tumor_matrix)
median_normal_all <- matrixStats::rowMedians(normal_matrix, useNames = FALSE)

tumor_positive <- tumor_matrix
tumor_positive[!positive] <- NA_real_
median_tumor_positive <- matrixStats::rowMedians(
  tumor_positive,
  na.rm = TRUE,
  useNames = FALSE
)
median_tumor_positive[n_positive == 0L] <- NA_real_
rm(tumor_positive)
invisible(gc())

normal_positive <- normal_matrix
normal_positive[!positive] <- NA_real_
median_normal_positive <- matrixStats::rowMedians(
  normal_positive,
  na.rm = TRUE,
  useNames = FALSE
)
median_normal_positive[n_positive == 0L] <- NA_real_
rm(normal_positive, positive, tumor_matrix, normal_matrix)
invisible(gc())

metrics_table <- data.table(
  transcript_id = parsed_transcript$stable,
  gene_id = parsed_gene$stable,
  transcript_symbol = parsed_transcript$symbol,
  gene_symbol = parsed_gene$symbol,
  n_positive = n_positive,
  n_evaluable = n_evaluable,
  frequency = n_positive / n_evaluable,
  median_tumor_tpm_positive = median_tumor_positive,
  median_normal_tpm_positive = median_normal_positive,
  median_normal_tpm_all = median_normal_all
)

fwrite(
  matrix_table,
  matrix_output_path,
  sep = "\t",
  quote = FALSE,
  na = "",
  nThread = cores
)
fwrite(
  metrics_table,
  metrics_output_path,
  sep = "\t",
  quote = FALSE,
  na = "",
  nThread = cores
)
cat(sprintf(
  "assembled_transcripts=%d samples=%d pairs=%d cores=%d\n",
  nrow(matrix_table), nrow(pair_manifest), nrow(pair_manifest) / 2L, cores
))
