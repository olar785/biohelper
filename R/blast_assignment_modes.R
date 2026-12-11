# Fields shared by processed and final assignment tables. Diagnostics describe
# the first conflict, or the deepest named qualifying rank if there is no conflict.
.biohelper_assignment_diagnostic_types <- function() {
  c(assignment_mode = "character", conservative_taxonomy = "character",
    assessed_rank = "character", assignment_rule = "character",
    best_taxon = "character", best_sseqid = "character", best_staxid = "character",
    best_pident = "double", best_qcovs = "double", best_bitscore = "double",
    alternative_taxon = "character", alternative_sseqid = "character",
    alternative_staxid = "character", alternative_pident = "double",
    alternative_qcovs = "double", alternative_bitscore = "double",
    pident_gap = "double", bitscore_gap = "double",
    retained_hits = "double", candidate_taxa = "double")
}

.biohelper_empty_assignment_diagnostics <- function(n) {
  as.data.frame(lapply(.biohelper_assignment_diagnostic_types(), function(type) {
    if (type == "double") rep(NA_real_, n) else rep(NA_character_, n)
  }), stringsAsFactors = FALSE)
}

.biohelper_lca_consensus <- function(evidence) {
  assignment <- stats::setNames(rep(NA_character_, ncol(evidence)), colnames(evidence))
  for (rank in colnames(evidence)) {
    values <- unique(evidence[, rank])
    values <- values[!is.na(values) & nzchar(values) & values != "NA"]
    if (length(values) > 1L) break
    if (length(values) == 1L) assignment[[rank]] <- values[[1L]]
  }
  assignment
}

.biohelper_taxonomy_string <- function(assignment) {
  paste(ifelse(is.na(assignment), "NA", assignment), collapse = ";")
}

.biohelper_sensitive_order <- function(hits) {
  # Accessions/canonical rows make the display reproducible, but do not resolve
  # a taxonomic tie. The decision explicitly checks all tied scoring tuples.
  canonical <- vapply(seq_len(nrow(hits)), function(i) {
    paste(as.character(hits[i, sort(names(hits)), drop = TRUE]), collapse = "\034")
  }, character(1))
  order(-hits$bitscore, -hits$pident, hits$sseqid,
        hits$staxid, hits$taxon, canonical, method = "radix")
}

.biohelper_rank_assignment <- function(group, evidence, evidence_hit, evidence_id,
                                       thresholds, pident, mode, representative) {
  masked <- evidence
  for (rank in names(thresholds)) {
    masked[group$pident[evidence_hit] < thresholds[[rank]], rank] <- NA_character_
  }
  conservative <- .biohelper_lca_consensus(if (pident == "before") masked else evidence)
  if (pident == "after") {
    for (rank in names(thresholds)) {
      if (representative$pident[[1L]] < thresholds[[rank]]) conservative[[rank]] <- NA_character_
    }
  }
  # Public entry points require before for sensitive mode. Keep the original
  # per-hit-thresholded evidence for the broader-rank guard.
  original <- .biohelper_lca_consensus(masked)
  ranks <- colnames(masked)
  conflicts <- vapply(ranks, function(rank) {
    values <- masked[, rank]
    length(unique(values[!is.na(values) & nzchar(values) & values != "NA"])) > 1L
  }, logical(1))
  conflict <- which(conflicts)
  named <- which(vapply(ranks, function(rank) any(!is.na(masked[, rank]) & masked[, rank] != "NA"), logical(1)))
  assess <- if (length(conflict)) conflict[[1L]] else if (length(named)) max(named) else NA_integer_
  assignment <- if (mode == "sensitive") original else conservative
  diagnostic <- .biohelper_empty_assignment_diagnostics(1L)
  diagnostic$assignment_mode <- mode
  diagnostic$conservative_taxonomy <- .biohelper_taxonomy_string(conservative)
  diagnostic$retained_hits <- nrow(group)
  diagnostic$candidate_taxa <- 0
  diagnostic$assignment_rule <- "unresolved"
  if (!is.na(assess)) {
    rank <- ranks[[assess]]
    diagnostic$assessed_rank <- rank
    eligible <- !is.na(masked[, rank]) & masked[, rank] != "NA" & nzchar(masked[, rank])
    hits <- group[evidence_hit[eligible], , drop = FALSE]
    hits$staxid <- evidence_id[eligible]
    hits$taxon <- masked[eligible, rank]
    hits <- hits[.biohelper_sensitive_order(hits), , drop = FALSE]
    top <- hits[1L, , drop = FALSE]
    diagnostic$candidate_taxa <- length(unique(hits$taxon))
    tied <- hits$bitscore == top$bitscore & hits$pident == top$pident
    ambiguous <- length(unique(hits$taxon[tied])) > 1L
    alternative <- hits[hits$taxon != top$taxon, , drop = FALSE]
    for (prefix in c("best", "alternative")) {
      hit <- if (prefix == "best") top else alternative
      if (!nrow(hit)) next
      for (field in c("taxon", "sseqid", "staxid", "pident", "qcovs", "bitscore")) {
        diagnostic[[paste0(prefix, "_", field)]] <- hit[[field]][[1L]]
      }
    }
    if (nrow(alternative)) {
      diagnostic$pident_gap <- top$pident[[1L]] - alternative$pident[[1L]]
      diagnostic$bitscore_gap <- top$bitscore[[1L]] - alternative$bitscore[[1L]]
    }
    diagnostic$assignment_rule <- if (!length(conflict)) "lca_agreement" else if (ambiguous) "tied" else if (mode == "sensitive" && rank %in% names(thresholds)) "best_hit" else "lca_conflict"
    if (mode == "sensitive" && length(conflict) && !ambiguous && rank %in% names(thresholds)) {
      # Only the first conflict is resolved. All finer ranks remain cleared by
      # the ORIGINAL LCA, even if they agree with this chosen hit's lineage.
      assignment[[rank]] <- top$taxon[[1L]]
    }
  }
  list(assignment = assignment, diagnostics = diagnostic)
}

# Fallback routes disjoint query sets to the two searches. Explicit both pools
# the raw evidence before either conservative or sensitive assignment.
.biohelper_finalize_blast_modes <- function(tables, raw_files, mode, parameters,
                                            database, directory, pool = FALSE) {
  out <- .biohelper_merge_blast_taxonomy_tables(tables)
  if (!pool) {
    ids <- unlist(lapply(tables, function(x) x$ASVs), use.names = FALSE)
    if (anyDuplicated(ids)) stop("Non-pooled searches must contain disjoint query IDs.", call. = FALSE)
    return(out)
  }
  method_hits <- lapply(raw_files, .biohelper_read_blast_stage)
  raw <- do.call(rbind, method_hits)
  raw_file <- tempfile(".pooled_hits_", tmpdir = directory)
  processed <- tempfile(".pooled_taxonomy_", tmpdir = directory)
  on.exit(unlink(c(raw_file, processed)))
  readr::write_delim(raw, raw_file, delim = "\t", col_names = FALSE,
    na = "NA", quote = "needed")
  pooled <- do.call(lcaPident, c(list(blast_file = raw_file, output_file = processed,
    taxonomy_db = database$path, update = FALSE), parameters))
  if (!identical(attr(pooled, "provenance")$database$identity, database$identity)) {
    stop("Taxonomy database changed during pooled assignment; rerun against one database version.", call. = FALSE)
  }
  index <- match(out$ASV, pooled$ASVs)
  taxonomy <- .biohelper_standardise_taxonomy_columns(pooled)
  out[, .biohelper_taxonomy_output_ranks()] <- taxonomy[index, .biohelper_taxonomy_output_ranks(), drop = FALSE]
  # Assignment method and alignment fields describe the same representative
  # hit. Best/alternative candidate diagnostics can refer to different hits.
  for (field in c("pident", "qcovs", "evalue", "bitscore", "sseqid", "staxid")) out[[field]] <- pooled[[field]][index]
  table_rows <- lapply(tables, function(x) match(out$ASV, x$ASVs))
  for (i in seq_len(nrow(out))) {
    source <- names(tables)[vapply(names(tables), function(search) {
      x <- tables[[search]]
      j <- table_rows[[search]][[i]]
      !is.na(j) && !is.na(out$sseqid[[i]]) && identical(x$sseqid[[j]], out$sseqid[[i]]) &&
        identical(x$bitscore[[j]], out$bitscore[[i]]) && identical(x$pident[[j]], out$pident[[i]]) &&
        identical(x$qcovs[[j]], out$qcovs[[i]]) && identical(x$evalue[[j]], out$evalue[[i]]) &&
        identical(x$staxid[[j]], out$staxid[[i]])
    }, logical(1))]
    out$assignment_method[[i]] <- if (length(source)) source[[1L]] else NA_character_
  }
  for (field in names(.biohelper_assignment_diagnostic_types())) out[[field]] <- pooled[[field]][index]
  out
}
