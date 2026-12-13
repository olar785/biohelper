# Fields shared by processed and final assignment tables. Diagnostics describe
# the first conflict, or the deepest named qualifying rank if there is no conflict.
.biohelper_assignment_diagnostic_types <- function() {
  c(assignment_mode = "character", conservative_taxonomy = "character",
    differs_from_conservative = "logical",
    assessed_rank = "character", assignment_rule = "character",
    best_taxon = "character", best_sseqid = "character", best_staxid = "character",
    best_pident = "double", best_qcovhsp = "double", best_qcovs = "double", best_bitscore = "double",
    alternative_taxon = "character", alternative_sseqid = "character",
    alternative_staxid = "character", alternative_pident = "double",
    alternative_qcovhsp = "double", alternative_qcovs = "double", alternative_bitscore = "double",
    pident_gap = "double", bitscore_gap = "double",
    retained_hits = "double", candidate_taxa = "double")
}

.biohelper_compact_assignment_diagnostic_types <- function() {
  fields <- .biohelper_assignment_diagnostic_types()
  fields[!names(fields) %in% c("assignment_mode",
    "best_sseqid", "best_staxid", "best_pident", "best_qcovhsp", "best_qcovs", "best_bitscore")]
}

.biohelper_alignment_sources <- function(reported, raw_tables) {
  # Match the reported RAW alignment, not a method-specific summary: pooling
  # can change the assessed rank and therefore the eligible representative.
  key <- function(x, raw = FALSE) {
    fields <- if (raw) c("qseqid", "sseqid", "staxids") else c("ASVs", "sseqid", "staxid")
    values <- lapply(fields, function(field) as.character(x[[field]]))
    for (field in c("pident", "qcovhsp", "qcovs", "evalue", "bitscore")) {
      values[[length(values) + 1L]] <- sprintf("%.17g", as.numeric(x[[field]]))
    }
    do.call(paste, c(values, sep = "\034"))
  }
  source <- rep(NA_character_, nrow(reported))
  reported_key <- key(reported)
  for (method in intersect(c("megablast", "blastn"), names(raw_tables))) {
    found <- !is.na(match(reported_key, key(raw_tables[[method]], raw = TRUE)))
    source[is.na(source) & found & !is.na(reported$sseqid)] <- method
  }
  if (any(!is.na(reported$pident) & is.na(source))) {
    stop("Reported alignment could not be traced to its raw BLAST search.", call. = FALSE)
  }
  source
}

.biohelper_empty_assignment_diagnostics <- function(n) {
  as.data.frame(lapply(.biohelper_assignment_diagnostic_types(), function(type) {
    if (type == "double") rep(NA_real_, n) else if (type == "logical") rep(NA, n) else rep(NA_character_, n)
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

.biohelper_sensitive_order <- function(hits, identity_first = FALSE) {
  # Accessions/canonical rows make the display reproducible, but do not resolve
  # a taxonomic tie. The decision explicitly checks all tied scoring tuples.
  canonical <- vapply(seq_len(nrow(hits)), function(i) {
    paste(as.character(hits[i, sort(names(hits)), drop = TRUE]), collapse = "\034")
  }, character(1))
  primary <- if (identity_first) -hits$pident else -hits$bitscore
  secondary <- if (identity_first) -hits$bitscore else -hits$pident
  order(primary, secondary, hits$sseqid,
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
  diagnostic$conservative_taxonomy <- .biohelper_taxonomy_string(
    conservative[tolower(.biohelper_taxonomy_output_ranks())])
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
    hit_order <- .biohelper_sensitive_order(hits)
    hit_evidence_rows <- which(eligible)[hit_order]
    hits <- hits[hit_order, , drop = FALSE]
    top <- hits[1L, , drop = FALSE]
    diagnostic$candidate_taxa <- length(unique(hits$taxon))
    tied <- hits$bitscore == top$bitscore & hits$pident == top$pident
    ambiguous <- length(unique(hits$taxon[tied])) > 1L
    resolvable <- mode == "sensitive" && rank %in% names(thresholds)
    identity_ambiguous <- ambiguous
    agreement <- !ambiguous
    identity_top <- top
    if (resolvable && length(conflict)) {
      identity_top <- hits[.biohelper_sensitive_order(hits, identity_first = TRUE)[[1L]], , drop = FALSE]
      identity_tied <- hits$pident == identity_top$pident & hits$bitscore == identity_top$bitscore
      identity_ambiguous <- length(unique(hits$taxon[identity_tied])) > 1L
      agreement <- !ambiguous && !identity_ambiguous && top$taxon[[1L]] == identity_top$taxon[[1L]]
    }
    alternative <- hits[hits$taxon != top$taxon, , drop = FALSE]
    if (resolvable && length(conflict) && !ambiguous && !identity_ambiguous && !agreement) {
      # Show the actual opposing identity-first candidate, even if another
      # competing taxon ranks second by bit score.
      alternative <- identity_top
    }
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
    diagnostic$assignment_rule <- if (!length(conflict)) "lca_agreement" else if (ambiguous || (resolvable && identity_ambiguous)) "tied" else if (resolvable && !agreement) "metric_conflict" else if (resolvable) "best_hit" else "lca_conflict"
    if (resolvable && length(conflict) && agreement) {
      # Only the first conflict is resolved. All finer ranks remain cleared by
      # the ORIGINAL LCA, even if they agree with this chosen hit's lineage.
      assignment[[rank]] <- top$taxon[[1L]]
    }
  }
  reported_hit <- NA_integer_
  if (!is.na(assess)) {
    # Report only a rank-eligible candidate consistent with the actual output
    # lineage. Conservative taxonomy is still determined by all LCA evidence.
    allowed <- rep(TRUE, nrow(hits))
    assigned <- which(!is.na(assignment) & assignment != "NA" & nzchar(assignment))
    for (j in assigned) {
      names_at_rank <- evidence[hit_evidence_rows, j]
      allowed <- allowed & (is.na(names_at_rank) | names_at_rank == assignment[[j]])
    }
    if (length(assigned) && pident != "no") {
      deepest <- ranks[[max(assigned)]]
      if (deepest %in% names(thresholds)) allowed <- allowed & hits$pident >= thresholds[[deepest]]
    }
    allowed[is.na(allowed)] <- FALSE
    eligible_rows <- which(allowed)
    if (length(eligible_rows)) {
      chosen <- if (mode == "conservative") {
        eligible_rows[.biohelper_representative_order(hits[eligible_rows, , drop = FALSE])[[1L]]]
      } else eligible_rows[[1L]]
      top <- hits[chosen, , drop = FALSE]
      reported_hit <- evidence_hit[hit_evidence_rows[[chosen]]]
      alternative <- hits[hits$taxon != top$taxon, , drop = FALSE]
      if (nrow(alternative) && mode == "conservative") {
        alternative <- alternative[.biohelper_representative_order(alternative), , drop = FALSE]
      }
      if (diagnostic$assignment_rule == "metric_conflict" && identity_top$taxon[[1L]] != top$taxon[[1L]]) {
        alternative <- identity_top
      }
      for (prefix in c("best", "alternative")) {
        hit <- if (prefix == "best") top else alternative
        for (field in c("taxon", "sseqid", "staxid", "pident", "qcovhsp", "qcovs", "bitscore")) {
          value <- if (nrow(hit)) hit[[field]][[1L]] else if (field %in% c("pident", "qcovhsp", "qcovs", "bitscore")) NA_real_ else NA_character_
          diagnostic[[paste0(prefix, "_", field)]] <- value
        }
      }
      diagnostic$pident_gap <- if (nrow(alternative)) top$pident[[1L]] - alternative$pident[[1L]] else NA_real_
      diagnostic$bitscore_gap <- if (nrow(alternative)) top$bitscore[[1L]] - alternative$bitscore[[1L]] else NA_real_
    } else {
      for (field in grep("^(best_|alternative_)|_gap$", names(diagnostic), value = TRUE)) {
        diagnostic[[field]][] <- NA
      }
    }
  }
  diagnostic$differs_from_conservative <- !identical(unname(assignment), unname(conservative))
  list(assignment = assignment, diagnostics = diagnostic, reported_hit = reported_hit)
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
  for (field in c("pident", "qcovhsp", "qcovs", "evalue", "bitscore", "sseqid", "staxid")) out[[field]] <- pooled[[field]][index]
  out$assignment_method <- .biohelper_alignment_sources(pooled, method_hits)[index]
  for (field in names(.biohelper_assignment_diagnostic_types())) out[[field]] <- pooled[[field]][index]
  out
}
