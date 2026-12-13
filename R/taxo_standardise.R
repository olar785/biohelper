.biohelper_taxonomy_output_ranks <- function() {
  c("Domain", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
}

.biohelper_taxonomy_split_ranks <- function(n_fields = 9L) {
  if (n_fields >= 9L) {
    c("domain", "superkingdom", "kingdom", "phylum", "class", "order", "family", "genus", "species")
  } else {
    c("domain", "kingdom", "phylum", "class", "order", "family", "genus", "species")
  }
}

.biohelper_taxonomy_normalisation_ranks <- function(ranks) {
  ranks <- .biohelper_standardise_rank_names(ranks)
  unique(tolower(ranks))
}

.biohelper_standardise_rank_names <- function(ranks) {
  ranks <- trimws(as.character(ranks))
  ranks_lower <- tolower(ranks)
  ranks_lower[ranks_lower %in% c("domain", "superkingdom")] <- "domain"
  valid <- tolower(.biohelper_taxonomy_output_ranks())
  ranks_lower <- ranks_lower[ranks_lower %in% valid]
  ranks_lower <- unique(ranks_lower)
  stats::setNames(.biohelper_taxonomy_output_ranks(), tolower(.biohelper_taxonomy_output_ranks()))[ranks_lower]
}

.biohelper_detect_column <- function(df, candidates) {
  column_key <- tolower(colnames(df))
  candidates <- tolower(candidates)
  index <- match(candidates, column_key)
  index <- index[!is.na(index)]
  if (length(index) == 0) {
    return(NA_character_)
  }
  colnames(df)[index[[1]]]
}

.biohelper_clean_taxonomy_value <- function(value) {
  value <- as.character(value)
  value <- trimws(value)
  value[value %in% c("", "NA", "Na", "na", "N/A", "n/a", "Unknown", "unknown")] <- NA_character_
  value
}

.biohelper_coalesce_taxonomy_columns <- function(df, candidates) {
  candidates <- candidates[!is.na(candidates)]
  if (length(candidates) == 0) {
    return(rep(NA_character_, nrow(df)))
  }
  out <- rep(NA_character_, nrow(df))
  for (column in candidates) {
    value <- .biohelper_clean_taxonomy_value(df[[column]])
    replace <- is.na(out) & !is.na(value)
    out[replace] <- value[replace]
  }
  out
}

.biohelper_add_split_taxonomy_columns <- function(df, taxonomy_col = "taxonomy") {
  taxonomy_col <- .biohelper_detect_column(df, taxonomy_col)
  if (is.na(taxonomy_col)) {
    return(df)
  }

  taxonomy <- as.character(df[[taxonomy_col]])
  split_taxonomy <- strsplit(taxonomy, ";", fixed = TRUE)
  n_fields <- max(lengths(split_taxonomy), 0L)
  if (n_fields == 0L) {
    return(df)
  }

  split_ranks <- .biohelper_taxonomy_split_ranks(n_fields)
  n_fields <- min(n_fields, length(split_ranks))
  for (rank_index in seq_len(n_fields)) {
    rank <- split_ranks[[rank_index]]
    if (rank %in% tolower(colnames(df))) {
      next
    }
    df[[rank]] <- vapply(
      split_taxonomy,
      function(x) {
        if (length(x) < rank_index) {
          return(NA_character_)
        }
        .biohelper_clean_taxonomy_value(x[[rank_index]])
      },
      character(1)
    )
  }

  df
}

.biohelper_standardise_taxonomy_columns <- function(
  df,
  id_col = NULL,
  output_id_col = NULL,
  taxonomy_col = "taxonomy",
  assignment_method = NULL,
  keep_assignment_method = FALSE,
  keep_alignment_stats = FALSE
) {
  df <- as.data.frame(df, stringsAsFactors = FALSE, check.names = FALSE)
  df <- .biohelper_add_split_taxonomy_columns(df, taxonomy_col = taxonomy_col)

  if (is.null(id_col)) {
    id_col <- .biohelper_detect_column(
      df,
      c("ASV", "ASVs", "feature_id", "feature.id", "OTU", "OTUs")
    )
  } else {
    id_col <- .biohelper_detect_column(df, id_col)
  }
  if (is.na(id_col)) {
    stop("Could not identify the feature/ASV identifier column.", call. = FALSE)
  }
  if (is.null(output_id_col)) {
    output_id_col <- id_col
  }

  rank_aliases <- list(
    Domain = c("domain", "superkingdom"),
    Kingdom = c("Kingdom", "kingdom"),
    Phylum = c("Phylum", "phylum"),
    Class = c("Class", "class"),
    Order = c("Order", "order"),
    Family = c("Family", "family"),
    Genus = c("Genus", "genus"),
    Species = c("Species", "species")
  )

  out <- list()
  out[[output_id_col]] <- as.character(df[[id_col]])

  if (isTRUE(keep_assignment_method)) {
    if (!is.null(assignment_method)) {
      out$assignment_method <- rep(as.character(assignment_method), nrow(df))
    } else {
      method_col <- .biohelper_detect_column(df, c("assignment_method", "assignment_source", "method", "source"))
      out$assignment_method <- if (is.na(method_col)) {
        NA_character_
      } else {
        as.character(df[[method_col]])
      }
    }
  }

  for (rank in .biohelper_taxonomy_output_ranks()) {
    columns <- vapply(
      rank_aliases[[rank]],
      function(alias) .biohelper_detect_column(df, alias),
      character(1)
    )
    out[[rank]] <- .biohelper_coalesce_taxonomy_columns(df, columns)
  }
  if (keep_alignment_stats) {
    aliases <- list(pident = c("pident", "Percent_Identity"), qcovs = c("qcovs", "Sequence_coverage"), qcovhsp = "qcovhsp",
                    evalue = "evalue", bitscore = c("bitscore", "bit.score"), sseqid = c("sseqid", "subject.id"), staxid = c("staxid", "staxids"))
    for (field in names(aliases)) {
      column <- .biohelper_detect_column(df, aliases[[field]])
      value <- if (is.na(column)) rep(NA_character_, nrow(df)) else df[[column]]
      out[[field]] <- if (field %in% c("sseqid", "staxid")) as.character(value) else suppressWarnings(as.numeric(value))
    }
    if (!"assignment_method" %in% names(out)) {
      column <- .biohelper_detect_column(df, "assignment_method")
      out$assignment_method <- if (!is.null(assignment_method)) rep(assignment_method, nrow(df)) else if (is.na(column)) rep(NA_character_, nrow(df)) else as.character(df[[column]])
    }
    if (is.null(assignment_method)) {
      # Legacy final tables used support_method for the alignment's search
      # source, while assignment_method could describe a taxonomic decision.
      column <- .biohelper_detect_column(df, "support_method")
      if (!is.na(column)) {
        legacy_source <- as.character(df[[column]])
        known <- !is.na(legacy_source) & legacy_source %in% c("megablast", "blastn")
        out$assignment_method[known] <- legacy_source[known]
      }
    }
    out$assignment_method[!out$assignment_method %in% c("megablast", "blastn")] <- NA_character_
    diagnostic_types <- .biohelper_assignment_diagnostic_types()
    for (field in names(diagnostic_types)) {
      aliases <- if (field == "retained_hits") c(field, "qualifying_hits") else field
      column <- .biohelper_detect_column(df, aliases)
      value <- if (is.na(column)) rep(NA_character_, nrow(df)) else df[[column]]
      if (field == "assignment_rule") {
        value <- as.character(value)
        value[!is.na(value) & value == "lca"] <- "lca_agreement"
      }
      out[[field]] <- if (diagnostic_types[[field]] == "double") suppressWarnings(as.numeric(value)) else if (diagnostic_types[[field]] == "logical") as.logical(value) else as.character(value)
    }
  }

  as.data.frame(out, stringsAsFactors = FALSE, check.names = FALSE)
}

.biohelper_taxonomy_resolution_count <- function(df, ranks = .biohelper_taxonomy_output_ranks()) {
  rowSums(!is.na(df[, ranks, drop = FALSE]) & df[, ranks, drop = FALSE] != "")
}

.biohelper_missing_taxonomy_count <- function(df, ranks = .biohelper_taxonomy_output_ranks()) {
  rowSums(is.na(df[, ranks, drop = FALSE]) | df[, ranks, drop = FALSE] == "")
}

.biohelper_n_distinct_non_missing <- function(value) {
  length(unique(value[!is.na(value) & value != ""]))
}

.biohelper_merge_blast_taxonomy_tables <- function(tables) {
  if (is.null(names(tables)) || any(names(tables) == "")) {
    stop("`tables` must be a named list of BLAST taxonomy tables.", call. = FALSE)
  }

  if (anyDuplicated(names(tables)) || length(tables) > 2L || !all(names(tables) %in% c("megablast", "blastn"))) stop("Supply one or both uniquely named megablast/blastn tables.", call. = FALSE)
  tables <- tables[intersect(c("megablast", "blastn"), names(tables))]
  ranks <- .biohelper_taxonomy_output_ranks()
  normalised <- lapply(names(tables), function(method) {
    x <- .biohelper_standardise_taxonomy_columns(tables[[method]], output_id_col = "ASV",
      assignment_method = method, keep_assignment_method = TRUE, keep_alignment_stats = TRUE)
    if (anyNA(x$ASV) || any(!nzchar(x$ASV))) stop("ASV identifiers must be non-empty.", call. = FALSE)
    if (anyDuplicated(x$ASV)) {
      for (id in unique(x$ASV[duplicated(x$ASV)])) {
        if (nrow(unique(x[x$ASV == id, ranks, drop = FALSE])) > 1L) stop("Conflicting duplicate ASV in ", method, ": ", id, call. = FALSE)
      }
      x <- x[.biohelper_representative_order(x), , drop = FALSE]
      x <- x[!duplicated(x$ASV), , drop = FALSE]
    }
    x
  })
  names(normalised) <- names(tables)
  asvs <- sort(unique(as.character(unlist(lapply(normalised, function(x) x$ASV)))))
  align <- function(x) {
    out <- x[match(asvs, x$ASV), , drop = FALSE]
    rownames(out) <- NULL
    out
  }
  a <- align(normalised[[1L]])
  b <- if (length(normalised) == 2L) align(normalised[[2L]]) else a[rep(NA_integer_, length(asvs)), , drop = FALSE]
  a_present <- !is.na(a$ASV)
  b_present <- !is.na(b$ASV)
  representatives <- rbind(a, b)
  priority <- integer(nrow(representatives))
  priority[.biohelper_representative_order(representatives, representatives$assignment_method)] <- seq_len(nrow(representatives))
  best_a <- priority[seq_along(asvs)] < priority[length(asvs) + seq_along(asvs)]
  count_a <- .biohelper_taxonomy_resolution_count(a, ranks)
  count_b <- .biohelper_taxonomy_resolution_count(b, ranks)
  choose_a <- a_present & (!b_present | count_a > count_b | (count_a == count_b & best_a))
  values <- a[, ranks, drop = FALSE]
  values[!choose_a, ] <- b[!choose_a, ranks, drop = FALSE]
  conflicts <- as.matrix(!is.na(a[, ranks, drop = FALSE]) & !is.na(b[, ranks, drop = FALSE]) & a[, ranks, drop = FALSE] != b[, ranks, drop = FALSE])
  conflicts[is.na(conflicts)] <- FALSE
  has_conflict <- rowSums(conflicts) > 0L
  first <- if (length(asvs)) max.col(conflicts, ties.method = "first") else integer()
  for (j in seq_along(ranks)) values[has_conflict & first <= j, j] <- NA_character_
  support_a <- ifelse(has_conflict, a_present & (!b_present | best_a), choose_a)
  selected_method <- ifelse(choose_a, a$assignment_method, b$assignment_method)
  representative_method <- ifelse(support_a, a$assignment_method, b$assignment_method)
  out <- data.frame(ASV = asvs, values, stringsAsFactors = FALSE, check.names = FALSE)
  for (field in c("pident", "qcovhsp", "qcovs", "evalue", "bitscore", "sseqid", "staxid", names(.biohelper_assignment_diagnostic_types()))) out[[field]] <- ifelse(support_a, a[[field]], b[[field]])
  out$assignment_method <- representative_method
  has_statistics <- !is.na(out$pident) | !is.na(out$qcovs) | !is.na(out$evalue)
  out$assignment_method[!has_statistics] <- selected_method[!has_statistics]
  out$assignment_method[!has_statistics & rowSums(!is.na(values)) == 0L] <- NA_character_
  out
}

.biohelper_format_blastn_taxo_assignment_output <- function(out) {
  out <- .biohelper_standardise_taxonomy_columns(
    out,
    id_col = NULL,
    output_id_col = "ASV",
    keep_alignment_stats = TRUE
  )
  .biohelper_validate_blastn_taxo_assignment_output(out)
  out <- janitor::clean_names(out)
  out <- out[, c("asv", tolower(.biohelper_taxonomy_output_ranks()), .biohelper_blast_stats_columns()), drop = FALSE]
  .biohelper_validate_blastn_taxo_assignment_output(out)
  out
}

.biohelper_validate_blastn_taxo_assignment_output <- function(out) {
  method <- .biohelper_detect_column(out, "assignment_method")
  if (!is.na(method) && any(!is.na(out[[method]]) & !out[[method]] %in% c("megablast", "blastn"))) {
    stop("assignment_method must be megablast, blastn or NA.", call. = FALSE)
  }
  domain_col <- .biohelper_detect_column(out, c("Domain", "domain"))
  bad_domain <- !is.na(domain_col) &&
    any(tolower(trimws(as.character(out[[domain_col]]))) %in% c("blastn", "megablast"), na.rm = TRUE)

  if (bad_domain) {
    stop(
      "Internal blastn_taxo_assignment merge error: Domain contains assignment method values. ",
      "This indicates column shifting before writing the taxonomy output. ",
      "Columns are: ",
      paste(names(out), collapse = ", "),
      call. = FALSE
    )
  }

  invisible(out)
}
