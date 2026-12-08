.biohelper_merge_input_ids <- function(obj, label, id_col = NULL) {
  prefix <- paste0("Taxonomy input ", label, ": ")
  if (!is.data.frame(obj) && !is.matrix(obj)) {
    stop(prefix, "supply a data.frame or matrix.", call. = FALSE)
  }
  explicit_rows <- if (is.data.frame(obj)) {
    base::.row_names_info(obj, type = 1L) > 0L
  } else !is.null(rownames(obj))
  row_ids <- if (explicit_rows) rownames(obj) else NULL
  df <- as.data.frame(obj, stringsAsFactors = FALSE, check.names = FALSE)
  if (!nrow(df) || !ncol(df)) {
    stop(prefix, "supply at least one feature and one taxonomy column.", call. = FALSE)
  }
  aliases <- c("feature_id", "feature.id", "asv", "asvs", "otu", "otus",
    "motu", "motus", "zotu", "zotus", "qseqid")
  id_columns <- which(tolower(names(df)) %in% aliases)
  selected <- integer()
  if (!is.null(id_col)) {
    if (length(id_col) != 1L || !is.atomic(id_col)) {
      stop(prefix, "id_cols entries must be a column name, column number, NA (row names), or NULL (automatic).", call. = FALSE)
    }
    if (is.na(id_col)) {
      if (!explicit_rows) stop(prefix, "id_cols requests row names, but no explicit row names were supplied.", call. = FALSE)
      ids <- row_ids
    } else {
      if (is.character(id_col)) {
        selected <- which(tolower(names(df)) == tolower(id_col))
      } else if (is.numeric(id_col) && is.finite(id_col) && id_col == floor(id_col) && id_col >= 1L && id_col <= ncol(df)) {
        selected <- as.integer(id_col)
      }
      if (length(selected) != 1L) stop(prefix, "id_cols must select one existing column.", call. = FALSE)
      ids <- as.character(df[[selected]])
    }
    # An explicit choice supersedes other feature-ID fields, which are not
    # taxonomy clues. Generic `id` is retained unless explicitly selected.
    remove <- union(selected, id_columns)
    if (length(remove)) df <- df[, -remove, drop = FALSE]
  } else if (length(id_columns)) {
    ids <- as.character(df[[id_columns[[1L]]]])
    if (any(!vapply(id_columns, function(i) identical(as.character(df[[i]]), ids), logical(1)))) {
      stop(prefix, "identifier columns disagree. Choose the feature ID source with id_cols.", call. = FALSE)
    }
    df <- df[, -id_columns, drop = FALSE]
  } else {
    first <- as.character(df[[1L]])
    taxonomy_first <- tolower(names(df)[[1L]]) %in% c(tolower(.biohelper_taxonomy_output_ranks()),
      "superkingdom", "taxon", "taxonomy")
    if (explicit_rows) {
      credible_first <- !anyNA(first) && all(nzchar(trimws(first))) && !anyDuplicated(first)
      if (!taxonomy_first && tolower(names(df)[[1L]]) != "id" && credible_first && !identical(first, row_ids)) {
        stop(prefix, "row names and a possible legacy first-column ID source disagree. Choose id_cols = list(...): 1 for the first column or NA for row names.", call. = FALSE)
      }
      if (!taxonomy_first && identical(first, row_ids)) selected <- 1L
      ids <- row_ids
    } else if (!taxonomy_first) {
      # Preserve the original first-column convention for custom/CSV headers.
      selected <- 1L
      ids <- first
    } else {
      stop(prefix, "no feature IDs found. Supply ASV row names or an ID column; use id_cols to choose a custom ID source explicitly.", call. = FALSE)
    }
    if (length(selected)) df <- df[, -selected, drop = FALSE]
  }
  if (anyNA(ids) || any(!nzchar(trimws(ids)))) {
    stop(prefix, "feature IDs must be non-missing and non-empty.", call. = FALSE)
  }
  if (!ncol(df)) stop(prefix, "supply at least one taxonomy column besides feature IDs.", call. = FALSE)
  df <- data.frame(feature_id = ids, df, stringsAsFactors = FALSE,
    check.names = FALSE, row.names = NULL)
  df <- df[!duplicated(df), , drop = FALSE]
  if (anyDuplicated(df$feature_id)) {
    duplicated_ids <- unique(df$feature_id[duplicated(df$feature_id)])
    stop(prefix, "conflicting duplicate feature IDs: ",
      paste(utils::head(duplicated_ids, 5L), collapse = ", "),
      ". Each feature must have one consistent row within an input table.", call. = FALSE)
  }
  names(df) <- tolower(names(df))
  df
}

.biohelper_merge_id_choices <- function(df_list, id_cols) {
  choices <- rep(list(NULL), length(df_list))
  if (is.null(id_cols)) return(choices)
  if (!is.list(id_cols) || is.data.frame(id_cols)) stop("`id_cols` must be NULL or a list of ID choices.", call. = FALSE)
  if (!length(id_cols)) return(choices)
  if (is.null(names(id_cols))) {
    if (length(id_cols) != length(df_list)) stop("An unnamed `id_cols` list must have one entry per input table.", call. = FALSE)
    return(id_cols)
  }
  labels <- names(df_list)
  if (anyNA(names(id_cols)) || any(!nzchar(names(id_cols))) || anyDuplicated(names(id_cols)) ||
      is.null(labels) || any(vapply(names(id_cols), function(name) sum(labels == name, na.rm = TRUE) != 1L, logical(1)))) {
    stop("Named `id_cols` entries must uniquely match names in `df_list`.", call. = FALSE)
  }
  choices[match(names(id_cols), labels)] <- id_cols
  choices
}
