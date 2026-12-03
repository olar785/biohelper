.biohelper_merge_input_ids <- function(obj, label) {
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
    "motu", "motus", "zotu", "zotus", "id", "qseqid")
  id_columns <- which(tolower(names(df)) %in% aliases)
  if (length(id_columns)) {
    ids <- as.character(df[[id_columns[[1L]]]])
    if (any(!vapply(id_columns, function(i) identical(as.character(df[[i]]), ids), logical(1)))) {
      stop(prefix, "identifier columns disagree. Supply one consistent feature ID column.", call. = FALSE)
    }
    df <- df[, -id_columns, drop = FALSE]
  } else if (explicit_rows) {
    ids <- row_ids
  } else {
    stop(prefix, "no feature IDs found. Supply ASV IDs in row names or an ID column",
      " named 'feature_id', 'asv' or 'otu'. Rename a custom ID column explicitly;",
      " the first taxonomy column will not be used as an identifier.", call. = FALSE)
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
