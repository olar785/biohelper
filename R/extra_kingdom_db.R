.biohelper_fill_extra_kingdoms <- function(df, group_taxa, rank_columns) {
  kingdom <- as.character(df$kingdom)
  unassigned <- is.na(kingdom) | kingdom == ""
  for (label in names(group_taxa)) {
    accepted <- group_taxa[[label]]
    accepted <- accepted[!is.na(accepted)]
    matches <- Reduce(`|`, lapply(df[rank_columns], function(column) {
      as.character(column) %in% accepted
    }))
    selected <- unassigned & matches
    kingdom[selected] <- label
    unassigned[selected] <- FALSE
  }
  if (!identical(kingdom, as.character(df$kingdom))) df$kingdom <- kingdom
  df
}

# The BLAST workflow accepts compact/taxonomizr and taxizedb schemas. Resolve
# the shared groups on its validated database without copying or altering it.
.biohelper_blast_extra_kingdoms <- function(out, database = NULL, taxonomy_db = NULL) {
  ranks <- intersect(c("phylum", "class", "order", "family", "genus", "species"), names(out))
  if (!nrow(out) || !length(ranks)) return(out)
  missing <- is.na(out$kingdom) | out$kingdom == ""
  has_name <- Reduce(`|`, lapply(out[ranks], function(x) !is.na(x) & nzchar(x)))
  if (!any(missing & has_name)) return(out)
  if (is.null(database)) database <- .biohelper_prepare_lca_db(FALSE, taxonomy_db)
  stable <- function() {
    if (!identical(.biohelper_file_fingerprint(database$path, content = FALSE), database$identity)) {
      stop("Taxonomy database changed during extra kingdom assignment; rerun against one database version.", call. = FALSE)
    }
  }
  stable()
  connection <- DBI::dbConnect(RSQLite::SQLite(), database$path, flags = RSQLite::SQLITE_RO)
  on.exit(DBI::dbDisconnect(connection))
  groups <- .biohelper_extra_kingdom_groups()
  schema <- database$schema
  seeds <- unique(unlist(groups, use.names = FALSE))
  found <- DBI::dbGetQuery(connection, paste0(
    "SELECT CAST(", schema$name_id, " AS TEXT) AS id, ", schema$name,
    " AS name FROM names WHERE ", schema$scientific, " AND ", schema$name,
    " IN (", paste(rep("?", length(seeds)), collapse = ","), ")"
  ), params = as.list(seeds))
  ids <- lapply(split(as.character(found$id), found$name), unique)
  ambiguous <- names(ids)[lengths(ids) > 1L]
  if (length(ambiguous)) {
    warning("Multiple NCBI TaxIDs for kingdom starting names: ", paste(ambiguous, collapse = ", "),
      ". Descendant expansion skipped for these names.", call. = FALSE)
  }
  ids <- ids[lengths(ids) == 1L]
  group_taxa <- groups
  for (label in names(groups)) {
    frontier <- unique(unlist(ids[intersect(groups[[label]], names(ids))], use.names = FALSE))
    seen <- frontier
    accepted <- groups[[label]]
    depth <- 0L
    while (length(frontier)) {
      depth <- depth + 1L
      if (depth > 200L) stop("Excessive depth in NCBI kingdom descendants.", call. = FALSE)
      children <- lapply(split(frontier, ceiling(seq_along(frontier) / 800L)), function(batch) {
        DBI::dbGetQuery(connection, paste0(
          "SELECT CAST(n.", schema$node_id, " AS TEXT) AS id, n.rank, s.", schema$name,
          " AS name FROM nodes n LEFT JOIN names s ON n.", schema$node_id, " = s.",
          schema$name_id, " AND s.", schema$scientific, " WHERE n.", schema$parent,
          " IN (", paste(rep("?", length(batch)), collapse = ","), ")"
        ), params = as.list(as.numeric(batch)))
      })
      children <- do.call(rbind, children)
      if (anyDuplicated(children$id)) stop("Duplicate scientific records in NCBI kingdom descendants.", call. = FALSE)
      selected <- children$rank %in% ranks & !is.na(children$name)
      accepted <- c(accepted, children$name[selected])
      frontier <- setdiff(as.character(children$id), seen)
      seen <- c(seen, frontier)
    }
    group_taxa[[label]] <- unique(accepted)
  }
  stable()
  .biohelper_fill_extra_kingdoms(out, group_taxa, ranks)
}

.biohelper_extra_kingdom_signature <- function(addExtra) {
  list(addExtra = addExtra, implementation = if (addExtra) {
    .biohelper_implementation_hash(list(.biohelper_extra_kingdom_groups,
      .biohelper_fill_extra_kingdoms, .biohelper_blast_extra_kingdoms))
  } else NULL)
}
