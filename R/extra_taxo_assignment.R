#' Fill missing kingdom values with custom eukaryote groups
#'
#' @description
#' Fill missing kingdom assignments in a taxonomy table or phyloseq object
#' using curated starting groups and a local NCBI taxonomy database.
#' The possible added labels are `Protozoa`,
#' `Archaeplastida (excl. Viridiplantae)` and `Fungi`.
#' Existing kingdom assignments are preserved.
#'
#' @param obj Taxonomy data.frame, matrix or phyloseq object. Use lowercase
#' rank column names. Matching uses any available `phylum`, `class`, `order`,
#' `family`, `genus` and `species` columns. A missing `kingdom` column is added.
#' @param sqlFile Path to a local NCBI taxonomy SQLite database containing
#' names and nodes. Accession-to-TaxID tables are not required for this function.
#'
#' @details
#' A kingdom is filled only when its value is `NA` or an empty string.
#' Non-empty values, including existing NCBI kingdom assignments, are not
#' replaced. Unmatched rows keep their original kingdom value.
#'
#' For each starting group below, [taxonomizr::getId()] resolves its name
#' against `sqlFile`. [taxonomizr::getDescendants()] retrieves descendant names
#' at the available input ranks, from phylum through species. These descendants
#' are combined with the starting names, so a group can also match directly
#' when it is absent from an older database. Missing or ambiguous starting
#' TaxIDs are not expanded. Matching is case-sensitive and depends on the
#' names, ranks and relationships in the local database.
#'
#' A match in any checked rank is sufficient. The rules are applied in the
#' following order. Once a kingdom is filled, later rules do not change it.
#' \enumerate{
#'   \item `Protozoa` is a broad custom grouping. Starting names are
#'   Telonemia, Telonemida, Stramenopiles, Chrysophyceae, Alveolata, Rhizaria,
#'   Chromeraceae, Amoebozoa, Tubulinea, Discosea, Evosea, Elardia, Flabellinia,
#'   Echinamoebida, Breviatea, Filasterea, Discoba, Euglenozoa, Kinetoplastea,
#'   Jakobida, Heterolobosea, Tsukubamonas, Hemimastigophora, Provora,
#'   Nibbleridia, Nebulidia, Meteora, Haptista, Haptophyta, Centroplasthelida,
#'   Cryptista, Cryptophyceae, Ichthyosporea, Ancyromonadida, Choanoflagellata,
#'   Apusomonadidae, Apusomonadida, Nucleariidae, Rotosphaerida, Colpodellida,
#'   Colpodellaceae, Metamonada, Fornicata, Parabasalia, Preaxostyla, CRuMs,
#'   Collodictyonida, Collodictyonidae, Rigifilida, Mantamonas,
#'   Malawimonadida, Malawimonadidae, Malawimonas and Imasa.
#'   \item `Archaeplastida (excl. Viridiplantae)` uses Rhodophyta,
#'   Bangiophyceae, Florideophyceae, Glaucophyta, Glaucocystophyceae,
#'   Rhodelphidia, Rhodelphis, Picozoa and Picomonadea. Chrysophyceae,
#'   Haptophyta and Cryptophyceae belong to the preceding custom grouping.
#'   Viridiplantae is not included among the starting groups.
#'   \item `Fungi` uses Aphelidea, retaining a broad fungal grouping.
#' }
#'
#' Rank names are not reinterpreted. For example, a genus-only Meteora record
#' can be recognised through `genus`, and its named species can be recognised
#' through database descendants even when intermediate ranks are unavailable.
#' Other columns and feature IDs are excluded from matching and are retained.
#'
#' @section Interpretation and coverage:
#' `Protozoa` combines multiple evolutionary lineages and includes
#' photosynthetic as well as heterotrophic organisms.
#' Green plants and green algae retain their NCBI kingdom assignment,
#' typically `Viridiplantae`, and are excluded from the custom Archaeplastida
#' label. If their kingdom is missing, these extra rules leave it missing.
#' The Aphelidea-to-Fungi rule uses a broad fungal boundary whose acceptance
#' depends on the classification adopted.
#'
#' Coverage depends on the starting lists, the available ranks and the local
#' database. To keep the direct NCBI kingdom assignments when normalising
#' taxonomy, use `taxo_normalisation(..., addExtra = FALSE)`.
#'
#' @return A data.frame for data.frame or matrix input, or a phyloseq object
#' for phyloseq input, with matching missing kingdom values filled.
#' Other columns and row names are retained. The input object is not modified.
#'
#' @seealso [taxo_normalisation()], [blastn_taxo_assignment()]
#' @references
#' Adl et al. (2019). Revisions to the Classification, Nomenclature, and
#' Diversity of Eukaryotes. \doi{10.1111/jeu.12691}.
#'
#' Schön et al. (2021). Single cell genomics reveals plastid-lacking Picozoa
#' are close relatives of red algae. \doi{10.1038/s41467-021-26918-0}.
#'
#' Galindo et al. (2023). Phylogenomics Supports the Monophyly of Aphelids
#' and Fungi and Identifies New Molecular Synapomorphies.
#' \doi{10.1093/sysbio/syac054}.
#'
#' Tikhonenkov et al. (2022). Microbial predators form a new supergroup of
#' eukaryotes. \doi{10.1038/s41586-022-05511-5}.
#'
#' @export
#' @examples
#' \dontrun{
#' # Names and nodes suffice. Accession tables are unnecessary here.
#' taxonomizr::prepareDatabase("accessionTaxa.sql", getAccessions = FALSE)
#' taxa <- data.frame(
#'   kingdom = NA_character_,
#'   phylum = c("Haptophyta", "Glaucophyta", "Nebulidia")
#' )
#' extra_taxo_assignment(taxa, sqlFile = "accessionTaxa.sql")
#' }
extra_taxo_assignment <- function(obj, sqlFile) {
  is_phyloseq <- inherits(obj, "phyloseq")
  if (is_phyloseq) {
    taxonomy <- phyloseq::tax_table(obj, errorIfNULL = FALSE)
    if (is.null(taxonomy)) {
      stop("No taxonomy table found in the phyloseq object.", call. = FALSE)
    }
    df <- as.data.frame(methods::as(taxonomy, "matrix"), stringsAsFactors = FALSE)
  } else if (is.matrix(obj) || inherits(obj, "data.frame")) {
    df <- as.data.frame(obj, stringsAsFactors = FALSE)
  } else {
    stop("`obj` must be a taxonomy data.frame, matrix or phyloseq object.", call. = FALSE)
  }
  if (anyDuplicated(names(df))) {
    stop("Taxonomy column names must be unique.", call. = FALSE)
  }
  if (!is.character(sqlFile) || length(sqlFile) != 1L || is.na(sqlFile) ||
      !nzchar(sqlFile)) {
    stop("`sqlFile` must be one non-empty path to an NCBI taxonomy database.", call. = FALSE)
  }
  if (!"kingdom" %in% names(df)) {
    df$kingdom <- rep(NA_character_, nrow(df))
  }
  return_taxonomy <- function() {
    if (is_phyloseq) {
      phyloseq::tax_table(obj) <- phyloseq::tax_table(as.matrix(df))
      return(obj)
    }
    df
  }
  rank_columns <- intersect(
    c("phylum", "class", "order", "family", "genus", "species"), names(df)
  )
  kingdom <- as.character(df$kingdom)
  unassigned <- is.na(kingdom) | kingdom == ""
  if (!any(unassigned) || !length(rank_columns)) {
    return(return_taxonomy())
  }

  groups <- .biohelper_extra_kingdom_groups()
  seeds <- unique(unlist(groups, use.names = FALSE))
  ids <- stats::setNames(taxonomizr::getId(taxa = seeds, sqlFile = sqlFile), seeds)
  group_taxa <- groups
  for (label in names(groups)) {
    seed_names <- groups[[label]]
    group_ids <- ids[seed_names]
    # An absent or multi-ID name cannot safely seed a descendant search.
    group_ids <- unique(group_ids[!is.na(group_ids) & grepl("^[0-9]+$", group_ids)])
    descendants <- if (length(group_ids)) {
      taxonomizr::getDescendants(
        ids = unname(group_ids), sqlFile = sqlFile, desiredTaxa = rank_columns
      )
    } else {
      character()
    }
    group_taxa[[label]] <- unique(c(seed_names, descendants))
  }
  df <- .biohelper_fill_extra_kingdoms(df, group_taxa, rank_columns)
  return_taxonomy()
}

.biohelper_extra_kingdom_groups <- function() {
  list(
    Protozoa = c(
      "Telonemia", "Telonemida", "Stramenopiles", "Chrysophyceae", "Alveolata",
      "Rhizaria", "Chromeraceae", "Amoebozoa", "Tubulinea", "Discosea", "Evosea",
      "Elardia", "Flabellinia", "Echinamoebida", "Breviatea", "Filasterea",
      "Discoba", "Euglenozoa", "Kinetoplastea", "Jakobida", "Heterolobosea",
      "Tsukubamonas", "Hemimastigophora", "Provora", "Nibbleridia", "Nebulidia",
      "Meteora", "Haptista", "Haptophyta", "Centroplasthelida", "Cryptista",
      "Cryptophyceae", "Ichthyosporea", "Ancyromonadida", "Choanoflagellata",
      "Apusomonadidae", "Apusomonadida", "Nucleariidae", "Rotosphaerida",
      "Colpodellida", "Colpodellaceae", "Metamonada", "Fornicata", "Parabasalia",
      "Preaxostyla", "CRuMs", "Collodictyonida", "Collodictyonidae", "Rigifilida",
      "Mantamonas", "Malawimonadida", "Malawimonadidae", "Malawimonas", "Imasa"
    ),
    `Archaeplastida (excl. Viridiplantae)` = c(
      "Rhodophyta", "Bangiophyceae", "Florideophyceae", "Glaucophyta",
      "Glaucocystophyceae", "Rhodelphidia", "Rhodelphis", "Picozoa", "Picomonadea"
    ),
    Fungi = "Aphelidea"
  )
}
