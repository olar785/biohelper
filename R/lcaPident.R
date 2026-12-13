#' Assign taxonomy from BLAST hits using LCA and identity thresholds
#'
#' @description
#' Process raw 12-column BLAST hits against a validated local NCBI taxonomy
#' database. Retains representative alignment statistics separately from the
#' multi-hit taxonomic consensus. No online taxonomy lookups are performed.
#'
#' @param blast_file Single headerless 12-column BLAST TSV or CSV, in this order:
#' qseqid, qlen, pident, sseqid, sgi, evalue, bitscore, staxids, sscinames,
#' sblastnames, qcovs, qcovhsp. Empty successful BLAST output is accepted.
#' Use this legacy input OR the named search-file arguments below.
#' @param output_file Genuine CSV output path. Defaults to
#' `blastn_taxo_assignment.csv` in the working directory for every input type
#' and assignment mode. Supply a different path only for a custom filename.
#' Existing output is preserved in an archive before a validated replacement
#' is published.
#' @param ftbl_file Retained for compatibility; currently unused. No feature
#' table join is performed. The workflow wrapper retains every FASTA query.
#' @param minSim Species identity threshold, default 97 percent. Does not
#' filter all hits by identity. Sensitive mode always enforces rank thresholds.
#' @param minCov Minimum individual-alignment query coverage (qcovhsp), default
#' 80 percent. Identity and coverage are evaluated on the same alignment segment.
#' qcovs is combined query coverage for a reference and is not the filter.
#' @param pident `"no"` (standalone default), `"before"` or `"after"`.
#' before masks each hit's rank according to that hit's identity, then computes
#' LCA. after computes LCA, then masks ranks using the representative hit's
#' identity. no applies no identity thresholds to conservative assignments.
#' The wrapper's default is before. Sensitive mode requires pident="before";
#' explicitly supply this for standalone sensitive calls because its default is no.
#' Using after/no with sensitive mode raises an informative error.
#' @param pgenus Genus identity threshold, default 95 percent.
#' @param pfamily Family identity threshold, default 87 percent.
#' @param porder Order identity threshold, default 83 percent.
#' @param pclass Class identity threshold, default 81 percent.
#' @param pphylum Phylum identity threshold, default 79 percent.
#' @param pkingdom Kingdom identity threshold, default 71 percent.
#' @param taxonly Retained for compatibility. Both settings return the processed
#' taxonomy with representative alignment statistics; statistics are not removed.
#' @param update Logical, default FALSE. TRUE performs one safe HTTPS taxonomy
#' update before this standalone call. FALSE never downloads. See
#' [blastn_taxo_assignment()] for cache protection and update details.
#' @param verbose Logical; print resolved/unresolved TaxID counts and output summary.
#' @param taxonomy_db Optional NCBI taxonomy SQLite path; accepts taxizedb or
#' taxonomizr names/nodes schemas. NULL uses an existing biohelper cache, otherwise
#' taxizedb's existing NCBI.sql. Missing/inaccessible/corrupt databases fail early.
#'
#' @param assignment_mode `"conservative"` (default) retains multi-hit LCA.
#' `"sensitive"` resolves the first conflicting rank using the best qualifying
#' hit, provided the original evidence has no known disagreement at broader
#' ranks. See Assignment modes and diagnostics below.
#'
#' @param megablast_file Optional raw megablast output in the same 12-column
#' format as blast_file. Supply this and/or blastn_file instead of blast_file
#' to retain the search source and receive the wrapper's separate-rank output.
#' @param blastn_file Optional raw blastn output. When both named search files
#' are supplied, pool their raw hits BEFORE filtering and assignment, as with
#' method="both" in [blastn_taxo_assignment()]. No BLAST searches are run.
#'
#' @section Search-file inputs and output:
#' The default filename is always `blastn_taxo_assignment.csv`, matching
#' [blastn_taxo_assignment()]. Input search files and assignment mode do not
#' change this name. An explicitly supplied output_file is respected.
#'
#' Existing blast_file calls retain the legacy packed-taxonomy output. Using
#' megablast_file and/or blastn_file writes ONE 33-column CSV with separate
#' domain-to-species columns, eligible alignment statistics, assignment_method
#' and all assignment diagnostics, matching the workflow wrapper's layout.
#' assignment_method is the representative alignment's source, megablast or
#' blastn, or NA when no eligible named alignment can be reported. Identical representative hits
#' present in both searches prefer megablast. It does not identify the source
#' of every hit supporting the assignment or the diagnostic best candidate.
#' Both modes use pooled raw evidence, including retained_hits and candidate_taxa;
#' records shared between searches are counted separately. One empty search is
#' supported, as are two empty searches. Query IDs absent from both files cannot
#' be reconstructed without the workflow's query FASTA. No extra kingdom filling
#' is applied. Only the requested final CSV is created, apart from an archive
#' when replacing existing output. Inputs and output must have different paths.
#'
#' @section Assignment modes and diagnostics:
#' Sensitive mode requires pident="before" and first masks each hit's ranks by
#' the existing identity thresholds. It retains the original LCA, then can resolve only its
#' first conflict from kingdom through species. A genus conflict can yield a
#' best-hit genus, but species remains missing because the original genus evidence
#' disagreed. Missing broader ranks do not count as agreement or conflict and
#' remain missing. A domain conflict is never resolved by best hit.
#'
#' At the assessed rank, sensitive mode compares two descending rankings:
#' bitscore then percent identity, and percent identity then bitscore. It resolves
#' the conflict only when BOTH rankings select the same unique taxon. A tie in
#' one metric can be resolved by the other. If either ranking's best scoring
#' pair names different taxa, retain LCA as tied. If the rankings select different
#' unique taxa, retain LCA as metric_conflict. Compare taxa, not accessions:
#' different references of the same taxon can lead the two rankings. Differences
#' among lower-ranked competitors do not block an agreed winner. Coverage remains
#' an eligibility filter and diagnostic; it does not resolve taxonomic ties.
#' Subject/TaxID ordering only makes displayed diagnostics reproducible; it cannot
#' decide taxonomy. All TaxIDs in a merged reference participate, including when
#' they create a tie within one reference.
#'
#' Diagnostics describe the first conflict in per-hit-thresholded evidence, or
#' the deepest named qualifying rank when none conflicts. assessed_rank identifies
#' that rank. assignment_rule is lca_agreement for no named eligible conflict,
#' lca_conflict for conservative LCA or an ineligible rank, metric_conflict for
#' different unique winners under the two sensitive rankings, best_hit for
#' sensitive resolution when both rankings agree, tied when different taxa share
#' the best scoring pair in either sensitive ranking (bitscore-first in
#' conservative diagnostics), unresolved when retained records lack usable
#' taxonomy, or no_hits when coverage/name screening removes all records.
#'
#' The main pident, qcovhsp, qcovs, evalue, bitscore, sseqid and staxid describe
#' ONE eligible alignment at assessed_rank, consistent with the assigned lineage.
#' With identity masking enabled, it must also meet the identity threshold for
#' the deepest assigned rank. Missing lineage names do not count as conflicts.
#' Conservative mode chooses the lowest E-value, then highest bitscore, identity
#' and individual coverage among eligible candidates. The LCA taxonomy still
#' uses the eligible evidence set: this reference identity is not consensus
#' confidence. Sensitive mode reports the bitscore-first eligible candidate
#' consistent with its assigned lineage. For tied/metric_conflict outcomes it
#' is a displayed candidate, not an assigned winner. If no eligible named
#' candidate can be reported, its alignment statistics remain NA.
#'
#' best_taxon names that displayed candidate at assessed_rank. alternative_*
#' describes a different eligible taxon: the lowest-E-value competitor in
#' conservative mode, or the bitscore-first competitor in sensitive mode.
#' For metric_conflict it instead identifies the opposing identity-first winner.
#' alternative_pident, alternative_qcovhsp, alternative_qcovs and
#' alternative_bitscore belong to the same alternative alignment. pident_gap
#' and bitscore_gap are the reported candidate minus its alternative, or NA
#' without an alternative. Either gap can be negative. Coverage never decides
#' between taxonomic candidates tied on bit score and identity.
#'
#' qcovhsp is coverage of the reported individual alignment; qcovs is combined
#' reference coverage across alignment segments. Neither changes the denominator
#' of pident, which remains percent identity within that individual alignment.
#' retained_hits counts records passing individual coverage/name screening before
#' rank identity masking, including unresolved TaxIDs and repeated search records.
#' candidate_taxa counts distinct eligible taxa at assessed_rank after identity
#' masking. One merged reference can supply several taxa. Alignment measurements
#' and score gaps are not confidence probabilities.
#'
#' conservative_taxonomy stores the conservative eight-rank lineage (domain,
#' kingdom, phylum, class, order, family, genus, species) on the SAME eligible
#' evidence, before extra kingdom filling. It omits the legacy superkingdom slot.
#' The immediately adjacent logical differs_from_conservative is TRUE when the
#' assigned ranks differ from
#' that baseline and FALSE when identical, including when both are unassigned.
#' The comparison is made before extra kingdom filling, so added kingdom labels
#' do not create a difference. Conservative-mode results are FALSE. Legacy
#' outputs with no recoverable comparison may have NA, not an inferred FALSE.
#'
#' Rank-table outputs omit duplicate best_* alignment fields and the constant
#' assignment_mode column. The mode is recorded in provenance parameters, and
#' the conservative baseline is also available in provenance. Legacy packed
#' outputs retain their compatibility aliases and full diagnostics.
#'
#' @details
#' Hits labelled uncultured, unidentified or environmental sample are removed,
#' and qcovhsp must meet minCov. All TaxIDs in a merged reference hit (semicolon or
#' comma separated) contribute lineage evidence; the original implementation
#' used only the first. Unresolved IDs contribute missing taxonomy, not a spurious
#' conflicting name. Unique IDs and shared ancestors are queried in batches with
#' a single read-only SQLite connection, rather than repeated classification calls.
#' An unresolved or identity-masked representative does not suppress known consensus from other hits.
#'
#' Consensus checks ranks from broad to narrow, retaining the unique known value
#' until the first disagreement and clearing that rank and all finer ranks.
#' This corrects the former fine-to-broad loop, which could retain a conflicting
#' genus or kingdom after encountering a species disagreement. The existing
#' conservative per-rank methodology, treatment of missing values and numeric
#' identity thresholds are preserved.
#'
#' The independent all-hit representative formerly shown in the main alignment
#' columns is no longer used for reporting. In legacy pident="after" mode,
#' the initial lowest-E-value alignment is still used for post-LCA masking;
#' the final displayed alignment is selected from eligible supporting candidates.
#' pident="no" retains its historical lack of assignment identity thresholds.
#'
#' ASVs present in the raw table but without qualifying hits are retained with
#' missing assignment/statistics. A wholly empty file returns a typed zero-row
#' table. ASVs absent from raw output cannot be reconstructed by this standalone
#' function; the workflow wrapper adds them from its query FASTA.
#'
#' @return A data.frame written as genuine CSV. Legacy columns `ASVs`, `taxonomy`,
#' `Percent_Identity`, `Sequence_coverage` and `staxid` are retained. Added numeric
#' columns are `pident`, `qcovhsp`, `qcovs`, `evalue` and `bitscore`, plus eligible
#' `sseqid`. Percent_Identity/Sequence_coverage retain their legacy aliases
#' to pident/qcovs; qcovhsp is the actual coverage filter. staxid retains
#' every TaxID attached to the representative hit. taxonomy keeps the compatible
#' nine-slot semicolon format (domain, superkingdom, kingdom, phylum, class,
#' order, family, genus, species); modern domain and legacy superkingdom are
#' normalised to domain, with missing slots written as NA.
#'
#' Attribute `provenance` records database identity/provenance, thresholds, ranking policy,
#' raw/retained hit counts, feature count and resolved/unresolved unique TaxID
#' counts. Named search-file calls additionally record input fingerprints,
#' whether pooling was used and output_format="ranks". Their returned table has
#' the wrapper's 33-column layout described above, instead of the legacy columns. This function always returns the table, including
#' when taxonly=FALSE, preserving the historical return type.
#'
#' @export
#' @examples
#' \dontrun{
#' result <- lcaPident(
#'   blast_file = "blastn_output.csv",
#'   taxonomy_db = "accessionTaxa.sql", pident = "before"
#' )
#' attr(result, "provenance")
#'
#' pooled <- lcaPident(
#'   megablast_file = "megablast_output.csv",
#'   blastn_file = "blastn_output.csv",
#'   assignment_mode = "sensitive", pident = "before",
#'   taxonomy_db = "accessionTaxa.sql"
#' )
#' }
#'

lcaPident <- function(
    blast_file = NULL, output_file = "blastn_taxo_assignment.csv", ftbl_file = NULL,
    minSim = 97, minCov = 80, pident = "no",
    pgenus = 95, pfamily = 87, porder = 83,
    pclass = 81, pphylum = 79, pkingdom = 71,
    taxonly = TRUE, update = FALSE, verbose = FALSE,
    taxonomy_db = NULL, assignment_mode = "conservative",
    megablast_file = NULL, blastn_file = NULL
) {
  assignment_mode <- match.arg(assignment_mode, c("conservative", "sensitive"))
  pident <- match.arg(pident, c("before", "after", "no"))
  if (assignment_mode == "sensitive" && pident != "before") {
    stop('Sensitive mode requires pident = "before" so every candidate meets its rank identity threshold.', call. = FALSE)
  }
  named_input <- !is.null(megablast_file) || !is.null(blastn_file)
  if (named_input && !is.null(blast_file)) {
    stop("Use either blast_file or megablast_file/blastn_file, not both.", call. = FALSE)
  }
  input_files <- if (named_input) Filter(Negate(is.null),
    list(megablast = megablast_file, blastn = blastn_file)) else list(blast_file = blast_file)
  paths <- c(input_files, list(output_file = output_file))
  for (name in names(paths)) {
    path <- paths[[name]]
    if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) {
      stop(name, " must be a single file path.", call. = FALSE)
    }
  }
  input_paths <- vapply(input_files, normalizePath, character(1), mustWork = FALSE)
  if (anyDuplicated(input_paths)) {
    stop("megablast_file and blastn_file must refer to different files.", call. = FALSE)
  }
  if (normalizePath(output_file, mustWork = FALSE) %in% input_paths) {
    stop("output_file must differ from every BLAST input file.", call. = FALSE)
  }
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) stop("verbose must be TRUE or FALSE.", call. = FALSE)
  thresholds <- c(kingdom = pkingdom, phylum = pphylum, class = pclass,
                  order = porder, family = pfamily, genus = pgenus, species = minSim)
  for (value in c(as.list(thresholds), list(minCov))) {
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || value < 0 || value > 100) {
      stop("Identity and coverage thresholds must be numbers between 0 and 100.", call. = FALSE)
    }
  }
  blast_tables <- lapply(input_files, .biohelper_read_blast_stage)
  blast <- do.call(rbind, blast_tables)
  hit_source <- if (named_input) rep(names(input_files), vapply(blast_tables, nrow, integer(1))) else rep(NA_character_, nrow(blast))
  database <- .biohelper_prepare_lca_db(update, taxonomy_db)
  query_ids <- sort(unique(blast$qseqid))
  ranks <- c("domain", "superkingdom", "kingdom", "phylum", "class", "order", "family", "genus", "species")
  keep <- !grepl("uncultured|unidentified|environmental sample", blast$sscinames, ignore.case = TRUE) & blast$qcovhsp >= minCov
  keep[is.na(keep)] <- FALSE
  filtered <- blast[keep, , drop = FALSE]
  filtered_source <- hit_source[keep]
  # A merged BLAST reference can represent several organisms. Use every TaxID
  # for consensus, while retaining one set of alignment statistics per hit.
  taxids <- lapply(filtered$staxids, function(value) {
    if (is.na(value)) return(character())
    unique(trimws(strsplit(as.character(value), "[;,]", perl = TRUE)[[1L]]))
  })
  ids <- unique(unlist(taxids))
  ids <- ids[!is.na(ids) & nzchar(ids)]
  lookup <- .biohelper_lca_lookup(ids, database, verbose)
  result <- data.frame(ASVs = query_ids, taxonomy = rep("Unknown", length(query_ids)),
    pident = rep(NA_real_, length(query_ids)), qcovhsp = rep(NA_real_, length(query_ids)), qcovs = rep(NA_real_, length(query_ids)),
    evalue = rep(NA_real_, length(query_ids)), bitscore = rep(NA_real_, length(query_ids)),
    sseqid = rep(NA_character_, length(query_ids)), staxid = rep(NA_character_, length(query_ids)),
    stringsAsFactors = FALSE)
  result <- cbind(result, .biohelper_empty_assignment_diagnostics(length(query_ids)))
  result$assignment_mode <- rep(assignment_mode, length(query_ids))
  result$differs_from_conservative <- rep(FALSE, length(query_ids))
  result$assignment_rule <- rep("no_hits", length(query_ids))
  result$retained_hits <- rep(0, length(query_ids))
  result$candidate_taxa <- rep(0, length(query_ids))
  representative_source <- rep(NA_character_, length(query_ids))
  grouped <- split(seq_len(nrow(filtered)), filtered$qseqid)
  for (query in names(grouped)) {
    indexes <- grouped[[query]]
    group <- filtered[indexes, , drop = FALSE]
    best_index <- .biohelper_representative_order(group)[[1L]]
    best <- group[best_index, , drop = FALSE]
    row <- match(query, query_ids)
    evidence_ids <- lapply(indexes, function(i) {
      id <- taxids[[i]]
      if (length(id)) id else NA_character_
    })
    evidence_hit <- rep(seq_along(indexes), lengths(evidence_ids))
    evidence_id <- unlist(evidence_ids, use.names = FALSE)
    evidence <- lookup$taxonomy[evidence_id, ranks, drop = FALSE]
    assessed <- .biohelper_rank_assignment(group, evidence, evidence_hit, evidence_id,
      thresholds, pident, assignment_mode, best)
    if (!is.na(assessed$reported_hit)) {
      reported <- group[assessed$reported_hit, , drop = FALSE]
      representative_source[[row]] <- filtered_source[indexes[[assessed$reported_hit]]]
      for (column in c("pident", "qcovhsp", "qcovs", "evalue", "bitscore", "sseqid")) result[[column]][[row]] <- reported[[column]][[1L]]
      result$staxid[[row]] <- reported$staxids[[1L]]
    }
    result$taxonomy[[row]] <- .biohelper_taxonomy_string(assessed$assignment)
    for (field in names(assessed$diagnostics)) result[[field]][[row]] <- assessed$diagnostics[[field]][[1L]]
  }
  # Retain the legacy aliases for direct lcaPident callers, alongside consistent
  # numeric names used by the workflow and final output.
  result$Percent_Identity <- result$pident
  result$Sequence_coverage <- result$qcovs
  result <- result[, c("ASVs", "taxonomy", "Percent_Identity", "Sequence_coverage", "staxid",
                       "pident", "qcovhsp", "qcovs", "evalue", "bitscore", "sseqid", names(.biohelper_assignment_diagnostic_types()))]
  attr(result, "provenance") <- list(database = database[c("identity", "provenance")],
    parameters = list(minSim = minSim, minCov = minCov, pident = pident, thresholds = thresholds, assignment_mode = assignment_mode),
    ranking_policy = if (assignment_mode == "sensitive") "identity_bitscore_agreement_v1" else "lca",
    coverage_metric = "qcovhsp", reporting_policy = "eligible_candidate_v1",
    conservative_taxonomy = stats::setNames(result$conservative_taxonomy, result$ASVs),
    hit_count = nrow(blast), qualifying_hit_count = nrow(filtered), feature_count = length(query_ids),
    resolved_taxids = lookup$resolved, unresolved_taxids = lookup$unresolved)
  if (named_input) {
    provenance <- attr(result, "provenance")
    provenance$input_files <- lapply(input_files, .biohelper_file_fingerprint)
    provenance$pooled <- length(input_files) > 1L
    provenance$output_format <- "ranks"
    result$assignment_method <- representative_source
    result <- .biohelper_format_blastn_taxo_assignment_output(result)
    attr(result, "provenance") <- provenance
  }
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  temporary <- tempfile(".lca_", tmpdir = dirname(output_file))
  on.exit(unlink(temporary))
  readr::write_csv(result, temporary, na = "NA")
  .biohelper_atomic_publish(temporary, output_file, overwrite = FALSE)
  if (verbose) message("Taxonomy written: ", output_file, " (", length(query_ids), " ASVs)")
  result
}
