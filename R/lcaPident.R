#' Assign taxonomy from BLAST hits using LCA and identity thresholds
#'
#' @description
#' Process raw 12-column BLAST hits against a validated local NCBI taxonomy
#' database. Retains representative alignment statistics separately from the
#' multi-hit taxonomic consensus. No online taxonomy lookups are performed.
#'
#' @param blast_file Headerless 12-column BLAST TSV or CSV, in this order:
#' qseqid, qlen, pident, sseqid, sgi, evalue, bitscore, staxids, sscinames,
#' sblastnames, qcovs, qcovhsp. Empty successful BLAST output is accepted.
#' @param output_file Genuine CSV output path. Existing output is preserved
#' in an archive before a validated replacement is published.
#' @param ftbl_file Retained for compatibility; currently unused. No feature
#' table join is performed. The workflow wrapper retains every FASTA query.
#' @param minSim Species identity threshold, default 97 percent. Does not
#' filter all hits by identity. Sensitive mode always enforces rank thresholds.
#' @param minCov Minimum qcovs (query coverage), default 80 percent.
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
#' @section Assignment modes and diagnostics:
#' Sensitive mode requires pident="before" and first masks each hit's ranks by
#' the existing identity thresholds. It retains the original LCA, then can resolve only its
#' first conflict from kingdom through species. A genus conflict can yield a
#' best-hit genus, but species remains missing because the original genus evidence
#' disagreed. Missing broader ranks do not count as agreement or conflict and
#' remain missing. A domain conflict is never resolved by best hit.
#'
#' At the assessed rank, named qualifying hits are ordered by highest bitscore,
#' then highest percent identity. Coverage remains an eligibility filter and
#' diagnostic; it does not resolve taxonomic ties. This avoids automatically
#' preferring a short perfect alignment over a longer near-perfect alignment.
#' All hits tied on these two measurements participate in the decision. If
#' they name different taxa, retain LCA. Subject/TaxID ordering only makes displayed
#' diagnostics reproducible; it cannot decide taxonomy. All TaxIDs in a merged
#' reference participate, including when they create a tie within one reference.
#'
#' Added diagnostics describe the first conflict in per-hit-thresholded evidence,
#' or the deepest named qualifying rank when there is no conflict. `assessed_rank`
#' identifies that rank. `assignment_rule` is `lca_agreement` when the named,
#' per-hit-thresholded evidence has no known conflict (including a single eligible
#' hit), `lca_conflict` when a conflict remains under LCA, `best_hit` when sensitive
#' mode resolves the first conflict, `tied` for different taxa tied on bitscore
#' and identity, `unresolved` for retained records without usable named taxonomy,
#' or `no_hits` when no records survive coverage/name screening. no_hits can occur
#' after filtering even when raw hits exist; it does not itself trigger fallback. `conservative_taxonomy` stores the conservative nine-slot
#' taxonomy string before extra kingdom filling. `assignment_mode` records the mode.
#' `best_taxon`, `best_sseqid`, `best_staxid`, `best_pident`, `best_qcovs` and
#' `best_bitscore` describe the top candidate. The matching `alternative_*` fields
#' describe the strongest qualifying hit naming a DIFFERENT taxon at this rank,
#' rather than the next reference accession. For a tie, best_taxon is a displayed
#' candidate, not an assigned winner. `pident_gap` and `bitscore_gap` are best minus
#' alternative and are NA without an alternative; pident_gap may be negative.
#' `retained_hits` counts BLAST records passing coverage/name screening BEFORE
#' rank identity masking. It includes records with unresolved TaxIDs or identity
#' too low for the assessed rank, and counts repeated records from the two searches
#' separately. `candidate_taxa` counts distinct named taxa at the assessed rank
#' AFTER applying that rank's identity threshold. A merged reference carrying
#' several TaxIDs can supply multiple taxa while counting as one retained record.
#' These gaps are diagnostic alignment differences, not confidence probabilities.
#'
#' @details
#' Hits labelled uncultured, unidentified or environmental sample are removed,
#' and qcovs must meet minCov. All TaxIDs in a merged reference hit (semicolon or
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
#' The representative is selected among qualifying hits by lowest E-value,
#' highest bitscore, highest identity, highest qcovs and subject identifier, with
#' a canonical row tie-breaker for remaining ties. All its statistics come from
#' the same hit, independently of the multi-hit consensus. Deterministic tie-breaking
#' can also affect after-mode rank masking when tied E-values have different
#' identities. These alignment statistics are not LCA confidence measurements.
#'
#' ASVs present in the raw table but without qualifying hits are retained with
#' missing assignment/statistics. A wholly empty file returns a typed zero-row
#' table. ASVs absent from raw output cannot be reconstructed by this standalone
#' function; the workflow wrapper adds them from its query FASTA.
#'
#' @return A data.frame written as genuine CSV. Legacy columns `ASVs`, `taxonomy`,
#' `Percent_Identity`, `Sequence_coverage` and `staxid` are retained. Added numeric
#' columns are `pident`, `qcovs`, `evalue` and `bitscore`, plus representative
#' `sseqid`. Percent_Identity/Sequence_coverage alias pident/qcovs. staxid retains
#' every TaxID attached to the representative hit. taxonomy keeps the compatible
#' nine-slot semicolon format (domain, superkingdom, kingdom, phylum, class,
#' order, family, genus, species); modern domain and legacy superkingdom are
#' normalised to domain, with missing slots written as NA.
#'
#' Attribute `provenance` records database identity/provenance, thresholds,
#' raw/retained hit counts, feature count and resolved/unresolved unique TaxID
#' counts. The wrapper records the method-specific assignment/support provenance
#' in its final rank table. This function always returns the table, including
#' when taxonly=FALSE, preserving the historical return type.
#'
#' @export
#' @examples
#' \dontrun{
#' result <- lcaPident(
#'   blast_file = "blastn_output.csv", output_file = "blastn_output_processed.csv",
#'   taxonomy_db = "accessionTaxa.sql", pident = "before"
#' )
#' attr(result, "provenance")
#' }
#'

lcaPident <- function(
    blast_file, output_file, ftbl_file = NULL,
    minSim = 97, minCov = 80, pident = "no",
    pgenus = 95, pfamily = 87, porder = 83,
    pclass = 81, pphylum = 79, pkingdom = 71,
    taxonly = TRUE, update = FALSE, verbose = FALSE,
    taxonomy_db = NULL, assignment_mode = "conservative"
) {
  assignment_mode <- match.arg(assignment_mode, c("conservative", "sensitive"))
  pident <- match.arg(pident, c("before", "after", "no"))
  if (assignment_mode == "sensitive" && pident != "before") {
    stop('Sensitive mode requires pident = "before" so every candidate meets its rank identity threshold.', call. = FALSE)
  }
  for (path in list(blast_file, output_file)) if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) stop("blast_file and output_file must be single file paths.", call. = FALSE)
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) stop("verbose must be TRUE or FALSE.", call. = FALSE)
  thresholds <- c(kingdom = pkingdom, phylum = pphylum, class = pclass,
                  order = porder, family = pfamily, genus = pgenus, species = minSim)
  for (value in c(as.list(thresholds), list(minCov))) {
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || value < 0 || value > 100) {
      stop("Identity and coverage thresholds must be numbers between 0 and 100.", call. = FALSE)
    }
  }
  database <- .biohelper_prepare_lca_db(update, taxonomy_db)
  blast <- .biohelper_read_blast_stage(blast_file)
  query_ids <- sort(unique(blast$qseqid))
  ranks <- c("domain", "superkingdom", "kingdom", "phylum", "class", "order", "family", "genus", "species")
  keep <- !grepl("uncultured|unidentified|environmental sample", blast$sscinames, ignore.case = TRUE) & blast$qcovs >= minCov
  keep[is.na(keep)] <- FALSE
  filtered <- blast[keep, , drop = FALSE]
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
    pident = rep(NA_real_, length(query_ids)), qcovs = rep(NA_real_, length(query_ids)),
    evalue = rep(NA_real_, length(query_ids)), bitscore = rep(NA_real_, length(query_ids)),
    sseqid = rep(NA_character_, length(query_ids)), staxid = rep(NA_character_, length(query_ids)),
    stringsAsFactors = FALSE)
  result <- cbind(result, .biohelper_empty_assignment_diagnostics(length(query_ids)))
  result$assignment_mode <- rep(assignment_mode, length(query_ids))
  result$assignment_rule <- rep("no_hits", length(query_ids))
  result$retained_hits <- rep(0, length(query_ids))
  result$candidate_taxa <- rep(0, length(query_ids))
  grouped <- split(seq_len(nrow(filtered)), filtered$qseqid)
  for (query in names(grouped)) {
    indexes <- grouped[[query]]
    group <- filtered[indexes, , drop = FALSE]
    best <- group[.biohelper_representative_order(group)[[1L]], , drop = FALSE]
    row <- match(query, query_ids)
    for (column in c("pident", "qcovs", "evalue", "bitscore", "sseqid")) result[[column]][[row]] <- best[[column]][[1L]]
    result$staxid[[row]] <- best$staxids[[1L]]
    evidence_ids <- lapply(indexes, function(i) {
      id <- taxids[[i]]
      if (length(id)) id else NA_character_
    })
    evidence_hit <- rep(seq_along(indexes), lengths(evidence_ids))
    evidence_id <- unlist(evidence_ids, use.names = FALSE)
    evidence <- lookup$taxonomy[evidence_id, ranks, drop = FALSE]
    assessed <- .biohelper_rank_assignment(group, evidence, evidence_hit, evidence_id,
      thresholds, pident, assignment_mode, best)
    result$taxonomy[[row]] <- .biohelper_taxonomy_string(assessed$assignment)
    for (field in names(assessed$diagnostics)) result[[field]][[row]] <- assessed$diagnostics[[field]][[1L]]
  }
  # Retain the legacy aliases for direct lcaPident callers, alongside consistent
  # numeric names used by the workflow and final output.
  result$Percent_Identity <- result$pident
  result$Sequence_coverage <- result$qcovs
  result <- result[, c("ASVs", "taxonomy", "Percent_Identity", "Sequence_coverage", "staxid",
                       "pident", "qcovs", "evalue", "bitscore", "sseqid", names(.biohelper_assignment_diagnostic_types()))]
  attr(result, "provenance") <- list(database = database[c("identity", "provenance")],
    parameters = list(minSim = minSim, minCov = minCov, pident = pident, thresholds = thresholds, assignment_mode = assignment_mode),
    hit_count = nrow(blast), qualifying_hit_count = nrow(filtered), feature_count = length(query_ids),
    resolved_taxids = lookup$resolved, unresolved_taxids = lookup$unresolved)
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  temporary <- tempfile(".lca_", tmpdir = dirname(output_file))
  on.exit(unlink(temporary))
  readr::write_csv(result, temporary, na = "NA")
  .biohelper_atomic_publish(temporary, output_file, overwrite = FALSE)
  if (verbose) message("Taxonomy written: ", output_file, " (", length(query_ids), " ASVs)")
  result
}
