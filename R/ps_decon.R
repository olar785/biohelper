#' ps_decon
#'
#' @description
#' This function offers 3 different options to remove putative sequence contamination
#' of a phyloseq object. The microDecon option is a wrapper of the decon function
#' from microDecon R package. It performs the decon function on a phyloseq object
#' with sample data and returns a decontaminated phyloseq object with sample data,
#' taxonomy and reference sequences if present.
#'
#' The 'max_v' option subtract read associated to putative contaminant ASV by using
#' their max read count in blank(s).
#'
#' Finally, the 'complete_asv_removal' removes all ASVs found in blanks from the dataset.
#'
#' Note that the 'max_v' option does not take into account the compositional nature of the data.
#'
#' Also note that microDecon assumes a common source of contamination. Quoting the authors,
#' "If substantial differences among blanks occur only across experimental blocks, such as
#' extraction kits (suggesting consistent contamination within a block), then use microDecon
#' separately for each block. If, however, there is substantial variability among blanks within
#' blocks (suggesting contamination from poor laboratory techniques), microDecon will not be effective.
#'
#' By default, `amplicon_type` identifies roles: after trimming whitespace and
#' ignoring case, exactly `"sample"` means a biological library. Every other
#' non-empty label is a control, including `"blank"`, `"negative control"`,
#' `"control sample"` and `"negative sample"`. Labels are never matched by a
#' substring and their alphabetical order is irrelevant. Missing/empty labels
#' are rejected. This convention does not distinguish negative from positive
#' controls: exclude positive controls from the object before correction.
#' Supply `control_samples` to select controls explicitly by
#' [phyloseq::sample_names()] instead; all remaining libraries are biological
#' samples and `amplicon_type` is then optional. Original role labels are retained.
#'
#' For microDecon, eligible control columns are explicitly placed first. Sample
#' columns and `numb.ind` are constructed from the same ordered sample IDs.
#' `group` partitions samples for microDecon's threshold step; it does not select
#' separate contamination profiles. Run separate calls for separate contamination
#' sources as recommended above. Missing sample group values are rejected;
#' group values on control libraries are ignored.
#'
#' If you use the decon function for publication, please cite the authors of the microDecon R package (citation('microDecon')).

#'
#' For example:
#'
#' | sample_id | amplicon_type | extraction_batch | extraction_method | etc. |
#' | --- | --- | --- | --- | --- |
#' | sample1 | sample | 1 | manual | NA |
#' | sample2 | sampling_blank | 1 | manual | NA |
#' | sample3 | dna_extraction_blank | 2 | robot | NA |
#' | sample4 | sample | 2 | robot | NA |
#' | sample5 | pcr_blank | 2 | robot | NA |
#'
#'
#' @param ps_temp Phyloseq object to decontaminate.
#' @param method Method to be used for decontamination. Options are
#'   `"microDecon"` (using [microDecon::decon()]), `"max_v"` and
#'   `"complete_asv_removal"`.
#' @param group Metadata column used in the `numb.ind` argument of
#'   [microDecon::decon()].
#' @param runs,thresh,prop.thresh,regression,low.threshold,up.threshold
#'   Arguments passed to [microDecon::decon()] when `method = "microDecon"`.
#' @param min_reads Minimum sample read count retained before running
#'   `method = "microDecon"`. Libraries must have strictly more than this
#'   number of reads. Roles and group sizes are checked again after filtering.
#' @param control_samples Optional character vector of control library IDs from
#'   [phyloseq::sample_names()]. Overrides `amplicon_type` role selection for all
#'   methods. IDs must be non-missing, unique and present in the object. At least
#'   one control and one biological library must remain after filtering.
#'
#' @export
#' @examples
#' ps_decon(ps_test_data, method = "microDecon", group = "dna_extraction_batch_id")

ps_decon = function(ps_temp, method = "complete_asv_removal", group = NA, runs = 2,
                    thresh = 0.7, prop.thresh = 5e-05, regression = 0, low.threshold = 40,
                    up.threshold = 400, min_reads = 10, control_samples = NULL) {
  methods_available = c("complete_asv_removal", "max_v", "microDecon")
  if (!is.character(method) || length(method) != 1L || is.na(method) ||
      !method %in% methods_available) {
    stop("method must be one of: ", paste(methods_available, collapse = ", "), ".")
  }
  if (!methods::is(ps_temp, "phyloseq")) stop("ps_temp must be a phyloseq object.")
  library_ids = phyloseq::sample_names(ps_temp)
  metadata = phyloseq::sample_data(ps_temp, errorIfNULL = FALSE)
  metadata = if (is.null(metadata)) data.frame(row.names = library_ids) else {
    data.frame(metadata, check.names = FALSE)
  }
  metadata_index = match(library_ids, rownames(metadata))
  if (anyNA(metadata_index) || anyDuplicated(library_ids)) {
    stop("Sample metadata must match unique phyloseq sample_names.")
  }
  metadata = metadata[metadata_index, , drop = FALSE]

  # Resolve roles once by exact labels or explicit IDs, never by label substrings.
  if (is.null(control_samples)) {
    if (!"amplicon_type" %in% names(metadata)) {
      stop("The 'amplicon_type' column is missing. Label biological libraries 'sample', ",
           "or supply control_samples as explicit control library IDs.")
    }
    roles = tolower(trimws(as.character(metadata$amplicon_type)))
    missing_roles = is.na(roles) | !nzchar(roles)
    if (any(missing_roles)) {
      stop("Missing or empty amplicon_type for: ", paste(library_ids[missing_roles], collapse = ", "),
           ". Assign roles or supply control_samples explicitly.")
    }
    control_ids = library_ids[roles != "sample"]
  } else {
    if (!is.character(control_samples) || !length(control_samples) ||
        anyNA(control_samples) || any(!nzchar(trimws(control_samples))) ||
        anyDuplicated(control_samples)) {
      stop("control_samples must be a non-empty character vector of unique, non-missing library IDs.")
    }
    unknown = setdiff(control_samples, library_ids)
    if (length(unknown)) stop("Unknown control_samples IDs: ", paste(unknown, collapse = ", "), ".")
    control_ids = library_ids[library_ids %in% control_samples]
  }
  sample_ids = library_ids[!library_ids %in% control_ids]
  if (!length(control_ids) || !length(sample_ids)) {
    stop("At least one control and one biological library are required. ",
         "By default only the exact label 'sample' denotes biological libraries.")
  }

  # Phyloseq sample names are authoritative; preserve any conflicting metadata IDs.
  if (!"sample_id" %in% names(metadata)) {
    metadata = dplyr::mutate(metadata, sample_id = !!library_ids)
  } else if (!identical(as.character(metadata$sample_id), library_ids)) {
    backup = utils::tail(make.unique(c(names(metadata), "original_sample_id")), 1L)
    metadata = dplyr::mutate(metadata,
      !!!stats::setNames(list(metadata[["sample_id"]]), backup), sample_id = !!library_ids)
  }
  phyloseq::sample_data(ps_temp) = phyloseq::sample_data(metadata)
  counts = methods::as(phyloseq::otu_table(ps_temp), "matrix")
  if (!phyloseq::taxa_are_rows(ps_temp)) counts = t(counts)
  if (anyNA(counts) || any(!is.finite(counts)) || any(counts < 0)) {
    stop("Read counts must be finite, non-missing and non-negative.")
  }
  if (method == "microDecon" && (!is.numeric(min_reads) || length(min_reads) != 1L ||
      is.na(min_reads) || !is.finite(min_reads) || min_reads < 0)) {
    stop("min_reads must be a single finite, non-negative number.")
  }
  cutoff = if (method == "microDecon") min_reads else 0
  eligible = colnames(counts)[colSums(counts) > cutoff]
  control_ids = control_ids[control_ids %in% eligible]
  sample_ids = sample_ids[sample_ids %in% eligible]
  if (!length(control_ids) || !length(sample_ids)) {
    stop("No eligible ", if (!length(control_ids)) "control" else "biological", " libraries remain ",
         "after read-depth filtering (> ", cutoff, " reads).")
  }
  control_labels = if ("amplicon_type" %in% names(metadata)) {
    paste0(control_ids, " [", as.character(metadata[control_ids, "amplicon_type"]), "]")
  } else control_ids
  message("Using ", length(control_ids), " control libraries and ", length(sample_ids),
          " biological libraries after read-depth filtering. Controls: ",
          paste(control_labels, collapse = "; "))
  counts = counts[rowSums(counts[, eligible, drop = FALSE]) > 0, eligible, drop = FALSE]
  shared = rowSums(counts[, control_ids, drop = FALSE]) > 0
  corrected = counts[, sample_ids, drop = FALSE]

  if (method == "microDecon") {
    grouped = !(is.null(group) || (length(group) == 1L && is.na(group)))
    if (grouped && (!is.character(group) || length(group) != 1L || !group %in% names(metadata))) {
      stop("group must be NA/NULL or the name of one sample metadata column.")
    }
    if (grouped) {
      sample_groups = metadata[sample_ids, group]
      missing_groups = is.na(sample_groups) | !nzchar(trimws(as.character(sample_groups)))
      if (any(missing_groups)) {
        stop("Missing group values for biological libraries: ",
             paste(sample_ids[missing_groups], collapse = ", "), ".")
      }
      sample_order = order(sample_groups, sample_ids, method = "radix")
      sample_ids = sample_ids[sample_order]
      sample_groups = sample_groups[sample_order]
      group_sizes = tabulate(match(sample_groups, unique(sample_groups)))
    } else {
      sample_ids = sort(sample_ids, method = "radix")
      group_sizes = length(sample_ids)
    }
    control_ids = sort(control_ids, method = "radix")
    ordered_ids = c(control_ids, sample_ids)
    stopifnot(!anyDuplicated(ordered_ids), !length(intersect(control_ids, sample_ids)),
              sum(group_sizes) == length(sample_ids), setequal(ordered_ids, eligible))

    # Safe internal column names avoid collisions with microDecon's reserved names.
    # Counts only: preserve taxonomy and all other attached components on the object.
    internal_controls = paste0("biohelper_control_", seq_along(control_ids))
    internal_samples = paste0("biohelper_sample_", seq_along(sample_ids))
    micro_counts = counts[sort(rownames(counts), method = "radix"), ordered_ids, drop = FALSE]
    colnames(micro_counts) = c(internal_controls, internal_samples)
    micro_input = data.frame(OTU_ID = rownames(micro_counts), micro_counts, check.names = FALSE)
    stopifnot(identical(names(micro_input)[1L + seq_along(control_ids)], internal_controls),
              identical(utils::tail(names(micro_input), length(sample_ids)), internal_samples))
    result = microDecon::decon(data = micro_input, numb.blanks = length(control_ids),
      numb.ind = group_sizes, taxa = FALSE, runs = runs, thresh = thresh,
      prop.thresh = prop.thresh, regression = regression,
      low.threshold = low.threshold, up.threshold = up.threshold)$decon.table
    expected_columns = c("OTU_ID", if (length(control_ids) > 1L) "Mean.blank" else internal_controls,
                          internal_samples)
    if (anyDuplicated(result$OTU_ID) || !all(result$OTU_ID %in% rownames(counts)) ||
        !identical(names(result), expected_columns)) {
      stop("microDecon returned unexpected ASV or biological-library IDs.")
    }
    # microDecon omits completely removed ASVs; restore those rows as zeros.
    corrected = matrix(0, nrow = nrow(counts), ncol = length(sample_ids),
                       dimnames = list(rownames(counts), sample_ids))
    corrected[as.character(result$OTU_ID), ] = as.matrix(result[, internal_samples, drop = FALSE])
  } else if (method == "max_v") {
    maxima = apply(counts[, control_ids, drop = FALSE], 1, max)
    corrected = sweep(corrected, 1, maxima[rownames(corrected)], FUN = "-")
    corrected[corrected < 0] = 0
  } else {
    corrected = corrected[!shared, , drop = FALSE]
  }
  if (anyNA(corrected) || any(!is.finite(corrected)) || any(corrected < 0) ||
      any(corrected > counts[rownames(corrected), colnames(corrected), drop = FALSE])) {
    stop("Invalid corrected counts returned by decontamination.")
  }
  retained = rownames(corrected)[rowSums(corrected) > 0]
  if (!length(retained)) stop("Decontamination removed all reads; no ASVs remain.")
  ps_trimmed = phyloseq::prune_samples(sample_ids, ps_temp)
  ps_trimmed = phyloseq::prune_taxa(retained, ps_trimmed)
  output_ids = phyloseq::sample_names(ps_trimmed)
  output_asvs = phyloseq::taxa_names(ps_trimmed)
  output_counts = corrected[output_asvs, output_ids, drop = FALSE]
  orientation = phyloseq::taxa_are_rows(ps_trimmed)
  phyloseq::otu_table(ps_trimmed) = phyloseq::otu_table(
    if (orientation) output_counts else t(output_counts), taxa_are_rows = orientation)
  stopifnot(setequal(output_ids, sample_ids), !length(intersect(output_ids, control_ids)))

  ntaxa_before = sum(rowSums(counts[, sample_ids, drop = FALSE]) > 0)
  reads_before = sum(counts[, sample_ids, drop = FALSE])
  reads_after = sum(corrected)
  cat("\nContamination removal outcome using ", method,
      "\nNumber of ASVs totally removed: ", ntaxa_before - length(retained),
      "\nPercent of ASVs removed: ", round(100 * (1 - length(retained) / ntaxa_before), 2), " %",
      "\nTotal number of reads removed: ", reads_before - reads_after,
      "\nPercent of reads removed: ", round(100 * (1 - reads_after / reads_before), 2), " %\n", sep = "")
  ps_trimmed
}
