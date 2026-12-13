# Preserve full FASTA records (including multiline sequences and header text),
# reading in chunks so fallback routing does not require all sequences in memory.
.biohelper_write_fallback_queries <- function(source, ids, destination) {
  dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
  temporary <- tempfile(".fallback_queries_", tmpdir = dirname(destination))
  on.exit(unlink(temporary))
  write_subset <- function() {
    input <- file(source, "r")
    on.exit(close(input))
    output <- file(temporary, "w")
    on.exit(close(output), add = TRUE)
    keep <- FALSE
    found <- character()
    repeat {
      lines <- readLines(input, n = 50000L, warn = FALSE)
      if (!length(lines)) break
      headers <- which(startsWith(lines, ">"))
      if (!length(headers)) {
        selected <- rep(keep, length(lines))
      } else {
        names <- sub("[[:space:]].*$", "", substring(lines[headers], 2L))
        flags <- names %in% ids
        found <- c(found, names[flags])
        selected <- c(rep(keep, headers[[1L]] - 1L),
          rep(flags, diff(c(headers, length(lines) + 1L))))
        keep <- flags[[length(flags)]]
      }
      if (any(selected)) writeLines(lines[selected], output)
    }
    if (!setequal(found, ids)) stop("Cannot find every fallback query in the input FASTA.", call. = FALSE)
  }
  if (length(ids)) write_subset() else file.create(temporary)
  # Stable content/path fingerprints allow reuse when unrelated input records
  # or megablast settings change but the fallback queries stay identical.
  same <- file.exists(destination) && identical(unname(tools::md5sum(temporary)), unname(tools::md5sum(destination)))
  if (!same) .biohelper_atomic_publish(temporary, destination, overwrite = TRUE)
  destination
}
