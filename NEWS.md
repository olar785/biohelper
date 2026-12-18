# biohelper 0.26.3

* Fixed a results-changing control-order error in `ps_decon(method = "microDecon")`.
  Controls are now selected by role/ID and explicitly placed before samples.
  Labels such as `sequencing blank`, `control sample` and `unspiked sediment
  control` can no longer cause biological samples to be supplied as blanks.
* Default role matching uses exactly `sample`, ignoring case and surrounding
  whitespace. Every other non-empty label remains a control for compatibility;
  missing/empty roles now fail clearly. New `control_samples` explicitly selects
  negative-control IDs for any method, independently of metadata wording.
* Sample group sizes and matrix columns now derive from the same eligible,
  ordered sample IDs. Missing sample groups and loss of all eligible controls
  or samples fail clearly. Grouping does not fit separate contamination profiles.
* Original metadata labels, taxonomy, reference sequences, tree and OTU-table
  orientation are preserved. Internal column aliases prevent name collisions;
  the original library and ASV IDs are restored and checked after microDecon.
* Re-run microDecon analyses made with affected earlier code when any control
  label sorted after `sample`; the earlier result could exclude samples and
  remove their real sequences as contamination. Alphabetically earlier control
  labels alone did not trigger that ordering error.

# biohelper 0.26.2

* Fixed `ps_decon(method = "max_v")` recycling the full control-maximum vector
  over the smaller table of control-associated ASVs. Maxima now retain their ASV
  names and are explicitly matched and checked against the columns being
  corrected. Each ASV's maximum raw count across controls is subtracted from
  that ASV in each sample, with negative results floored at zero; ASVs absent
  from controls retain their counts.
* The `max_v` correction preserves OTU-table orientation and ASV order so counts
  remain aligned with metadata, taxonomy, reference sequences and tree tips.
  Control selection, sample filtering, the public interface and other methods
  are unchanged. Regression tests cover partial control overlap, multiple
  controls, shuffled IDs, both orientations, zero flooring and attached data.

# biohelper 0.26.1

- `lcaPident()` now defaults to `blastn_taxo_assignment.csv` for every input
  combination and assignment mode, matching the wrapper. Explicit custom
  output paths are preserved. Examples use the stable default filename.
- Clarified that `blastn_taxo_assignment()` keeps its fixed final filename
  across all search methods and assignment modes.

# biohelper 0.26.0

## BLAST assignment modes and diagnostics

- `conservative_taxonomy` now uses eight ranks (domain through species), omitting
  the redundant legacy superkingdom slot. Assignments and comparison flags are
  unchanged; the legacy packed `taxonomy` column retains its nine-slot format.

- Coverage filtering now uses individual-alignment `qcovhsp`, not combined
  reference `qcovs`. Main alignment statistics are selected from rank-eligible
  candidates consistent with the assigned lineage. Conservative reporting uses
  lowest E-value; sensitive reporting uses its eligible bit-score-first
  candidate. Source labels are recovered from raw alignments after pooling.
- Compact rank tables include both coverage measures and omit duplicate best_*
  alignment fields and per-row assignment_mode. conservative_taxonomy is kept
  with an adjacent logical differs_from_conservative flag comparing assigned
  ranks before extra kingdom filling. Mode and comparison also remain in provenance. Legacy packed output
  retains compatibility fields. Taxonomy/consensus checkpoints rebuild while
  reusable raw searches remain unchanged.

- `lcaPident()` now accepts `megablast_file` and/or `blastn_file` directly.
  Two supplied searches are pooled before filtering and assignment, producing
  one compact 33-column CSV with separate ranks, search source and diagnostics, as in
  the workflow wrapper. Existing `blast_file` calls keep their legacy layout.
  Input fingerprints and pooling are recorded in provenance. No searches or
  extra kingdom filling are performed.

- Renamed the agreement decision from `lca` to `lca_agreement` and the output
  count `qualifying_hits` to `retained_hits`, including standalone `lcaPident()`.
  Removed `support_method` from new BLAST outputs. `assignment_method` now records
  only the representative alignment's search source (`megablast`/`blastn`, or NA);
  it never contains `consensus`. Updated help distinguishes retained records from
  identity-qualified candidate taxa. Old processed files rebuild from cached raw
  hits; legacy final-only tables migrate their available source and diagnostics.
- Added `assignment_mode = "conservative"` (default) and opt-in `"sensitive"`
  to `blastn_taxo_assignment()` and `lcaPident()`. Conservative retains current
  assignment rules. Sensitive uses per-hit rank identity thresholds and resolves
  only the first conflicting rank when bitscore-then-identity and
  identity-then-bitscore rankings select the same unique taxon. Different
  unique winners retain LCA with `assignment_rule = "metric_conflict"`;
  different taxa tied on the best scoring pair in either ranking retain LCA.
  For metric conflicts, alternative diagnostics identify the identity-first
  winner and best diagnostics identify the bitscore-first winner. Existing
  output columns and conservative assignments are preserved. Sensitive processed
  tables without checkpoint metadata rebuild from raw hits to ensure the current
  ranking policy is applied; compatible raw searches remain reusable.
  Coverage remains an eligibility filter and diagnostic; it cannot break ties.
  Sensitive mode requires `pident = "before"` and rejects `"after"`/`"no"`.
  The original broader LCA prevents cascading assignments to finer ranks;
  genuinely tied taxa remain unresolved. Explicit both-search decisions use
  pooled raw evidence in BOTH modes. Existing identity thresholds are unchanged.
- Added default `method = "fallback"`: megablast searches all queries and blastn
  searches only queries with zero raw megablast hits. Coverage/identity/name
  filtering, unresolved TaxIDs and ambiguous ranks do not trigger fallback.
  Empty fallback scopes skip the blastn executable. Search-scope checkpoints,
  selected FASTA records and strategy provenance support safe resumption.
- `method = "both"` pools raw hits before conservative and sensitive assignment,
  replacing the historical merge of separately truncated taxonomic summaries.
  The final conservative comparison uses that same pooled evidence.
- Default BLAST searches now request 20 references rather than 5; custom option
  strings remain supported. More returned evidence can change conservative LCA.
- Processed tables and final CSVs retain the conservative taxonomy and comparison
  flag, assignment rule, assessed rank, best taxon, strongest different-taxon
  alignment, identity/bit-score gaps, retained-hit and candidate-taxon counts.
  Final outputs retain representative bit score, subject and TaxIDs; assignment
  mode is recorded in provenance. Processed tables retain full diagnostics.
  Normalisation preserves these fields separately from taxonomy names.
- Mode/implementation changes invalidate taxonomy and consensus checkpoints while
  retaining compatible raw searches. Old processed tables lacking diagnostics
  are recalculated. Sensitive mode requires hit evidence for legacy final-only
  results. Updated help and README document ranking, ties, pooled evidence,
  diagnostics, threshold semantics and search-limit changes.

# biohelper 0.25.0

## Taxonomy normalisation

- `addExtra = TRUE` now restricts the custom Archaeplastida grouping to
  red algae, glaucophytes, rhodelphids and Picozoa. Haptista, Cryptista and
  Chrysophyceae belong to the existing broad `Protozoa` category instead.
  Added coverage includes Metamonada, CRuMs, malawimonads, Nebulidia and Meteora.
  Descendant matching now uses all available standard ranks from phylum through
  species, including family and genus, so sparsely classified records can match.
  Existing kingdoms, feature IDs, row order and other columns are preserved.
  Help documents the custom labels, exact starting groups and database dependence.
- `taxo_merge()` accepts ASV IDs in explicit row names or recognised feature-ID
  columns in any position, while preserving the legacy first-column convention
  for custom/CSV headers. Generic `id` columns are not automatically selected
  or compared against ASV IDs. Optional `id_cols` choices resolve unclear cases
  by input name or position. All input IDs are checked before lookup or BLAST;
  conflicting duplicates produce a clear error naming the input.
- Initial multi-ID name lookup warnings are handled internally. Ambiguity
  warnings describe conflicts remaining after lineage matching and optional
  BLAST, including unassigned cases with no distinguishing broader name.
  Unrelated lookup warnings and errors remain visible.
- BLAST ambiguity checking now defaults to `fallback = "lca"`; use an explicit
  `fallback = "first"` for the previous fallback behaviour. Name-only ambiguity
  defaults are unchanged.
- Progress omits repeated per-round name lookup messages. Local BLAST heartbeats
  show elapsed minutes every five minutes by default (`progress_seconds = 300`).
  Both help pages and the README include complete local BLAST examples.
- `taxo_merge()` plans all NCBI name matches before running one pooled BLAST
  batch for the uncached distinct sequences selected across all input tables.
  FASTA reading and hit ancestry lookup are shared. `refresh = TRUE` also
  deduplicates across inputs, and feature subsets may span different input IDs.
- Both normalisation entry points group repeated ordered taxonomy profiles,
  reuse name/lineage matching, and keep separate evidence for distinct DNA.
  BLAST hit screening and merging avoid repeated full-table scans.
- `blast_options` adds `verbose = TRUE` and `progress_seconds = 300`, showing
  cache/search counts, active settings, elapsed-time updates and fallback stages.
  Local searches use processx for progress and cleanup on interruption; numerical
  screening settings, task and one-thread default are unchanged.
- `taxo_merge()` now accepts `ambiguity`, `sequences`, `db`, `blastapp_path`,
  and `blast_options`, forwarding them to each input's normalisation before
  merging. Local BLAST checking with an LCA fallback can be enabled directly
  in the merge call. Reports for non-default ambiguity strategies are retained
  in the `normalisation` attribute without adding taxonomy columns. The existing
  `spnc` argument is now forwarded as supplied. Calls with no assigned ranks
  return an empty table instead of failing during merging.
- `taxo_normalisation()` searches ordered names from right to left across any
  number of taxonomic columns. Input labels do not impose NCBI ranks.
- Conflicting names are matched against full ordered NCBI lineages. Ambiguity
  options are `first`, `lca`, `unassigned`, and `blast_check`.
- Optional sequence checking uses `blast_options`; local BLAST is the default.
  `db` and `blastapp_path` follow `blastn_taxo_assignment()` conventions. Missing
  sequence IDs automatically use the selected fallback.
- Default output remains a taxonomy table or phyloseq object. Reports are
  available through attributes or the explicit `return_details = TRUE` list.
  Alignment/provenance columns are preserved separately from taxonomy names.
- `spnc = TRUE` explicitly joins the final two taxonomic columns, independently
  of their labels.

## BLAST/LCA assignment

- `blastn_taxo_assignment()` adds `addExtra = TRUE`, applying the shared extra
  kingdom groups after consensus. FALSE retains the direct BLAST/LCA kingdoms.
  Returned results and the final CSV use the same setting. Both taxonomy
  database schemas are supported with read-only lookups. Changing the option
  refreshes only the final table, including final-only legacy results, while
  completed BLAST searches and LCA tables are reused.
- `blastn_taxo_assignment()` adds `resume = TRUE` and `overwrite = FALSE`, with
  independent validated checkpoints for both searches, both LCA tables and
  consensus. Completed searches survive downstream failures and threshold changes.
- Superseded results are archived by default. An explicit fresh run uses
  `resume = FALSE, overwrite = TRUE`. Older files can be structurally adopted
  with explicit provenance uncertainties.
- Taxonomy updates run once per invocation and use a staged HTTPS download and
  validated compact biohelper cache. Existing shared taxizedb databases are not
  replaced. Optional `taxonomy_db` accepts existing taxizedb/taxonomizr SQLite
  databases. `update = FALSE` never downloads taxonomy.
- Representative hits are selected deterministically by E-value, bitscore,
  identity, coverage and subject ID. Consensus keeps statistics from one hit.
- LCA conflicts are now checked broad-to-narrow. Additional TaxIDs attached to a
  reference are no longer discarded, and unresolved or identity-masked
  representatives do not suppress known lineage evidence. These bug fixes can
  change assignments; the existing numeric identity/coverage thresholds are retained.
- The final genuine CSV is `blastn_taxo_assignment.csv`; the old misspelled
  filename is recognised during resumption. Every FASTA query is retained.
- Five fields follow `species`: `pident`, `qcovs`, `evalue`, `assignment_method`,
  and `support_method`. Select rank columns by name rather than assuming nine
  total columns. The wrapper now returns its documented dataframe, rather than
  the previous accidental `NULL`.
- `lcaPident()` retains its original column aliases and adds consistent numeric
  alignment fields and a representative subject identifier. Both assignment
  functions record database/software/parameter provenance and validate inputs.

## Other corrections

- Installation resolves `phyloseq` through the normal Bioconductor repositories
  rather than a redundant `bioc::` Git remote. This avoids the release-version
  parsing failure in remotes while retaining `phyloseq` as a required dependency.
- `taxo_bar_plot()` preserves supplied `n_rank1` values and uses `n_rank2` to
  control lower-rank taxa per group.
- `taxo_merge()` returns lowercase taxonomy rank columns by default.

## Validation

- The complete test suite passed 2,280 assertions with no failures, warnings or skips.
- Real local BLAST checks used three supplied ASVs and a small authentic NCBI
  reference set. Separate R sessions verified checkpoint reuse and LCA-only
  recalculation after threshold changes. These are software checks, not exhaustive
  biological validation or species-identification guarantees.
