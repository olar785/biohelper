<a rel="license" href="http://creativecommons.org/licenses/by/4.0/"><img alt="Creative Commons License" style="border-width:0" src="https://i.creativecommons.org/l/by/4.0/88x31.png" /></a><br />This work is licensed under a <a rel="license" href="http://creativecommons.org/licenses/by/4.0/">Creative Commons Attribution 4.0 International License</a>.

Helper functions for various bioinformatics, data visualisation and analysis operations, including taxonomic normalisation, ASV decontamination, barplot of taxonomic composition, etc.

Version `0.26.1` includes conservative and sensitive BLAST assignment modes,
megablast-to-blastn fallback searches, pooled search-file inputs and assignment
diagnostics. Both entry points use `blastn_taxo_assignment.csv` as the default
final filename. Conservative assignment remains the default. Install it from `main`:

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
remotes::install_github(
  "olar785/biohelper", ref = "main", upgrade = "never",
  repos = BiocManager::repositories()
)
```

Restart R after installation and check `packageVersion("biohelper")`. See
[NEWS.md](NEWS.md) for changes and output compatibility notes.

The development branch remains available for testing:

```r
remotes::install_github("olar785/biohelper", ref = "development", upgrade = "never")
```

## Local BLAST checking during taxonomy merging

`taxo_merge()` first finds the NCBI name candidates in every input, combines the
ASVs selected for checking, and reads the FASTA once. Identical DNA is searched
once across all tables; different DNA keeps its own evidence even when taxonomy
labels match. Cached hits are reused, and all remaining sequences run in one
local BLAST batch. Results are applied to each input before merging.
Inputs can use ASV IDs in row names (such as a SILVA taxonomy matrix/dataframe)
or an explicit column such as `asv`, `feature_id` or `otu`. An ID column can be
anywhere in the table and takes precedence over row names. If neither a named
feature-ID field nor explicit row names are available, the legacy first-column
convention is retained, including custom headers such as `X`. Generic `id`
columns are not automatically treated as ASV identifiers. Default sequential
row numbers are not treated as ASV IDs. Conflicting
duplicate identifiers are rejected before lookup or BLAST; identical duplicate
rows are collapsed.
When row names and a custom first column are both plausible ID sources but
disagree, select explicitly. This also lets you choose a generic `id` column
when it really contains ASV IDs:

```r
# Optional overrides; inputs omitted from this list use automatic detection.
id_choices <- list(silva = NA, legacy = 1L, custom = "my_feature_ids")
# Supply id_cols = id_choices in taxo_merge(). NA selects row names.
```
To use local sequences to distinguish
ambiguous NCBI name matches, with an LCA fallback:

```r
consensus_taxo <- biohelper::taxo_merge(
  df_list = list(silva = taxa_silva, pr2 = taxa_pr2, blast = blastn),
  sqlFile = sqlFile,
  addExtra = addExtra,
  ambiguity = "blast_check",
  sequences = dna,               # named ASV sequences, or a FASTA path
  db = db,                       # formatted BLAST database with TaxIDs
  blastapp_path = blastapp_path,
  blast_options = list(
    remote = FALSE,
    scope = "ambiguous",
    fallback = "lca",            # default when BLAST cannot resolve a name
    cache_dir = "blast_cache",
    nthreads = 4,                 # choose according to available local CPUs
    verbose = TRUE,
    progress_seconds = 300       # default: every five minutes
  )
)
```

`sqlFile` supplies NCBI names and ancestry; `db` supplies reference sequences.
The same sequences are matched by ASV ID to each table. The default remains
one thread unless `nthreads` is supplied. Progress shows matching counts, distinct
ambiguous ASVs (a distinct total across tables), selected ASVs/DNA sequences,
cache reuse, the active task/database/thread count, elapsed time in minutes
every five minutes while BLAST runs, and fallback/merge stages. It does not invent a completion
percentage for BLAST. Set `verbose = FALSE` to suppress progress; warnings remain.
Standalone `taxo_normalisation()` uses the same batching, sequence deduplication
and progress options. Name matching also groups identical ordered profiles and
reuses NCBI name/lineage lookups; individual ASV diagnostics are retained.
Missing ASV sequences or inconclusive evidence
use the configured ambiguity fallback; search execution failures stop the call.
BLAST checking resolves name ambiguity within each input. Disagreements between
inputs still follow the existing merge/majority rules; they do not trigger a
second BLAST search. The returned table contains only feature IDs and taxonomy
ranks. The reports for each input remain available separately:

```r
reports <- attr(consensus_taxo, "normalisation")
reports$pr2$blast$diagnostics  # checking decisions for PR2
reports$pr2$ambiguity         # remaining name ambiguities and fallback decisions
```

These reports describe normalisation of each input, before the final merge.

## Local BLAST checking during standalone normalisation

The same options can be used directly with `taxo_normalisation()`:

```r
normalised_taxo <- biohelper::taxo_normalisation(
  obj = taxa_pr2,
  sqlFile = "/databases/accessionTaxa.sql", # NCBI names and ancestry
  sequences = "uniqueSeqs.fasta",          # ASV IDs must match the taxonomy
  ambiguity = "blast_check",
  db = "/databases/nt",                    # BLAST sequence database prefix
  blastapp_path = "/usr/local/bin/blastn",
  blast_options = list(
    remote = FALSE,
    scope = "ambiguous",
    nthreads = 4,
    cache_dir = "blast_cache"
  )
)
attr(normalised_taxo, "blast_check")$diagnostics
attr(normalised_taxo, "ambiguity")
```

For both functions, omitted BLAST options use LCA as the ambiguity fallback and
show elapsed minutes every five minutes. Set `fallback = "first"` explicitly
for the previous BLAST fallback behaviour, or `fallback = "unassigned"` to clear
remaining ambiguous assignments. The separate name-only `ambiguity = "first"`
default does not run BLAST. `?taxo_merge` and `?taxo_normalisation` include full
local BLAST examples and argument descriptions.

## Restartable BLAST taxonomy assignment

`blastn_taxo_assignment()` independently checkpoints each megablast/blastn search,
each LCA assignment and final merging. Rerunning an interrupted call reuses valid
completed stages. Changing LCA thresholds reuses raw searches; changing one
method's search options invalidates only that method and its downstream results.

```r
arguments <- list(
  blastapp_path = "/tools/blastn", method = "fallback", queries = "ASVs.fasta",
  db = "/databases/nt",                 # formatted BLAST sequence database
  taxonomy_db = "accessionTaxa.sql",    # separate local taxonomy SQLite file
  output_path = "blast_results", nthreads = 4
)
result <- do.call(biohelper::blastn_taxo_assignment, arguments)
# After interruption: same call; completed stages print SKIPPED.
result <- do.call(biohelper::blastn_taxo_assignment, arguments)
# Recalculate taxonomy without repeating searches.
arguments$minSim <- 98
revised <- do.call(biohelper::blastn_taxo_assignment, arguments)
```

`resume = TRUE, overwrite = FALSE` is the default. Superseded files and their
checkpoint provenance are preserved under `.biohelper/archive` after a validated
replacement succeeds. Hard links or renaming avoid copying large files solely
for checkpointing. Archives can grow and are not automatically purged.
`resume = TRUE, overwrite = TRUE` still reuses valid checkpoints, but permits
discarding superseded results. An explicit fresh run uses
`resume = FALSE, overwrite = TRUE`; `FALSE/FALSE` refuses to replace requested
existing results. Output directories have a process lock; dead same-host locks
are recovered, while cross-host/unverifiable locks require confirming the previous
process stopped. Use a different output directory for concurrent analyses.

The final genuine CSV is **`blastn_taxo_assignment.csv`**, containing every query
ASV, sorted by identifier, with no row-name column and NA for missing values:

```text
asv,domain,kingdom,phylum,class,order,family,genus,species,pident,qcovs,evalue,assignment_method,bitscore,sseqid,staxid,...
```

Alignment and diagnostic fields follow `species`. Statistics are numeric, but
`phyloseq::tax_table()` can coerce them to character alongside taxonomy names.
Representative statistics come from **one hit**, ranked by lowest E-value,
highest bitscore, highest identity, highest coverage, then subject ID, with a
canonical final tie-breaker. They are alignment measurements, not LCA confidence.
Processed tables retain the selected subject, bitscore and TaxIDs, plus the
legacy identity/coverage aliases. `taxo_normalisation()` preserves the new
metadata and excludes it from its ordered-name search.

`method = "fallback"` is the default. Megablast searches all queries; blastn
searches only queries with **zero raw megablast hits**. Any returned megablast hit
prevents fallback, even if later excluded for coverage, identity, an uninformative
name or an unresolved TaxID. A missing species assignment or ambiguous taxonomy
does not trigger blastn. Each query uses one search's evidence and records the
source in `assignment_method`. If every query has a raw megablast
hit, the blastn executable is skipped and a completed empty stage is recorded.

Explicit `method = "megablast"` or `"blastn"` searches all queries with that task.
`method = "both"` searches all queries with both tasks and **pools raw hits before
assignment in both modes**. Conservative returns pooled LCA; sensitive can resolve
its first conflict using the original pooled broader-rank guard. This replaces
merging separate taxonomic summaries, which could hide a conflict truncated within
one search. `assignment_method` is always `megablast` or `blastn` for the
representative alignment, or NA when its source is unavailable. The decision type
is recorded separately in `assignment_rule`.
ASVs without qualifying hits retain missing taxonomy/statistics.

Small RDS records under `.biohelper/stages`, per-search logs and
`blastn_taxo_assignment_provenance.rds` record file hashes, parameters, versions,
reference identity, stage completion, hit/query counts, unresolved TaxIDs and
assignment summaries. `search_strategy` records the selected search method,
fallback trigger, fallback query IDs and searched-query counts. Fallback FASTA
records are retained under `.biohelper/fallback_queries.fasta`; the checkpoint
uses that file's contents and the restricted search scope. Changing taxonomy
thresholds or assignment mode reuses searches. Switching fallback/both preserves
the full-query megablast stage and recalculates blastn for the changed scope. Sequence database identity uses available file names,
sizes and modification times rather than hashing an entire large database.
After replacing a reference without changing its recorded identity, use a new
database prefix or an explicit fresh run.

Legacy raw files without metadata require structural/query-ID validation and
are adopted with an explicit warning that their original parameters/reference
versions are unknown. Empty raw files without completion metadata are rerun;
completed empty stages with metadata are reusable. Old processed files without
new statistics are recalculated from reusable raw hits. The misspelled
`blastn_taxo_assingment.csv` is detected and preserved. A final-only legacy
analysis can be migrated without searches using an explicit non-fallback
conservative call, but unavailable statistics/provenance remain NA and are marked unverified. Name-based rank selection remains compatible;
code assuming a fixed number of output columns must select the required names.
The wrapper now returns its documented data.frame; previously it inadvertently
returned NULL.

## Conservative and sensitive BLAST assignment

`assignment_mode = "conservative"` is the default in `blastn_taxo_assignment()`
and `lcaPident()`. It retains the existing LCA rules. With more returned hits,
additional conflicting taxa may reduce resolution even in conservative mode.

```r
arguments$assignment_mode <- "sensitive"
sensitive <- do.call(biohelper::blastn_taxo_assignment, arguments)
```

Sensitive mode always applies the existing per-hit rank identity thresholds and
coverage filter. Among named qualifying hits, it compares **bit score then
identity** with **identity then bit score**, both descending. It assigns only
when both rankings select the **same unique taxon**. A tie in one metric can be
resolved by the other. Different unique winners retain LCA as `metric_conflict`;
a best scoring pair shared by different taxa in either ranking retains LCA as
`tied`. Compare taxa, not accessions; different references of the same taxon can
lead the rankings. Different ordering among weaker competitors does not block
an agreed winner. Coverage does not break taxonomic ties. Sensitive mode can
resolve the **first conflicting rank**, provided the original evidence has no
known conflict at broader ranks.
Different species within one genus can yield a best-hit species. Different genera
within one family can yield a best-hit genus, but species remains missing. The
best-hit choice cannot replace the original broader LCA check. Missing broader
names remain missing. Different taxa tied on both ranking measurements
remain unresolved, including multiple TaxIDs attached to a single reference.
Sensitive mode requires `pident = "before"`; `"after"` and `"no"` raise an error.
The workflow wrapper already defaults to `"before"`. For standalone `lcaPident()`
with sensitive mode, explicitly supply `pident = "before"` because the standalone
conservative default remains `"no"`.

With `method = "both"`, both assignment modes use the same combined raw hits and
LCA. Sensitive mode can resolve the first conflict; it cannot lose resolution
relative to conservative mode with the same `pident = "before"` settings. With
fallback, each query's selected search supplies the evidence for both modes.
The default requests 20 references per query per search. Custom search options
remain supported. Changing mode reuses valid raw searches and recalculates taxonomy.
Fallback routing and sensitive assignments cannot be reconstructed from a legacy
final table without raw hit evidence.

The compact final table has **33 columns**. The main `pident`, `qcovhsp`,
`qcovs`, `evalue`, `bitscore`, `sseqid`, `staxid` and `assignment_method` describe
one eligible alignment at `assessed_rank`, consistent with the assigned lineage.
Conservative mode uses the **lowest E-value among eligible supporting
candidates**, then bit score, identity and individual coverage. This selects
the displayed reference, not the LCA taxonomy. Sensitive mode reports the
bit-score-first eligible candidate associated with its decision. Its main
identity cannot come from an unrelated alignment below the rank threshold.

The coverage filter is now **`qcovhsp >= minCov`**, so coverage and identity apply
to the same alignment segment. `qcovs` is retained as combined coverage against
that reference; it is not used for filtering. Short segments do not become
eligible because other segments against the reference increase `qcovs`.

`best_taxon`, `assessed_rank`, `assignment_rule`, `alternative_*`, score gaps,
`retained_hits` and `candidate_taxa` retain the decision context. Alternatives
are ranked by E-value in conservative mode and by bit score then identity in
sensitive mode. For `metric_conflict`, the alternative is the opposing
identity-first winner. Displayed candidates in ties/metric conflicts are not
assigned winners. The gaps compare the reported alignment with its alternative
and can be negative; they are not confidence probabilities.

`conservative_taxonomy` contains the conservative lineage on the same eligible
hits, with eight semicolon-separated ranks: domain, kingdom, phylum, class,
order, family, genus and species. It omits the legacy superkingdom slot.
Immediately beside it, logical `differs_from_conservative` is `TRUE` when
the assigned ranks differ and `FALSE` when identical, including both unassigned.
The comparison is made before extra kingdom filling; conservative mode is
`FALSE`. An unavailable legacy comparison remains `NA`.

Repeated `best_*` alignment statistics and per-row `assignment_mode` are omitted
from compact rank tables. Mode and baseline also remain in provenance.
Standalone packed output retains compatibility aliases and full diagnostics.
Full field definitions are in `?lcaPident`.

Older processed tables are rebuilt from reusable raw hits after these schema
changes. Legacy final-only conversion uses the former `support_method` to recover
the representative source when possible, maps `qualifying_hits` to `retained_hits`
and `lca` to `lca_agreement`, and leaves unavailable provenance missing.

## Local taxonomy reliability and LCA corrections

`update = FALSE` never downloads. `taxonomy_db` accepts existing taxizedb or
taxonomizr SQLite names/nodes databases. NULL uses biohelper's managed cache if
present, otherwise the existing taxizedb `NCBI.sql`. Missing/inaccessible/corrupt
databases fail early; unresolved TaxIDs remain missing. Lookups batch unique IDs
and shared ancestors through one read-only SQLite connection per LCA call. They
do not query taxonomy online. Concurrent database changes cause a retryable error.

`update = TRUE` performs **one** staged update before assignment, not one per
search method. It uses the [official HTTPS NCBI taxonomy archive](https://support.nlm.nih.gov/kbArticle/?pn=KA-05543),
builds compact names/nodes tables and validates SQLite/name/parent integrity
before publication. Failed transfers/builds preserve the current cache; successful
replacements archive it. Installed taxizedb code and its shared database are
untouched. The compact cache omits taxizedb's large hierarchy table and uses
biohelper's own reader. To update, omit an explicitly selected external database
or choose a new database path; external databases are not replaced in place.

Thresholds remain species 97%, genus 95%, family 87%, order 83%, class 81%,
phylum 79%, kingdom 71%; minCov=80 filters individual qcovhsp. minSim is the species threshold,
not an overall hit-identity filter. `pident="before"` masks each hit before LCA;
`"after"` masks LCA ranks using the representative hit; `"no"` disables identity
masking. Standalone lcaPident defaults to no; the wrapper defaults to before.
Searches now request up to 20 references per query rather than 5. Custom option
strings remain supported. Changing the options reruns the affected searches.
BLAST interprets perc_identity values as percentages, not fractions.

Assignments can change where the old fine-to-broad loop concealed a broader
conflict, a merged hit's additional TaxIDs were discarded, or an unresolved or identity-masked
representative suppressed other known lineage evidence. Conflicts are now
checked broad-to-narrow, all reference TaxIDs participate, and known evidence is
retained. Deterministic representative selection can also change after-mode
masking when E-value ties have different identities. Other threshold methodology
is preserved. `ftbl_file` and `taxonly` remain accepted for compatibility: the
former remains unused, and the latter does not remove required statistics.
Existing raw search results can be processed directly without rerunning BLAST:

```r
pooled <- lcaPident(
  megablast_file = "megablast_output.csv",
  blastn_file = "blastn_output.csv",
  assignment_mode = "sensitive",
  pident = "before",
  taxonomy_db = "accessionTaxa.sql"
)
```

This pools the raw hits before assignment and writes `blastn_taxo_assignment.csv`
in the working directory. The default filename stays the same for every search
combination and assignment mode, matching `blastn_taxo_assignment()`. An explicit
`output_file` can still select a custom path. The compact 33-column table has
separate taxonomy ranks, representative `assignment_method` and diagnostics,
matching the workflow wrapper's layout before extra kingdom filling. Either
named search file can also be used alone. Existing single `blast_file` calls
keep their legacy packed-taxonomy layout; do not combine that argument with
the named search-file arguments. Query IDs absent from both raw files cannot
be recovered without the original query FASTA. The search files are preserved.

See `?blastn_taxo_assignment` and `?lcaPident` for complete details.
