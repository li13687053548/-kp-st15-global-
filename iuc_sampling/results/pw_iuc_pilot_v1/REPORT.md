# Pathogenwatch iuc carriage metadata pilot

Query: K. pneumoniae taxonomy 573, platform QC=true; exact numeric ST, canonical reported collection date and country required.
Started UTC: 2026-12-09T08:54:34.143329+00:00
Search UUIDs: 144574; metadata-eligible UUIDs: 113154.
Census count consistent: True (live database is not an immutable snapshot).
Outcome-blind pilot selected: 500; analyzed after verification/dedup: 500.
Reported detected: 67; reported not detected: 432; indeterminate: 1.
Request errors: 1; excluded pilot records: 0.
Mixed BioProject x ST groups: 12; with shared year/country cells: 7; with shared year/country/source cells: 0.

## Interpretation limits
Descriptive pilot, not all eligible records assayed; report dashes are reported not-detected, not experimentally confirmed absence; no causal effects or population prevalence; dates/locations are platform-reported, hospitals unverified; partial loci count detected.
No inferential p-values: clinical sampling, repeated patients, clonal dependence and study selection are not resolved.
An empty/missing report is indeterminate, never a negative. Selection is not replenished after failures.
Missing BioProject is retained as unresolved in descriptive comparisons and excluded from verified project strata.
Platform projects such as Always-on are not BioProjects. A shared year/country is not a shared hospital or specimen.
Selection is uniform over eligible platform UUIDs, not over patients or BioSamples; whole-database BioSample deduplication is unverified.
See metadata_screen.tsv, pilot_records.tsv, descriptive_comparison.tsv, BioProject_ST_support.tsv and run_manifest.json.
