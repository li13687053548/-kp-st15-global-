# Pathogenwatch iuc carriage sampling pilot

Uses Python >=3.6 standard library only. No sequences or local input data required.

The script enumerates public K. pneumoniae (taxonomy 573) search records with platform QC=true, screens exact numeric ST, canonical collection date and country, then selects 500 eligible UUIDs in deterministic outcome-blind random order. It obtains current public details/reports, verifies QC/species/ST, and audits reported Aerobactin/iuc detection. This is a descriptive pilot, not a complete iuc census or causal analysis.

Run from the existing repository on the server:

```bash
git pull --ff-only origin main
python3 iuc_sampling/pw_iuc_sampling.py --self-check
mkdir -p iuc_sampling/logs
nohup python3 -u iuc_sampling/pw_iuc_sampling.py --run-id pw_iuc_pilot_v1 --pilot-size 500 --deliverables --git-publish > iuc_sampling/logs/pw_iuc_pilot_v1.log 2>&1 < /dev/null &
```

For an HPC compute node, run the same Python command in the site's normal scheduler job; outbound HTTPS access is required. Existing GitHub authentication and git author configuration are needed for publication. Use an otherwise clean index: the script refuses publication if unrelated files are staged. It never force-pushes or pulls during publication. If a push is rejected, results and the local commit remain available; resolve the Git branch normally. Analysis does not depend on a successful push.

`--deliverables` adds figures (PNG/PDF/SVG), an evidence-grounded English writing draft (Abstract/Results/Methods/Discussion/legends), a Chinese findings note and an HTML integrated report before the Git publication step. This flag requires a Matplotlib version compatible with the chosen Python; it checks that dependency before downloading. The collection/statistics-only mode uses the standard library. For an already completed run, execute `python3 iuc_sampling/build_deliverables.py --results iuc_sampling/results/pw_iuc_pilot_v1` without repeating retrieval. Actual-data figures still require visual review; generated prose is a descriptive pilot draft, not a submission-ready full article.

Outputs under `iuc_sampling/results/pw_iuc_pilot_v1/`:

- `metadata_screen.tsv`: complete retrieved search UUID screen, exclusion reasons.
- `selection_manifest.json`: seed and preselected pilot UUIDs.
- `pilot_records.tsv`: public accessions, included/excluded flags, reported call, missing/error reasons.
- `descriptive_comparison.tsv`: ST/year/country/BioProject group counts and detected fractions among classifiable pilot records.
- `BioProject_ST_support.tsv`: mixed status strata and shared year/country/source cells.
- `run_manifest.json`: time, script hash, pagination coverage, counts, errors and limits.
- `REPORT.md`: compact English result interpretation and limitations.

Raw caches and logs are gitignored; the optional publication step stages only this run's result directory. Public accession-level tables are included for auditing. No account tokens or credentials are written by the script. Two workers, at most two new requests/second; transient failures retry at most three times. The same run-id reuses caches for resume. Use a new run-id for a fresh dated snapshot; do not mix cache dates silently.

Partial/truncated/unknown-lineage iuc detections are reported detected, not functionally intact. An explicit Aerobactin row with dashes in both Lineage and ST columns is reported not detected. Missing/unrecognized results are indeterminate. Hospitals/patients are not matched, country is not a hospital proxy, and platform projects are not NCBI BioProjects. No p-values are produced before these sampling/dependence issues are resolved. Selection is uniform over platform UUIDs; within-pilot BioSample deduplication is performed, but whole-database BioSample or patient deduplication is not certified.
