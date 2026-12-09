# Option C1 Dual-Path Public *Klebsiella pneumoniae* `iuc` Study

One-stop, resumable, outcome-blind HPC pipeline (`Python >= 3.6`, zero external dependencies required for data + statistics; optional `matplotlib` for figures).

## Cohort Definition (100% Outcome-Blind)
- **Layer A (Path A)**: 18 Tier-1 multi-year, source-rich public BioProjects (`n >= 200` unique BioSamples, span `>= 4` years, `>= 2` periods with `>= 20`, `>= 5` STs, ENA valid `isolation_source >= 50%`), stratified by verified sampling frame (`General_Clinical_Invasive`, `AMR_CRE_Surveillance`, `Umbrella_HAI_PRJNA288601`, `Outbreak_Triggered_CRKP`, `Veterinary_Surveillance`).
- **Layer B (Path B)**: Full deduplicated global census of the four dominant hospital clones (`ST258`, `ST11`, `ST147`, `ST307`).
- **Union (Option C1)**: **35,188** deduplicated unique BioSamples (zero FASTA downloads; ~3.9–4.9 hours at `2.0–2.5 req/s`).

## Quick Start on HPC
```bash
cd /home/cbi/projects/20260930_liping_trial/kp-st15-global
env -u GIT_ASKPASS -u VSCODE_GIT_ASKPASS_MAIN -u VSCODE_GIT_IPC_HANDLE git pull --ff-only origin main
python3 iuc_sampling/c1_dualpath/run_c1_pipeline.py --self-check
mkdir -p iuc_sampling/logs
nohup python3 -u iuc_sampling/c1_dualpath/run_c1_pipeline.py \
  --run-id c1_dualpath_v1 \
  --rate 2.5 \
  --workers 4 \
  --git-publish \
  > iuc_sampling/logs/c1_dualpath_v1.log 2>&1 < /dev/null &
```

## Resumability & Privacy Guard
- Raw Pathogenwatch report calls are cached in a single local SQLite file (`iuc_sampling/cache/<run_id>/report_cache.sqlite`), which is gitignored. Restarting the exact same command resumes seamlessly from the last completed batch.
- Only **aggregate tables, statistical models, figures, and manuscript drafts** in `iuc_sampling/results/<run_id>/` are staged and pushed to GitHub. No accession-level `iuc` tables, `iuc` subtypes, virulence combinations, or functional predictions are published.
