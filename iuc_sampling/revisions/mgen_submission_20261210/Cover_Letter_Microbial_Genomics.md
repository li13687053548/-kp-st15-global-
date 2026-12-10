# Cover Letter — *Microbial Genomics*

10 December 2026

Dear Editors of *Microbial Genomics*,

We are pleased to submit our Research Article, **"Sensitivity of reported aerobactin (*iuc*) locus detection trends in public *Klebsiella pneumoniae* genomes to BioProject composition, clonal turnover, and temporal common support,"** for consideration in *Microbial Genomics*.

Public genomic surveillance repositories such as Pathogenwatch and the European Nucleotide Archive (ENA/INSDC) are increasingly queried to evaluate global temporal trends in *K. pneumoniae* virulence markers, particularly the aerobactin synthesis locus (*iuc*) following international alerts on carbapenem-resistant hypervirulent *K. pneumoniae*. However, because public archives aggregate convenience-sampled cohorts with heterogeneous inclusion protocols, overlapping curation streams, and evolving multi-laboratory umbrella repositories, unadjusted repository proportions cannot be equated with population prevalence.

In this outcome-blind, aggregate-level methodological audit of 144,574 quality-controlled Pathogenwatch *K. pneumoniae* records (75,810 deduplicated BioSamples; 35,188 records in our dual-layer Option C1 cohort, alongside 9 external descriptive benchmark cohorts in Option C2), we demonstrate four methodological findings directly relevant to *Microbial Genomics* readers:

1. **Deduplication and metadata hygiene materially alter denominators:** BioSample deduplication removed 37,344 duplicate platform UUIDs (33.0%) and uncovered 570 discordant BioSamples, while separating standardized anatomical/non-human specimen labels (55.2%) from raw non-placeholder `isolation_source` text (70.7%) prevents host-only or veterinary records from contaminating clinical comparisons.
2. **Same-support stratification and umbrella-project leverage:** Unadjusted post-2022 versus pre-2019 comparisons yielded OR 8.99 (ARD +29.9 percentage points; *n* = 26,961), whereas within-BioProject-by-ST stratification narrowed support to *n* = 8,877 (MH OR 7.23, Sato MH ARD +9.8 pp), with one multi-state umbrella repository (`PRJNA288601`) contributing 82.0% of supported records and 77.3% of MH weight (*G*_eff = 1.66).
3. **Imprecision rather than proof of null after excluding the umbrella repository:** Excluding `PRJNA288601` left *n* = 1,596 across 22 BioProjects (*G*_eff = 8.38; MH OR 1.45 [95% CI 0.79–2.67]; MH ARD +1.9 pp [95% CI −1.2 to +4.9 pp]; *p*_CMH = 0.209), neither confirming a broad cross-project surge nor excluding a modest increase, whereas 2019–2021 versus ≤2018 retained broader non-umbrella support (*n* = 6,068 across 73 BioProjects; *G*_eff = 20.58; MH OR 1.79 [95% CI 1.39–2.31]).
4. **Practical reporting safeguards for public genomic archives:** We pair sparse-data-consistent Sato (1989) variance estimation, same-support baselines, effective cluster counts (*G*_eff), leave-one-BioProject-out diagnostics, annual trajectory inspection (revealing a 2024 peak at 48.4% followed by a 2025 drop to 24.0%), and period-specific external benchmark references into a reproducible audit framework.

All aggregate summary tables, statistical scripts, and figure-rendering code are openly available in our public GitHub repository (`https://github.com/li13687053548/-kp-st15-global-`, under `iuc_sampling/`), in full alignment with *Microbial Genomics*' Open Data policy. No isolate-level *iuc* tables, subtype calls, or functional risk rankings are published.

We confirm that this manuscript is original, has not been published previously, and is not under consideration elsewhere. All authors have approved the manuscript and declare no competing interests. We thank you for your time and consideration.

Sincerely,

**Tianxin Xiang** (ORCID: 0009-0007-2638-5518; ndyfy02258@ncu.edu.cn)
Jiangxi Medical Center for Critical Public Health Events, The First Affiliated Hospital of Nanchang University, Nanchang 330052, Jiangxi, China

**Yanghua Xiao** (xiaoyanghua07@163.com)
Department of Respiratory and Critical Care Medicine, The First Affiliated Hospital, Jiangxi Medical College, Nanchang University, Nanchang 330006, Jiangxi, China

On behalf of all co-authors
