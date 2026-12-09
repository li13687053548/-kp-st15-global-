9 December 2026

**To:**
The Editors
*Nature Communications*

**Re:** Manuscript submission (Article) — *"Genomic dissection of recombination-driven sublineage radiation and global dissemination in Klebsiella pneumoniae ST15"*

Dear Editors,

We are pleased to submit our manuscript entitled **"Genomic dissection of recombination-driven sublineage radiation and global dissemination in *Klebsiella pneumoniae* ST15"** by Ping Li, TianYu Zou, Yin Huang, Jingwen Zhang, Feng Nie, Ying Liu, Wei Dai, Pengxiang Gao, Yanghua Xiao and Tianxin Xiang for consideration as an Article in *Nature Communications*.

*Klebsiella pneumoniae* sequence type 15 (ST15) is a widespread multidrug-resistant (MDR) bacterial clone worldwide. While recent *Nature Communications* studies have examined clonal structure, recombination, and virulence–resistance convergence in other *K. pneumoniae* lineages (for example, Li et al., *Nat. Commun.* **17**, 1451, 2026; Sapre et al., *Nat. Commun.* **17**, 2026), global sublineage architecture, K/O-locus recombination patterns, and virulence-plasmid sequence conservation in ST15 have not yet been systematically integrated across a curated worldwide cohort.

To address this gap, we audited all 6,419 public ST15 genome records indexed in Pathogenwatch, removing 2,205 cross-project BioSample duplicates, incomplete metadata records, and fragmented assemblies to establish a geographically broad public-database cohort of 1,031 quality-controlled genomes spanning 55 countries across five continents (1980–2023). From this cohort, we uniformly analyzed all 862 downloadable NCBI assemblies (including 20 complete genomes and 49 closed circular plasmids). We highlight four main observational findings that may interest the evolutionary genomics, microbiology, and antimicrobial resistance readership of *Nature Communications*:

1. **Sublineage clonal architecture and pan-genome stratification:** Recombination-free phylogenetics, exploratory four-stage linked-haploid fineSTRUCTURE v4.1.1 clustering (`n = 245`, empirical `c = 0.0284` with low-`c` diagnostic warning, 87.3-fold higher within- vs between-sublineage relative co-ancestry, `K = 103` fragmented clusters [`39` singletons], `238/245` [97.1%] isolates in sublineage-pure clusters), and Panaroo pan-genome modeling (`13,917` gene clusters) show a basal, paraphyletic distribution of `ST15-KL24`—retaining the highest sublineage pan-genome openness (γ = 0.153) and enriched BREX-associated gene clusters (`brxA/B/C/L`, 67–68% vs 5.7–15.5% in the other three major clades)—alongside discrete derived clades (`ST15-KL10`/`KL48` strictly monophyletic; `ST15-KL112`/`KL19`/`KL28` near-pure clades).
2. **K/O-locus recombination tracts and regional subclade polarization in `ST15-KL19`:** Derived ST15 sublineages (`F1 = 0.979–1.000`) carry large K/O-locus recombination blocks. Across 865 deduplicated Pathogenwatch `KL19 + OL2α.2` BioSamples (33 non-ST15 STs; 95 assemblies compared across 14 non-ST15 STs plus ST15 controls), three external non-CG15 lineages (`ST1161`, `ST967`, and `ST29`) share a closely related recombinant haplotype (`12–30` SNPs in the 207 kb tract window versus `6.45–6.83` SNPs/kb chromosomal background) within a 100%-supported super-clade, although a near-zero-length basal polytomy precludes determining donor direction. Within `ST15-KL19`, isolates separate into a China-enriched `blaKPC-2` subclade (Clade 1, *n* = 103) and a non-Chinese Japan/Turkey-centered `blaIMP-1`/`blaOXA-48` subclade (Clade 2, *n* = 21; earliest isolate UK 2007).
3. **Reduced `pSGH10` alignment coverage, `rmpA2` truncation, and hybrid closed plasmids in `iuc+` ST15:** Carbapenemase–aerobactin co-occurrence reached 64.2% (43/67) in `ST15-KL10`, while `iro` (0.1%) and `rmpADC` (0.2%) were almost absent across all 862 assemblies and `rmpA2` was frequently truncated. Across 30 sampled `iuc+` assemblies aligned to reference plasmid `pSGH10` (231.6 kb), all 27 `iuc 1` assemblies showed 37.4–60.2% reference coverage (median 51.2%), lacking aligned sequence across the ~20 kb `105–125 kb` region (`fecAR`, `iroBCDN`, `peg-344`, `rmpA/rmpADC`) while retaining `iucABCD-iutA` and `terABCDEW`. Two Norwegian `ST15-KL24` complete genomes (`299–346 kb` closed circular plasmids) directly confirm co-localization of `iuc` and truncated `rmpA2` with acquired resistance genes on `IncHI1B(pNDM-MAR)+IncFIB(Mar)` hybrid megaplasmids.
4. **Transparent assessment of temporal and phylogeographic model sensitivity:** Strictly matched no-`--aln` TreeTime v0.12.1 pairing (`L = 26,942` polymorphic sites, `--covariation --confidence`) between `n = 859` and `n = 857` (excluding two Norwegian basal long-branch isolates) yielded consistent best-F1 clade tMRCAs with 95% confidence intervals (Δ ≤ 0.08 yr; 1988.7–2000.7), while weak global root-to-tip signal ($R^2 = 0.12$) and SNP-only branch lengths without `+ASC` still motivate framing absolute dates as exploratory. TreeTime mugration reconstructed 149 intercontinental state transitions on the matched no-`--aln` `n = 859` tree (Asia 54.4% [81/149], Europe 32.2% [48/149]) versus 156 on the earlier alignment-based tree (Asia 64.1%, Europe 23.7%), and archived 20-replicate subsampling sensitivity runs on the earlier Step 5b `n = 857` dated tree revealed substantial design dependence (three-major-continent `n = 150`: Europe 44.9% ± 18.8%, Asia 40.0% ± 19.8%; four-continent `n = 35`: Europe 58.9% ± 22.9%, Asia 18.2% ± 13.6%), underscoring the importance of reporting tree-scaling provenance and sampling sensitivity alongside raw phylogeographic counts.

All processed data tables (`Supplementary_Data_1.xlsx`, 10 sheets) and analysis scripts are openly available in the project GitHub repository.

We confirm that this manuscript is original, has not been published previously, and is not under consideration for publication elsewhere. [Author confirmation required prior to portal upload: confirm Wei Dai's CRediT role, Yanghua Xiao's corresponding email, and independent final manuscript approval and competing-interests confirmation by all ten authors.]

### Suggested Referees

*(Verified institutional contact emails to be entered directly in the online submission portal.)*

1. **Prof. Kathryn E. Holt** — London School of Hygiene & Tropical Medicine, UK / Monash University, Australia. *Rationale:* Leader in *Klebsiella pneumoniae* population genomics, K/O-locus recombination, and global AMR surveillance.
2. **Dr. Kelly L. Wyres** — Department of Infectious Diseases, Monash University, Australia. *Rationale:* Authority on *K. pneumoniae* high-risk clonal evolution, Kaptive/Kleborate frameworks, and horizontal gene transfer dynamics.
3. **Dr. Sylvain Brisse** — Institut Pasteur, Paris, France. *Rationale:* Founder of the *K. pneumoniae* Pasteur MLST/cgMLST nomenclature and expert on global clonal group phylogenetics and sublineage dissemination.
4. **Dr. Sophia David** — Centre for Genomic Pathogen Surveillance, University of Oxford, UK. *Rationale:* Expert on carbapenem-resistant *K. pneumoniae* phylogeography, Pathogenwatch global surveillance, and nosocomial spread.

Thank you very much for your time and consideration. We look forward to your editorial decision.

Sincerely,

**Tianxin Xiang, PhD (Corresponding Author) & Yanghua Xiao, PhD (Co-Corresponding Author)**
Jiangxi Medical Center for Critical Public Health Events & Department of Respiratory and Critical Care Medicine
The First Affiliated Hospital, Jiangxi Medical College, Nanchang University, Nanchang 330006 / 330052, Jiangxi, China
Emails: ndyfy02258@ncu.edu.cn (T. Xiang; ORCID: 0009-0007-2638-5518); [email pending author confirmation] (Y. Xiao)
