# Global Clonal Background and Dissemination of *Klebsiella pneumoniae* ST15

对标 *Nature Communications* 2026 (`PMC12887077`, Li et al., CG23-KL57) 研究框架，基于 Pathogenwatch 锁定并严格质控的 **1,031 株高质量全球 *K. pneumoniae* ST15**（55 国、1980–2023、按 BioSample 100% 去重、国家+采样年份+严格标本来源三项齐全且 QUAST QC 通过）开展克隆背景、重组演化、泛基因组、毒力/耐药质粒与全球传播解析。

## 目录结构（仅提交代码与轻量汇总，大文件全部 `.gitignore`）
- `cohort/st15_locked_1031_qc_pass.tsv`：锁定 1,031 株高质量 ST15 元数据主表
- `cohort/ncbi_862_accessions.txt` / `ncbi_862_map.tsv`：862 株 NCBI `GCA_`/`GCF_` 组装清单（含 20 株 Complete Genome）
- `cohort/missing_169_biosamples.tsv`：其余 169 株 ENA/SRA 原始读段清单（后续可选补齐）
- `envs/kp_st15_core.yml`：Step 2 核心分析环境（`ncbi-datasets-cli`, `kleborate`, `abricate`, `snippy`, `gubbins`, `iqtree`, `plink`, `mummer4`）
- `envs/kp_st15_pangenome.yml`：Step 3 泛基因组独立环境（`prokka`, `panaroo`）
- `scripts/`：各阶段一键执行脚本与汇总解析脚本
- `results/summary/`：**唯一需要 `git push` 回仓库的轻量统计结果（TSV / JSON / Newick 树）**

## Linux 服务器一键运行（Step 2）

```bash
# 1. 拉取仓库
git clone https://github.com/li13687053548/-kp-st15-global-.git
cd -kp-st15-global-

# 2. 创建 conda/mamba 环境（推荐 mamba，速度快）
mamba env create -f envs/kp_st15_core.yml
conda activate kp_st15_core

# 3. 建议在 tmux/screen 里后台一键运行 Step 2（将 THREADS 改为你服务器可用核数）
THREADS=32 bash scripts/run_step2_all.sh

# 4. 跑完后只把轻量汇总表推回 GitHub（.gitignore 已自动排除所有大文件）
git add results/summary/
git commit -m "Add Step 2 summary outputs"
git push
```
