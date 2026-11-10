# FM_2026: automated GWAS fine-mapping with SuSiE

## Purpose

A genome-wide association study (GWAS) finds regions of the genome linked to a disease, but each
region usually holds dozens to thousands of SNPs that are inherited together (they are in
"linkage disequilibrium", or LD). The GWAS can tell you a region matters; it cannot tell you
which SNP in that region is actually responsible. **Fine-mapping** answers that question
statistically. For every SNP in a region it estimates the probability that the SNP is causal
(its **PIP**), and it groups the most likely candidates into **credible sets** — small lists of
SNPs that together very probably contain a causal variant. To do this it needs two things: the
GWAS results for the region, and a picture of how the SNPs in that region are correlated, which
we take from a reference population (the 1000 Genomes Project).

Doing this by hand for one study is tedious; doing it for hundreds is not realistic. Every
study in the GWAS Catalog is formatted a little differently, some are on an older genome build,
some are missing columns fine-mapping needs, the files are several gigabytes each, and every
study has tens of regions that each need their own reference data, alignment and checks. This
repository automates all of it. You give it a list of study IDs; it downloads each study,
checks whether it is usable, cleans it into one standard format, fine-maps every lead SNP,
runs quality checks, compares the answers to the published fine-mapping in Open Targets, and
writes a plain-text report saying what was fine-mapped and, for anything that was not, why.

The work is split into two pipelines that run one after the other, each started with a single
command:

```
study list  ──►  munge pipeline (run_munge.sh)  ──►  fine-mapping pipeline (run_finemap.sh)  ──►  results/{study}/
                 download, check, clean             per-region LD, SuSiE, QC, Open Targets
```

- **Munge pipeline** (`pipeline_munge/`): downloads each study's summary statistics, checks
  they contain the data required for fine-mapping, converts them to a standard format on genome build
  GRCh38, and consults parameters to decide if the study can be fine-mapped.
- **Fine-mapping pipeline** (`pipeline_finemap/`): for every lead SNP, subsets a window of
  the genome, builds the matching LD matrix from 1000 Genomes, fine-maps it with SuSiE, checks the
  result, and compares it with Open Targets (if possible).
- **What you get per study:** a SNP-level results table, a human-readable final report, QC
  summaries for every region, Open Targets comparison tables and plots, and a log of every
  step.

### Contents

1. [Setup: R reference library (renv)](#setup-r-reference-library-renv)
2. [Setup: other software and reference files](#setup-other-software-and-reference-files)
3. [Running: run_munge.sh](#running-run_mungesh)
4. [Running: run_finemap.sh](#running-run_finemapsh)
5. [Running a batch from start to finish](#running-a-batch-from-start-to-finish)
6. [Config files](#config-files)
7. [Choosing studies: the study table](#choosing-studies-the-study-table)
8. [The munge pipeline, step by step](#the-munge-pipeline-step-by-step)
9. [The fine-mapping pipeline, step by step](#the-fine-mapping-pipeline-step-by-step)
10. [File tree map](#file-tree-map)
11. [Final files, explained](#final-files-explained)
12. [Known issues and ideas](#known-issues-and-ideas)


## Known issues and ideas

- **Setting munge memory:** passing `munge_mem_mb_schedule` with `--config` (as in the
  `run_munge.sh` examples above) passes the numbers as text and the run fails with a
  `ResourceConversionError`. Put it in a small YAML file instead and pass both config files:
  `./run_munge.sh start --configfile config/config_munge.yaml my_override.yaml`.
- **Exclusion reasons are coarse:** every alignment failure is reported as "GWAS/LD-matrix
  dimension mismatch", even when the cause was something else (e.g. no usable effect size). The
  study log has the specific reason.
- **`locus_output_root`:** if you set it, also give Snakemake explicit target files — the
  pipeline's default target list still points at `results/`.
- **Hard-coded "0.6":** the LD file name `{locus}_1000g_0.6_ld_snps.ld` always says 0.6, and
  the summary buckets are fixed at 0.8 and 0.6, whatever `ld_r2_threshold` is set to.
- **Unused settings:** `n_mid_low` and `use_functional_annotations` in `config_munge.yaml`
  don't do anything yet. Functional fine-mapping (for `both` studies) is planned.
- **Status table's headline mixes windows:** `fm_status` in
  `susie_fm_status/fm_pipeline_run_status.tsv` is the furthest stage in any window, so
  "finalized" there doesn't say which window. Use the `{method}_{N}kb_status` columns or
  `windows_finalized` for that.
- **No chromosome X in the reference panel:** every panel on disk (`1000g_hg38_plink`,
  `1000g_hg38_30x_plink`, `1000g_hg38_30x_dedup_plink`) has only chr1–22, for both EUR and EAS.
  For a lead SNP on chrX, `subset_1000g_and_plink` fails with "Failed to open
  `..._chrX.bed`". `build_ld_flag_table` needs every locus of a study, so that one locus stops the
  **whole study** from finalizing; `--keep-going` lets other studies carry on. This is why five
  studies never finalize in any window. In `susie_fm_status/fm_pipeline_run_status.tsv` each
  window column shows them as `incomplete` (`running` while a run is on). The five are
  GCST007800 (rs5953283, rs850637), GCST90435202 (rs5912761), GCST90446793 (rs175737),
  GCST90018627 (rs2982584) and GCST90018690 (rs144238538). It happened in the 500 kb run (Oct 19) and again in
  the 300 kb run (Oct 24). Not fixed yet. One option is to drop chrX lead SNPs in
  `get_associations`, which finalizes these studies without those loci. The other is to build
  chrX panel files from the 30x VCFs, which keeps the loci. chrX LD needs care because males
  carry one copy.
- **Ideas:** run the munge pipeline from inside the fine-mapping pipeline for a fully hands-off
  run; switch on the lead-variant
  library comparison (`build_reference_comparison`).
