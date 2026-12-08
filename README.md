# scBamClean (v0.4.2) — Post-Quantification BAM Cross-Sample Decontamination for scRNA-seq

**English** | [中文文档](README_CN.md)

`scBamClean` is a high-throughput C++17/Python toolkit for detecting and removing same-lane cross-sample contamination (such as index hopping or demultiplexing leakage) **directly after alignment and STARsolo quantification**, without rewriting multi-hundred-GB BAM files, regenerating FASTQs, or re-running whole-genome alignment. When co-sequenced source BAMs from the same physical lane are unavailable (e.g., unknown third-party libraries), `scBamClean` also screens foreign cells using single-sample reads-per-UMI (RPU) mixture modeling and bundled exonic SNP genotyping—requiring **zero patient IDs or external donor metadata**.

Key architectural design:

- **Read-only original BAMs with zero-bloat 1-bit read masks**: Under `--out-bam-mode index_only`, `scBamClean` leaves source BAMs untouched and writes a compact, record-aligned 1-bit gzip mask (`<sample>.read_mask.bin.gz`, typically 4–15 MB per 10–40 GB BAM, guarded by exact file-size and header verification). Clean BAMs or SNP-overlapping BAM slices can be streamed on demand via `apply-index`.
- **Two matrix cleaning modes**:
  - `--matrix-mode recount`: Uses `bam_recount_engine` (C++17 bucketed parallel UMI collapsing) on the read-only original BAM + 1-bit mask to recompute clean `raw_clean/` and `filtered_clean/` count matrices matching full STARsolo re-quantification with **0 count differences** and zero temporary BAM/FASTQ I/O.
  - `--matrix-mode deduct` (default): Fast direct subtraction of cross-lane foreign molecules from existing 10x matrices in seconds for rapid screening.

---

## 1. Pipeline Overview

Cross-sample barcode/molecule swapping occurs predominantly within the same physical sequencing lane (`flowcell + lane`). `scBamClean` operates in four stages:

1. **Parallel Molecule Extraction**  
   Scans coordinate-sorted, `.bai`-indexed BAMs in parallel genomic windows, extracting `(physical_lane, CB, UB, GX)` tuples, locus spans, and per-lane cell read/UMI totals into compact compressed binary shards.

2. **Same-Lane Cross-Sample Molecule Attribution**  
   A low-memory C++ K-way external merge sort discovers linked sample pairs sharing significant molecules on the same physical lane. Technical replicates or parallel aliquots from the same capture should share a `family` label in `manifest.tsv` to prevent mutual purging; undeclared pairs with high anchor-barcode overlap and similar sequencing depth trigger a safety abort by default. For linked cross-family pairs, shared molecules are attributed by top-2 family read dominance (`max1 / (max1 + max2) >= 0.80`, preventing denominator dilution when one source contaminates many receivers; `ihf_beta` and `hybrid` modes are also supported), purging both the foreign exonic molecules and any locus-linked intronic/ambiguous-`GX` reads within `--intron-flank` (default 50 kb).

3. **Single-Sample Third-Party Contamination Screening (Optional)**  
   When co-sequenced source BAMs are missing from the manifest, two orthogonal single-sample detectors identify foreign cells:
   - **Q90-Anchored RPU Mixture Model**: Swapped foreign cells typically exhibit markedly lower reads per UMI (RPU) than native host cells. The model gates activation on the sample 90th-percentile RPU (preventing median collapse in heavily contaminated libraries), fits a 2-component `log2(RPU)` mixture, applies a constrained low-fraction anchor detector for deep libraries with low contamination (`~0.2%–1%`), and flags collapsed all-foreign libraries (`median < 1.5x` and `Q90 < 2.2x`).
   - **Exonic SNP Genotyping (`--enable-t4-snp`)**: A sequential streaming pileup engine (`t4_fast_pileup`) evaluates alleles across a bundled panel of **295,493 common hg38 exonic 1000G SNPs** (`panels/T4_exon_all.hg38.vcf.gz`). For non-traceable host cells, Stage 3 purged molecules are skipped so cross-talk does not trigger false SNP flags, while traceable foreign cells retain full cross-validation. A 2-pass host consensus genotype is built directly from the BAM; each cell is scored on host-homozygous sites (requiring per-site `VAF >= 0.50` to suppress single-read sequencing error) while host-heterozygous sites serve only as protective host evidence (preventing false positives from somatic LOH in tumor samples).
   - **T4-SNP Strong-Host Guard on Untraced Low-RPU Cells (`v0.4.1`, enabled by default)**: When `--enable-t4-snp` is active and an **untraced** cell (`barcode_status != traceable_foreign_barcode`) is flagged solely by RPU-GMM (`snp_foreign_flag == False`) yet overwhelmingly confirmed as pure host genotype (`snp_n_hom_sites >= 50`, `snp_disc_rate <= 0.02`, `snp_llr <= -8.0`, >2,980:1 Bayes odds for host), `scBamClean` protects it from blind deletion and labels it `keep_low_rpu_host_review` (`gmm_snp_host_guarded = True`). This guard never overrides traceable 4-tuple foreign cells or `snp_foreign_flag` calls, is automatically disabled whenever `snp_host_inversion_detected` or `sample_type=spike_in_mixture` is active (preventing inverted consensus from guarding low-RPU ghosts), and can also be disabled manually via `--no-gmm-snp-host-guard`.

4. **Lane-Scoped Masking, Clean Matrices, and Audit Reports**  
   Emits lane-scoped `<sample>.read_mask.bin.gz` (preserving uncontaminated sibling lanes in multi-lane merged libraries), generates `raw_clean/` (preserving all empty-droplet columns for CellBender) and `filtered_clean/`, and outputs complete sample-, pair-, lane-, and cell-level audit tables.

---

## 2. Installation & Verification

### 1. Environment Setup
Creating the provided Conda environment is recommended (`environment.yml`):

```bash
conda env create -f environment.yml
conda activate scbamclean
```

Manual build requirements:
- **Linux (`x86_64` / `aarch64`)**, `g++` (C++17, GCC ≥ 8), `htslib` (`htslib/sam.h` and `libhts.so`), `zlib`, `samtools`
- **Python ≥ 3.9**: `numpy`, `scipy`, `pandas` (`h5py` additionally required when reading/writing CellBender `.h5` files)

### 2. Build & Self-Test
```bash
# Compile the three C++17 engines: bam_decontam_engine, t4_fast_pileup, bam_recount_engine
bash build.sh

# Run bundled 4-sample mini demo + all 9 regression checks (~35 s)
bash test_demo.sh
```

---

## 3. Supported Platforms & Benchmarks

### 1. Supported Platforms
| Platform | Quantification Pipeline | Key BAM Tags | UMI Length | Notes |
| :--- | :--- | :--- | :---: | :--- |
| **Dapu** | StarScope / STARsolo | `CB`, `UB`, `UR`, `GX`, `CR` | 8 bp | Supports compact MGI QNAME physical-lane parsing; `recount` matches `1MM_CR` + `MultiGeneUMI_CR` |
| **Singleron** | CeleScope / STARsolo | `CB`, `UB`, `UR`, `GX` | 12 bp | Supports `9_9_9` underscored barcodes & multi-lane BAMs; `recount` matches `GeneFull_Ex50pAS` + `1MM_All` |

### 2. Exact Equivalence of `recount` vs Full STARsolo Re-Quantification
Evaluated on 4 real contaminated libraries (106.3 GB total original BAM) comparing **C++ `recount`**, **direct `deduct`**, and **materializing `.clean.bam` → restoring FASTQ → re-running full STARsolo with identical parameters**:

| Sample | Platform | Original BAM / 1-bit Mask | Retained Host Cells | `recount` vs STARsolo Re-run (Retained / Full `raw`) | `deduct` vs STARsolo Re-run (Retained) | Wall Time (`recount` vs Re-quant) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| `RM260603-5` | Dapu | 30.1 GB / 8.7 MB | 4,850 | Exact match (0 diff) / Exact match (0 diff) | 99.54% (L1 err 0.21%) | 3.2 min vs 15.9 min |
| `RM260604-1_old` | Dapu | 26.2 GB / 9.2 MB | 5,325 | Exact match (0 diff) / Exact match (0 diff) | 99.51% (L1 err 0.21%) | 2.9 min vs 14.2 min |
| `RM260629-3` | Singleron | 10.9 GB / 4.1 MB | 11,669 | Exact match (0 diff) / Exact match (0 diff) | 99.997% (L1 err 0.0018%) | 1.9 min vs 9.5 min |
| `RM260625-6` | Singleron | 39.1 GB / 3.7 MB | 16,051 | Exact match (0 diff) / Exact match (0 diff) | 99.94% (L1 err 0.021%) | 8.2 min vs 37.9 min |

*Note: Under Singleron mode, `--singleron-umi-mode star2711` (default) reproduces STAR 2.7.11a's `CB_UMI_Complex` behavior used in CeleScope for 0-diff parity; pass `--singleron-umi-mode exact_1mm_all` for full 12-bp 1-MM Hamming graph collapsing.*

### 3. Blind Third-Party Contamination Benchmark (61 Samples)
In a held-out blind test hiding co-sequenced source BAMs (354,536 cells; default `LLR >= 8`, `VAF >= 0.50`):
- **Cross-donor third-party cells**: **98.8%** overall recall (AUROC **0.9992**, AUPRC **0.9967**): ~82.4% on shallow (`< 4x`), ~96.8% on moderate (`4–8x`), and 98.6%–99.8% on deep (`>= 8x`) samples; **99.6%** removal of contaminated molecules inside cross-donor foreign cells.
- **Specificity & tumor safety**: **1 / 26,424 (0.0038%)** false positive rate on 3 clean control samples; **0 / 2,012** false positives on validated cancer cells across 4 tumor samples; 0 false triggers across 220K clean control cells for low-fraction RPU anchors.
- **Full-chip production validation (15 libraries, 1.46 TB BAM)**: Completed in **90.2 min** with 15 1-bit masks totaling **223.5 MB (`0.0153%` of input BAMs)**, **105/105 (100%)** zero-patient-ID genetic donor concordance accuracy, and **99.77%** (`2,580 → 6`) clearance of cross-sample epithelial/SCLC tumor cells in 14 paired blood samples while preserving **99.3%** (`3,418 / 3,441`) of native pleural-effusion tumor cells.
- **Known boundaries**:
  - Without co-sequenced source BAMs, single-sample detection operates at the whole-cell level (cannot strip sparse foreign molecules inside native host cells) and cannot separate same-donor cross-tissue swapping (e.g., paired blood and pleural effusion from the same patient).
  - Rare physical barcode collisions between two libraries from the **same donor** are intentionally excluded from `--rescue-snp-host` (identical genotypes cannot distinguish same-donor cross-tissue swapping).
  - **2-donor spike-in / cell-line mixtures**: The automatic host-consensus inversion circuit breaker triggers when `> 25%` (`>= 30` cells) of high-RPU non-traceable cells are SNP-discordant, aborting single-donor T4-SNP barcode deletion and disabling `gmm_snp_host_guard`. For intentional low-fraction spike-in controls where the spiked minority donor represents `< 25%` of cells (e.g., 5%–20% cell line in PBMC), either declare `sample_type=spike_in_mixture` in `manifest.tsv` or use strict `--drop-thirdparty-joint` (avoid `--drop-thirdparty-union` / `--drop-snp-flagged` without `sample_type=spike_in_mixture`).
  - Ultra-rare cross-donor physical barcode-collision chimeras rescued by strong residual host SNP signal may retain a small fraction of unshared foreign molecules; standard downstream CellBender and doublet QC remains recommended.

---

## 4. Input Files & Why the Bundled T4 Exonic SNP Panel Is Used

`scBamClean` requires **no patient IDs, donor tables, or clinical metadata**. All inputs are declared in a tab-separated `manifest.tsv`, and all source BAMs and matrices are accessed read-only.

### 1. Required & Recommended Inputs
| Category | File / Column | Description |
| :--- | :--- | :--- |
| **Required** | `manifest.tsv` (`sample`, `bam`) | Sample ID and path to coordinate-sorted STARsolo BAM containing `CB`, `UB`, `GX` tags (`CR` recommended for Dapu). Include **all available libraries from the same physical sequencing lane** in one manifest to maximize 4-tuple molecular traceability. |
| **Required** | BAM index (`*.bam.bai`) | Co-located with each BAM for genomic-window parallel extraction and `--enable-t4-snp` scanning (verified fail-fast before execution). |
| **Recommended** | `raw_matrix_dir` (e.g., `2.matrix/raw/`) | Contains `barcodes.tsv.gz`, `features.tsv.gz`, `matrix.mtx.gz`; required for exact `raw_clean/` recounting (`--matrix-mode recount`) to preserve empty droplets for CellBender 0.3.2. |
| **Recommended** | `filtered_matrix_dir` (e.g., `2.matrix/filtered/`) | Defines the called-cell universe for anchors, RPU GMM, T4 SNP scoring, whole-barcode filtering, and `filtered_clean/`. If organized as `<dir>/raw` and `<dir>/filtered`, a single `matrix_dir` column is auto-detected. |
| **Recommended** | `family` | Parallel aliquots or re-sequencing runs from the **same physical single-cell capture must share the same `family`**; independent captures should use distinct `family` names. |
| **Optional** | `sample_type` | Defaults to `standard`. Set to `spike_in_mixture` (also accepts `two_donor_mixture`, `multi_donor`, `spike_in`) on known 2-donor cell-line spike-in controls (especially `< 25%` minority spike-ins) to explicitly disable single-donor T4-SNP deletion and `gmm_snp_host_guard`. |
| **Bundled** | `panels/T4_exon_all.hg38.vcf.gz` | Built-in 295,493 hg38 common exonic SNP panel, loaded automatically by `--enable-t4-snp` / `--rescue-snp-host` (override with `--t4-vcf` only for non-hg38 genomes). |
| **Downstream (Optional)** | CellBender `.h5` / 1000G whole-genome VCF | Pass `<sample>_out_filtered.h5` + `audit/barcode_audit.tsv` to `post_cellbender_filter.py`; pass original BAM + `<sample>.read_mask.bin.gz` + full 1000G SNP VCF (e.g., `genome1K.phase3.SNP_AF5e2.chr1toX.hg38.sorted.vcf.gz`) to `prepare_pileup_inputs.py` for `cellsnp-lite`/Numbat. |

Recommended 5-column `manifest.tsv` example:

```tsv
sample	family	bam	raw_matrix_dir	filtered_matrix_dir
RM260625-6	RM260625-6	/path/to/RM260625-6_Aligned.sortedByCoord.out.bam	/path/to/RM260625-6/2.matrix/raw	/path/to/RM260625-6/2.matrix/filtered
RM260626-3	RM260626-3	/path/to/RM260626-3_Aligned.sortedByCoord.out.bam	/path/to/RM260626-3/2.matrix/raw	/path/to/RM260626-3/2.matrix/filtered
```

### 2. Why the Bundled T4 Exonic SNP Panel Is Used (vs Full 7.4M 1000G VCF Downstream)
- **Why predefined common germline SNPs instead of de novo variant calling**:  
  3'-end scRNA-seq has shallow per-cell site coverage (often 1–3 UMIs) alongside RT/PCR errors and RNA editing. Restricting genotyping to common biallelic 1000 Genomes Phase 3 germline SNPs (`AF >= 5%`) maximizes inter-individual discrimination while remaining naturally robust to sequencing noise and somatic tumor mutations.
- **Why `panels/T4_exon_all.hg38.vcf.gz` (295,493 exonic SNPs across chr1–22 and chrX)**:  
  Over **95%** of the ~7.4M genome-wide 1000G `AF >= 5%` sites lie in intergenic or deep intronic regions with negligible 3' scRNA-seq coverage. Restricting to 295,493 exonic SNPs (~4 MB compressed, bundled ready-to-use):
  1. Preserves nearly all informative high-coverage scRNA-seq sites needed for both single-cell foreign detection (`LLR >= 8`) and zero-patient-ID sample-pair genotype concordance (`audit/sample_genotype_concordance.tsv`);
  2. Cuts candidate loci by **~25×**, enabling `t4_fast_pileup` to scan a 10–30 GB BAM in **15 s – 3 min** with `< 1 GB` RAM;
  3. Automatically normalizes both `chr1` and `1` contig naming conventions out of the box.
- **Why downstream `cellsnp-lite` / Eagle2 / Numbat still uses the full 7.4M 1000G VCF**:  
  Allele-specific CNV inference in Numbat relies on Eagle2 chromosome-arm haplotype phasing, which benefits from intronic pre-mRNA reads captured by `GeneFull`. Therefore, upstream decontamination uses the compact **295K exonic T4 panel** for speed and signal-to-noise ratio, while `prepare_pileup_inputs.py --snp-vcf` slices a clean BAM against the **7.4M genome-wide 1000G panel** (~12% of original BAM size) to preserve full phasing and CNV sensitivity downstream.

---

## 5. Usage (Two Run Modes)

Both modes share the exact same main command, support both **4-tuple same-lane molecular tracing** and **unknown third-party screening (RPU + T4 exonic SNP)**, and keep original BAMs and matrices strictly read-only.

### Mode 1: All Samples (Batch Mode, Recommended)
For multi-sample cohorts or full sequencing chips. First partition the cohort automatically by physical lane, then run `scbamclean.py` per lane:

```bash
# Step 1: Partition all_samples.tsv by physical sequencing lane (assign identical `family` to same-capture replicates)
python3 build_lane_manifests.py \
  --input-tsv all_samples.tsv \
  --out-dir ./lane_manifests_out

# Step 2: Run decontamination per physical lane (4-tuple tracing + third-party RPU/T4-SNP screening)
python3 scbamclean.py \
  --manifest ./lane_manifests_out/manifests/ML150035287L1.manifest.tsv \
  --out-dir ./decontam_out/ML150035287L1 \
  --ownership-mode dominance \
  --out-bam-mode index_only \
  --matrix-mode recount \
  --platform auto \
  --drop-foreign-barcodes \
  --purge-foreign-barcodes-in-bam \
  --enable-t4-snp \
  --drop-thirdparty-joint \
  --rescue-snp-host \
  --workers 4 \
  --threads 8 \
  --scan-threads 6
```

- **Key flags**:
  - `--out-bam-mode index_only`: Emits compact 1-bit `<sample>.read_mask.bin.gz` without rewriting full BAMs (stream clean BAMs on demand via `bam_decontam_engine apply-index`).
  - `--matrix-mode recount --platform auto`: Auto-detects platform and recomputes exact `raw_clean/` (keeping all empty droplets for CellBender) and `filtered_clean/` matrices (`--matrix-mode deduct` for fast approximate subtraction).
  - `--drop-foreign-barcodes --purge-foreign-barcodes-in-bam`: Lane-scoped removal of filtered traceable foreign barcodes (uncontaminated sibling lanes remain untouched).
  - `--enable-t4-snp --drop-thirdparty-joint`: Activates bundled hg38 T4 exonic SNP + RPU mixture screening with **strict joint intersection (AND: unguarded RPU-GMM AND T4-SNP)** so high-RPU native cells in 2-donor spike-ins are never dropped by SNP alone (omit `--enable-t4-snp` for non-human genomes); includes the `v0.4.1` strong-host SNP guard on untraced low-RPU cells by default (automatically disabled on host-inversion or `spike_in_mixture` samples).
  - `--drop-thirdparty-union` (optional OR mode): Explicit shorthand for `--drop-untraced-low-rpu-barcodes --drop-snp-flagged` (drops barcodes flagged by EITHER unguarded RPU-GMM OR T4-SNP); still protected by the automatic host-consensus inversion / `sample_type=spike_in_mixture` circuit breaker unless `--allow-snp-drop-on-inversion` is explicitly passed.
  - `--rescue-snp-host` (optional, zero patient IDs): Scores residual post-purge molecules (`resid_snp_*`) in the same single BAM pass and compares pairwise Pass-2 host consensus genotypes (`audit/sample_genotype_concordance.tsv`); rescues a traceable-foreign cell only when all traced source families are genetically confirmed cross-donor (`>= 200` shared hom SNPs, `>= 3%` opposite hom rate) and residual molecules strongly match the host (`resid_snp_n_hom_sites >= 100`, `resid_snp_disc_rate <= 0.02`, `resid_snp_llr <= -10.0`, `>= 300` clean UMIs, non-low-RPU). Traced foreign molecules are still purged at the molecule level.
- **Multi-contaminated-lane libraries**: When one sample spans multiple contaminated lanes processed separately, merge its 1-bit masks with `./bam_decontam_engine merge-index --bam <orig.bam> --in-index <maskA> --in-index <maskB> --out-index <merged.bin.gz>` and run `bam_recount_engine` once to produce the final clean matrices.

---

### Mode 2: Single Sample
For standalone single-sample screening when co-sequenced lane mates are unavailable. Put the single sample into a 1-row `single.manifest.tsv` and run the same command:

```bash
python3 scbamclean.py \
  --manifest ./single.manifest.tsv \
  --out-dir ./decontam_out/single_sample \
  --ownership-mode dominance \
  --out-bam-mode index_only \
  --matrix-mode recount \
  --platform auto \
  --drop-foreign-barcodes \
  --purge-foreign-barcodes-in-bam \
  --enable-t4-snp \
  --drop-thirdparty-joint \
  --workers 1 \
  --threads 8 \
  --scan-threads 8
```

- When only one sample is listed, cross-sample 4-tuple comparison cleanly no-ops and the **RPU mixture + bundled T4 exonic SNP models** execute third-party screening directly, emitting `read_mask.bin.gz`, `raw_clean/`, `filtered_clean/`, and full audit tables.
- If co-sequenced BAMs from the same lane become available later, simply append them to the same `manifest.tsv` and re-run to seamlessly enable 4-tuple tracing alongside third-party screening.

---

### Downstream Adapters (Both Modes): CellBender 0.3.2 & `cellsnp-lite` / Numbat

1. **CellBender 0.3.2 Bridge Filter**: Run CellBender 0.3.2 on `samples/<sample>/matrix/raw_clean/`, then filter residual foreign cells with `post_cellbender_filter.py` (automatically respects `snp_host_rescued` and the `snp_drop_aborted_host_inversion` circuit breaker even without `--follow-audit-drop`; pass `--allow-snp-drop-on-inversion` to override; `--follow-audit-drop` additionally mirrors exact `matrix_dropped` and multi-lane protection while still intercepting newly rescued non-`filtered` foreign droplets):

```bash
python3 post_cellbender_filter.py \
  --audit-barcode-tsv ./decontam_out/ML150035287L1/audit/barcode_audit.tsv \
  --sample RM261012-1 \
  --cellbender-h5 /path/to/RM261012-1_out_filtered.h5 \
  --out-dir ./decontam_out/ML150035287L1/samples/RM261012-1/bridge_clean \
  --out-h5 ./decontam_out/ML150035287L1/samples/RM261012-1/RM261012-1_post_cb_clean.h5 \
  --drop-thirdparty-joint \
  --follow-audit-drop
```

*(For fast GPU-free backfilling on a pre-existing CellBender `.h5`, append `--purge-matrix-deltas samples/<sample>/purge_matrix_deltas.tsv`.)*

2. **`cellsnp-lite` / Eagle2 / Numbat Pileup Rebuild**: Because aggregated `cellSNP.tag.AD/DP/OTH.mtx` matrices do not retain UMI-level attribution, rebuild synchronized allele counts from a clean SNP-sliced BAM derived from the 1-bit mask:

```bash
# Option A: Slice clean SNP BAM and directly run cellsnp-lite to emit synchronized AD/DP/OTH matrices (auto-deletes temp BAM)
python3 prepare_pileup_inputs.py \
  --sample RM261012-1 \
  --bam /readonly/path/RM261012-1.bam \
  --read-index ./decontam_out/ML150035287L1/samples/RM261012-1/bam/RM261012-1.read_mask.bin.gz \
  --snp-vcf /path/to/genome1K.phase3.SNP_AF5e2.chr1toX.hg38.sorted.vcf.gz \
  --bridge-dir ./decontam_out/ML150035287L1/samples/RM261012-1/bridge_clean \
  --out-dir /tmp/RM261012-1_pileup_in \
  --run-cellsnp --cleanup-bam --threads 8

# Option B: Stage clean H5 + invalidate stale bridge/pileup caches for automated downstream Numbat workflows
python3 prepare_pileup_inputs.py \
  --sample RM261012-1 \
  --bam /readonly/path/RM261012-1.bam \
  --read-index ./decontam_out/ML150035287L1/samples/RM261012-1/bam/RM261012-1.read_mask.bin.gz \
  --snp-vcf /path/to/genome1K.phase3.SNP_AF5e2.chr1toX.hg38.sorted.vcf.gz \
  --stage-han-dir /path/to/downstream_report_dir \
  --clean-h5 ./decontam_out/ML150035287L1/samples/RM261012-1/RM261012-1_post_cb_clean.h5 \
  --out-dir /tmp/RM261012-1_pileup_in \
  --threads 8
```

*(Stream a full clean BAM on demand: `./bam_decontam_engine apply-index --bam <orig.bam> --read-index <mask.bin.gz> --out-bam - --threads 4 | samtools flagstat -`.)*

---

## 6. Inputs, Outputs & Audit Schema

> **Execution boundary**: `scbamclean.py` performs upstream decontamination only (emitting 1-bit masks, clean matrices, and audit tables) and **does not automatically launch CellBender or `cellsnp-lite`**. Invoke `post_cellbender_filter.py` and `prepare_pileup_inputs.py` in sequence when generating synchronized CellBender/Numbat outputs.

### 1. Component Input / Output Summary
| Component | Inputs | Main Outputs |
| :--- | :--- | :--- |
| **`scbamclean.py`** (core decontamination) | **Required**: `manifest.tsv` (`sample`, `bam`), coordinate-sorted BAM + `.bai`;<br>**Recommended**: `family`, `raw_matrix_dir`, `filtered_matrix_dir`;<br>**Bundled**: `panels/T4_exon_all.hg38.vcf.gz` (zero patient IDs) | `samples/<sample>/bam/<sample>.read_mask.bin.gz` (1-bit mask);<br>`samples/<sample>/matrix/raw_clean/` (empty droplets kept for CellBender) & `filtered_clean/`;<br>`recount_stats.json`, `purge_molecules.tsv`, `purge_lane_barcodes.tsv`, `purge_matrix_deltas.tsv`;<br>`audit/` summary, pair, cell, RPU, SNP & genotype-concordance tables |
| **`post_cellbender_filter.py`** (CellBender 0.3.2 bridge) | `audit/barcode_audit.tsv` + CellBender 0.3.2 `<sample>_out_filtered.h5` (append `purge_matrix_deltas.tsv` for GPU-free historical backfill) | Clean 10x bridge directory (`barcodes.tsv.gz`, `features.tsv.gz`, `matrix.mtx.gz`, `kept_barcodes.txt`, `dropped_barcodes.tsv`, `post_cellbender_filter_summary.json`) + `scanpy`-compatible `<sample>_post_cb_clean.h5` |
| **`prepare_pileup_inputs.py`** (`cellsnp-lite` / Numbat) | Read-only BAM + `<sample>.read_mask.bin.gz` + genome-wide 1000G SNP VCF + `bridge_clean/` (`--run-cellsnp`) or `_post_cb_clean.h5` (`--stage-han-dir`) | Compact clean SNP-sliced BAM `<sample>.clean.snp.bam` (+ `.bai`) & `pileup_inputs_summary.json`;<br>with `--run-cellsnp`: synchronized `cellSNP.tag.AD/DP/OTH.mtx`, `cellSNP.base.vcf.gz`, `cellSNP.samples.tsv` (`--cleanup-bam` removes temp BAM);<br>with `--stage-han-dir`: stages `_post_cb_clean.h5` and clears stale `bridge/` & `pileup/` caches |

### 2. Output Directory Layout & `barcode_audit.tsv` Columns

```text
decontam_out/
├── audit/
│   ├── run_metadata.json                      # Run parameters, version, and global counts
│   ├── sample_decontam_summary.tsv            # Per-sample decontamination summary
│   ├── pair_linkage.tsv                       # Same-lane sample-pair linkage & replicate alerts
│   ├── barcode_audit.tsv                      # Per-cell 4-tuple, RPU, and T4-SNP audit details
│   ├── rpu_mixture_summary.tsv                # Sample-level RPU mixture parameters & status
│   ├── rpu_mixture_by_lane.tsv                # Per-lane RPU mixture fits for multi-lane BAMs
│   ├── snp_thirdparty_summary.tsv             # Per-sample T4 SNP coverage & detection summary
│   ├── sample_genotype_concordance.tsv        # Pairwise homozygous T4 SNP concordance (zero-patient-ID donor inference)
│   └── purged_molecules_decision_summary.tsv  # Aggregated molecule attribution counts
└── samples/<sample>/
    ├── bam/<sample>.read_mask.bin.gz          # 1-bit contamination read mask
    ├── matrix/raw_clean/                      # Cleaned raw count matrix
    ├── matrix/filtered_clean/                 # Cleaned filtered count matrix
    ├── recount_stats.json                     # Recount engine stats (when --matrix-mode recount)
    ├── purge_molecules.tsv                    # Purged molecules and padded gene locus spans
    ├── purge_lane_barcodes.tsv                # Lane-scoped purged barcode list (lane, cb)
    └── purge_matrix_deltas.tsv                # Cross-lane conserved molecule subtraction deltas
```

Key columns in `audit/barcode_audit.tsv`:
- `in_starsolo_filtered`: Whether the barcode was in STARsolo `filtered` (`False` = low-UMI foreign droplet audited from `raw`).
- `bam_umis` / `bam_reads` / `reads_per_umi`: Cross-lane deduplicated UMI count, read count, and reads per UMI.
- `purged_umis` / `purged_umi_frac` / `top_foreign_source_family`: 4-tuple purged UMI count, purged fraction, and top source `family`.
- `rpu_gmm_posterior_low` / `rpu_gmm_flag`: Low-RPU component posterior probability and GMM flag.
- `snp_n_hom_sites` / `snp_disc_rate` / `snp_llr` / `snp_foreign_flag`: Covered host-homozygous SNP sites, discordant rate (`VAF >= 0.50`), Bayesian LLR, and SNP foreign flag.
- `resid_snp_n_hom_sites` / `resid_snp_disc_rate` / `resid_snp_llr`: Post-purge residual-molecule host SNP metrics computed under `--rescue-snp-host`.
- `thirdparty_joint_flag`: Strict intersection third-party flag (`(rpu_gmm_flag AND NOT gmm_snp_host_guarded) AND snp_foreign_flag`), used by `--drop-thirdparty-joint`.
- `thirdparty_union_flag`: Union third-party flag (`(rpu_gmm_flag AND NOT gmm_snp_host_guarded) OR snp_foreign_flag`), corresponding to `--drop-thirdparty-union`.
- `snp_drop_aborted_host_inversion`: Whether the host-consensus inversion / `sample_type=spike_in_mixture` circuit breaker aborted single-donor T4-SNP barcode dropping for this sample (also honored by `post_cellbender_filter.py`).
- `gmm_snp_host_guarded`: Whether protected by the `v0.4.1` untraced low-RPU strong-host SNP guard (`keep_low_rpu_host_review`; automatically disabled on host-inversion or `spike_in_mixture` samples).
- `snp_host_rescued` / `matrix_dropped`: Whether exempted by `--rescue-snp-host`, and whether ultimately dropped from `filtered_clean/`.
- `barcode_status` / `recommended_filter_action`: Cell classification and final recommended action (including `review_snp_inversion_aborted` and `review_low_rpu_snp_aborted`).

---

## 7. Resource Profile & Troubleshooting

| Step | Typical Scale | Recommended Parallelism | Measured Wall Time | Peak RAM | Additional Disk |
| :--- | :--- | :---: | :---: | :---: | :---: |
| 4-tuple decontam + `index_only` | 4 × 30 GB BAMs | `--workers 4 --scan-threads 6` | ~5–10 min | `< 1 GB` | ~4–15 MB / sample |
| 4-tuple decontam + `index_only` | 10 × 30 GB BAMs | `--workers 4 --scan-threads 4` | ~20 min | `< 2 GB` | ~8–15 MB / sample |
| `bam_recount_engine` recount | 11–39 GB BAM | `--threads 16` | 2–8 min | ~1–3 GB | Compressed MTX only (0 temp BAM) |
| `t4_fast_pileup` exonic SNP scan | 11–30 GB BAM | `--scan-threads 12` | 15 s – 3 min | `< 1 GB` | Temp files auto-deleted |

Common troubleshooting:
- **`Detected suspected undeclared same-capture/replicate library pair(s)`**: Two differently named `family` entries share extensive anchor barcodes at comparable depth, suggesting aliquots/re-sequencing from the same capture. Assign them the same `family` in `manifest.tsv` and re-run; only pass `--allow-suspect-same-capture` if confirmed independent.
- **`failed_all_foreign_suspect = True` in `rpu_mixture_summary.tsv`**: The entire library sits at extremely low depth (`median < 1.5x` and `Q90 < 2.2x`), typically indicating a failed capture containing mostly hopped reads; inspect raw QC metrics.
- **Resuming interrupted runs**: Pass `--keep-work --resume` to reuse already-extracted shards under `_work_molecules/`, then remove `_work_molecules/` once complete.
- **`htslib` not found during `build.sh`**: Activate a Conda environment containing `htslib`/`samtools`, or run `HTSLIB_PREFIX=/path/to/env bash build.sh`.
