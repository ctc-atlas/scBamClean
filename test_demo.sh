#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DEMO_MANIFEST="${SCRIPT_DIR}/examples/mini_demo/manifest.tsv"
OUT_DIR="${1:-${SCRIPT_DIR}/examples/demo_test_output}"

echo "============================================================"
echo " [1/4] Building C++17 engines (scBamClean v0.4.2)"
echo "============================================================"
bash "${SCRIPT_DIR}/build.sh"

echo "============================================================"
echo " [2/4] Running scbamclean.py on 4-sample mini demo"
echo "============================================================"
rm -rf "${OUT_DIR}"
python3 "${SCRIPT_DIR}/scbamclean.py" \
  --manifest "${DEMO_MANIFEST}" \
  --out-dir "${OUT_DIR}" \
  --ownership-mode dominance \
  --min-pair-hits 10 \
  --min-pair-cells 5 \
  --min-pair-genes 2 \
  --workers 2 \
  --threads 2 \
  --scan-threads 4

echo "============================================================"
echo " [3/4] Verifying core invariants & v0.4.2 hardening checks"
echo "============================================================"
python3 - "${SCRIPT_DIR}" "${OUT_DIR}" << 'PYEOF'
import gzip, hashlib, json, shutil, subprocess, sys
from pathlib import Path
import pandas as pd
from scipy.io import mmread

script_dir = Path(sys.argv[1])
out_dir = Path(sys.argv[2])
engine = script_dir / "bam_decontam_engine"

summary = pd.read_csv(out_dir / "audit/sample_decontam_summary.tsv", sep="\t")
pairs = pd.read_csv(out_dir / "audit/pair_linkage.tsv", sep="\t")
gmm = pd.read_csv(out_dir / "audit/rpu_mixture_summary.tsv", sep="\t")
gmm_lane = pd.read_csv(out_dir / "audit/rpu_mixture_by_lane.tsv", sep="\t")
bc_audit = pd.read_csv(out_dir / "audit/barcode_audit.tsv", sep="\t")

print("\n--- Sample Decontamination Summary (v0.4.2) ---")
print(summary[[
    "sample", "family", "lane_purged_over_total_molecules",
    "purged_molecules", "bam_removed_reads", "bam_removed_intron_linked_reads",
    "raw_umis_start", "raw_umis_end", "rpu_gmm_status"
]].to_string(index=False))

# Check 1: Multi-lane RM261008-8 must have 0 purged molecules on clean lane E250222762L1
rm8_lanes = summary.loc[summary["sample"] == "RM261008-8", "lane_purged_over_total_molecules"].iloc[0]
assert "E250222762L1:0/" in rm8_lanes, f"Unexpected removal on clean lane: {rm8_lanes}"
assert int(summary.loc[summary["sample"] == "RM261008-8", "purged_molecules"].iloc[0]) > 0

# Check 2: Same-capture family RM261012-1 & RM261012-2 must NOT link against each other
same_fam_rows = pairs[pairs["same_family"] == True]
assert len(same_fam_rows) == 2 and not bool(same_fam_rows["is_linked_contamination_pair"].any())

# Check 3: Exact UMI conservation between .clean.bam and raw_clean/matrix.mtx.gz across all 4 samples
for _, row in summary.iterrows():
    s = row["sample"]
    cbam = Path(row["clean_bam_path"])
    assert cbam.exists() and Path(str(cbam) + ".bai").exists(), f"Missing clean BAM or .bai for {s}"
    tmp_tsv = out_dir / f"_check_{s}.tsv"
    subprocess.run([str(engine), "extract", "--bam", str(cbam), "--out", str(tmp_tsv), "--threads", "2"], check=True)
    df_c = pd.read_csv(tmp_tsv, sep="\t")
    tmp_tsv.unlink()
    bam_umis = len(df_c.drop_duplicates(subset=["cb", "ub", "gx"]))
    mtx_umis = int(mmread(str(out_dir / f"samples/{s}/matrix/raw_clean/matrix.mtx.gz")).sum())
    assert bam_umis == mtx_umis, f"UMI mismatch on {s}: clean.bam={bam_umis} vs raw_clean={mtx_umis}"

# Check 4 (TODO 7): Parallel .bai scan (--scan-threads 4) == sequential (--scan-threads 1) bit-for-bit
test_bam = script_dir / "examples/mini_demo/RM261008-8/RM261008-8.mini.bam"
seq_t = out_dir / "_seq_check.tsv"
par_t = out_dir / "_par_check.tsv"
subprocess.run([str(engine), "extract", "--bam", str(test_bam), "--out", str(seq_t), "--scan-threads", "1"], check=True)
subprocess.run([str(engine), "extract", "--bam", str(test_bam), "--out", str(par_t), "--scan-threads", "4", "--chunk-mb", "1"], check=True)
assert hashlib.sha256(seq_t.read_bytes()).hexdigest() == hashlib.sha256(par_t.read_bytes()).hexdigest(), "Parallel .bai scan mismatch!"
seq_t.unlink()
par_t.unlink()

# Check 5 (TODO 2 & v0.3.0): RPU mixture summary (per-sample + per-lane), raw-audit column, compact decision summary
assert len(gmm) == 4, f"Expected 4 rows in rpu_mixture_summary.tsv, got {len(gmm)}"
assert len(gmm_lane) == 5, f"Expected 5 (sample, lane) rows in rpu_mixture_by_lane.tsv, got {len(gmm_lane)}"
assert "in_starsolo_filtered" in bc_audit.columns, "Missing in_starsolo_filtered column in barcode_audit.tsv"
assert not (out_dir / "audit/purged_molecules_audit.tsv").exists(), "Full molecule audit TSV should be opt-in by default"
assert (out_dir / "audit/purged_molecules_decision_summary.tsv").exists(), "Missing compact purged_molecules_decision_summary.tsv"

# Check 6 (TODO 4 & v0.3.0): post_cellbender_filter.py works cleanly with --purge-matrix-deltas and rejects mistyped sample
post_out = out_dir / "_post_cb_check"
subprocess.run([
    "python3", str(script_dir / "post_cellbender_filter.py"),
    "--audit-barcode-tsv", str(out_dir / "audit/barcode_audit.tsv"),
    "--sample", "RM261012-1",
    "--matrix-dir", str(out_dir / "samples/RM261012-1/matrix/filtered_clean"),
    "--purge-matrix-deltas", str(out_dir / "samples/RM261012-1/purge_matrix_deltas.tsv"),
    "--out-dir", str(post_out),
], check=True, stdout=subprocess.DEVNULL)
post_meta = json.loads((post_out / "post_cellbender_filter_summary.json").read_text())
assert post_meta["kept_barcodes"] + post_meta["dropped_barcodes"] == post_meta["input_barcodes"]
shutil.rmtree(post_out)
bad_sample_rc = subprocess.run([
    "python3", str(script_dir / "post_cellbender_filter.py"),
    "--audit-barcode-tsv", str(out_dir / "audit/barcode_audit.tsv"),
    "--sample", "__NONEXISTENT_SAMPLE__",
    "--matrix-dir", str(out_dir / "samples/RM261012-1/matrix/filtered_clean"),
    "--out-dir", str(post_out),
], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode
assert bad_sample_rc != 0, "Mistyped --sample in post_cellbender_filter.py should fail non-zero!"

# Check 7 (TODO 5): Lightweight --target-bed slicing & stdout streaming (`--out-bam -`)
bed_file = out_dir / "_mini_target.bed"
bed_file.write_text("12\t6534000\t6538000\n15\t44711000\t44718000\n")
snp_bam = out_dir / "_mini_snp.bam"
snp_stats = out_dir / "_mini_snp.stats.json"
subprocess.run([
    str(engine), "filter",
    "--bam", str(test_bam),
    "--out-bam", str(snp_bam),
    "--purge-molecules", str(out_dir / "samples/RM261008-8/purge_molecules.tsv"),
    "--purge-intron-linked",
    "--target-bed", str(bed_file),
    "--stats", str(snp_stats),
    "--threads", "2",
], check=True)
st_snp = json.loads(snp_stats.read_text())
assert st_snp["target_bed_enabled"] is True and st_snp["skipped_off_target_reads"] > 0 and st_snp["kept_out"] > 0
# Verify stdout pass-through exits 0 and emits valid BGZF BAM stream
p_out = subprocess.run([
    str(engine), "filter",
    "--bam", str(test_bam),
    "--out-bam", "-",
    "--purge-molecules", str(out_dir / "samples/RM261008-8/purge_molecules.tsv"),
    "--target-bed", str(bed_file),
    "--threads", "2",
], check=True, stdout=subprocess.PIPE)
assert len(p_out.stdout) > 28 and p_out.stdout[:2] == b"\x1f\x8b", "Stdout stream is not valid BGZF BAM!"
for p in (bed_file, snp_bam, Path(str(snp_bam) + ".bai"), snp_stats):
    if p.exists():
        p.unlink()

# Check 8: Re-running decontamination on cleaned BAMs yields 0 residual linked molecules
recheck_manifest = out_dir / "_recheck_manifest.tsv"
pd.DataFrame([
    {"sample": r["sample"], "family": r["family"], "bam": r["clean_bam_path"]}
    for _, r in summary.iterrows()
]).to_csv(recheck_manifest, sep="\t", index=False)
recheck_dir = out_dir / "_recheck_run"
subprocess.run([
    "python3", str(script_dir / "scbamclean.py"),
    "--manifest", str(recheck_manifest),
    "--out-dir", str(recheck_dir),
    "--min-pair-hits", "10", "--min-pair-cells", "5", "--min-pair-genes", "2",
    "--workers", "2", "--threads", "2",
], check=True, stdout=subprocess.DEVNULL)
re_meta = json.loads((recheck_dir / "audit/run_metadata.json").read_text())
assert re_meta["total_purged_molecule_instances"] == 0, f"Residual contamination found: {re_meta}"

shutil.rmtree(recheck_dir)
recheck_manifest.unlink()
print("\n[PASS] All v0.4.2 core invariant checks succeeded! Output saved at:", out_dir)
PYEOF
echo "============================================================"
echo " [4/4] Running v0.4.2 feature regressions (1-bit index, T4 SNP, RPU anchor, auto-lane)"
echo "============================================================"
python3 "${SCRIPT_DIR}/test_regressions.py"
echo "============================================================"
echo " [ALL DONE] scBamClean v0.4.2 end-to-end verification passed!"
echo "============================================================"
