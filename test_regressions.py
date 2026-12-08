#!/usr/bin/env python3
"""
v0.4.0 regression test suite for `scBamClean`:
  1. Zero-BAM-bloat 1-bit read mask (`--out-bam-mode index_only`) + `apply-index` bit-for-bit SAM equivalence
     against full `.clean.bam` + mismatched-BAM integrity rejection check.
  2. `--enable-t4-snp --drop-thirdparty-joint` end-to-end execution & `post_cellbender_filter.py --drop-thirdparty-joint`.
  3. `fit_rpu_mixture_v040` unit checks: heavy >70% contamination (Q90 fix), 0.5% sparse anchor rescue,
     and 100% foreign failed-library warning (`failed_all_foreign_suspect`).
  4. `build_lane_manifests.py` automatic physical lane topology discovery on the 4-sample mini demo.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
ENGINE = SCRIPT_DIR / "bam_decontam_engine"
DECONTAM_PY = SCRIPT_DIR / "scbamclean.py"
POST_CB_PY = SCRIPT_DIR / "post_cellbender_filter.py"
LANE_BUILDER_PY = SCRIPT_DIR / "build_lane_manifests.py"
PILEUP_PREP_PY = SCRIPT_DIR / "prepare_pileup_inputs.py"
T4_BIN = SCRIPT_DIR / "t4_fast_pileup"
DEMO_DIR = SCRIPT_DIR / "examples" / "mini_demo"
DEMO_OUT_FULL = SCRIPT_DIR / "examples" / "demo_test_output"

sys.path.insert(0, str(SCRIPT_DIR))
from v040_thirdparty_snp import fit_rpu_mixture_v040  # noqa: E402


def _find_samtools() -> str:
    samtools = shutil.which("samtools")
    if not samtools:
        for env_key in ("HTSLIB_PREFIX", "CONDA_PREFIX"):
            pref = os.environ.get(env_key, "").strip()
            if pref and (Path(pref) / "bin" / "samtools").exists():
                samtools = str(Path(pref) / "bin" / "samtools")
                break
    return samtools or "samtools"


def sam_body_sha256(bam_path: Path) -> str:
    samtools = _find_samtools()
    proc = subprocess.run([samtools, "view", str(bam_path)], stdout=subprocess.PIPE, check=True)
    return hashlib.sha256(proc.stdout).hexdigest()


def main() -> None:
    tmp = Path(tempfile.mkdtemp(prefix="v040_regtest_"))
    try:
        # Build demo manifest pointing to examples/mini_demo
        demo_man = tmp / "demo.manifest.tsv"
        rows = []
        for s, fam in [
            ("RM261008-7", "RM261008-7"),
            ("RM261008-8", "RM261008-8"),
            ("RM261012-1", "RM261012-1"),
            ("RM261012-2", "RM261012-1"),
        ]:
            rows.append(
                {
                    "sample": s,
                    "family": fam,
                    "bam": str(DEMO_DIR / s / f"{s}.mini.bam"),
                    "raw_matrix_dir": str(DEMO_DIR / s / "matrix" / "raw"),
                    "filtered_matrix_dir": str(DEMO_DIR / s / "matrix" / "filtered"),
                }
            )
        pd.DataFrame(rows).to_csv(demo_man, sep="\t", index=False)

        # -----------------------------------------------------------------
        # Test 1: index_only + apply-index exact SAM SHA256 equivalence
        # -----------------------------------------------------------------
        out_idx = tmp / "out_index_only"
        subprocess.run(
            [
                "python3", str(DECONTAM_PY),
                "--manifest", str(demo_man),
                "--out-dir", str(out_idx),
                "--ownership-mode", "dominance",
                "--min-pair-hits", "10",
                "--out-bam-mode", "index_only",
                "--enable-t4-snp",
                "--drop-thirdparty-joint",
                "--workers", "2",
                "--threads", "2",
                "--scan-threads", "2",
            ],
            check=True,
        )

        # Verify NO .clean.bam written, and read_mask.bin.gz written & exact
        for r in rows:
            s = r["sample"]
            bdir = out_idx / "samples" / s / "bam"
            assert not (bdir / f"{s}.clean.bam").exists(), f"index_only should not write {s}.clean.bam"
            mask_p = bdir / f"{s}.read_mask.bin.gz"
            assert mask_p.exists() and mask_p.stat().st_size > 0, f"Missing read mask: {mask_p}"

            recon_bam = tmp / f"{s}.recon.bam"
            recon_stats = tmp / f"{s}.recon.stats.json"
            subprocess.run(
                [
                    str(ENGINE), "apply-index",
                    "--bam", r["bam"],
                    "--read-index", str(mask_p),
                    "--out-bam", str(recon_bam),
                    "--stats", str(recon_stats),
                    "--threads", "2",
                ],
                check=True,
            )
            ref_bam = DEMO_OUT_FULL / "samples" / s / "bam" / f"{s}.clean.bam"
            if ref_bam.exists():
                h_ref = sam_body_sha256(ref_bam)
                h_rec = sam_body_sha256(recon_bam)
                assert h_ref == h_rec, f"SAM SHA256 mismatch for {s}: ref={h_ref} vs recon={h_rec}"

        # Verify mismatched BAM rejection by apply-index
        bad_proc = subprocess.run(
            [
                str(ENGINE), "apply-index",
                "--bam", rows[1]["bam"],  # RM261008-8 BAM
                "--read-index", str(out_idx / "samples" / "RM261008-7" / "bam" / "RM261008-7.read_mask.bin.gz"),
                "--out-bam", "none",
            ],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        assert bad_proc.returncode != 0, "apply-index failed to reject mismatched BAM!"
        print("[PASS 1/9] index_only zero-BAM rewrite + apply-index exact SAM SHA256 + mismatch guard")

        # -----------------------------------------------------------------
        # Test 2: T4 SNP audit columns + post_cellbender_filter joint vs union flags
        # -----------------------------------------------------------------
        assert (out_idx / "audit" / "snp_thirdparty_summary.tsv").exists()
        aud = pd.read_csv(out_idx / "audit" / "barcode_audit.tsv", sep="\t")
        for col in [
            "snp_n_hom_sites", "snp_n_disc_sites", "snp_disc_rate", "snp_llr",
            "snp_foreign_flag", "thirdparty_joint_flag", "thirdparty_union_flag",
            "snp_drop_aborted_host_inversion",
        ]:
            assert col in aud.columns, f"Missing audit column: {col}"

        pcb_out = tmp / "post_cb_out"
        subprocess.run(
            [
                sys.executable, str(POST_CB_PY),
                "--audit-barcode-tsv", str(out_idx / "audit" / "barcode_audit.tsv"),
                "--sample", "RM261012-1",
                "--matrix-dir", str(DEMO_DIR / "RM261012-1" / "matrix" / "filtered"),
                "--out-dir", str(pcb_out),
                "--drop-thirdparty-joint",
            ],
            check=True,
        )
        pcb_sum = json.loads((pcb_out / "post_cellbender_filter_summary.json").read_text())
        assert pcb_sum["drop_thirdparty_joint"] is True
        assert pcb_sum["drop_rpu_gmm_flagged"] is False and pcb_sum["drop_snp_flagged"] is False

        pcb_out_u = tmp / "post_cb_out_union"
        subprocess.run(
            [
                sys.executable, str(POST_CB_PY),
                "--audit-barcode-tsv", str(out_idx / "audit" / "barcode_audit.tsv"),
                "--sample", "RM261012-1",
                "--matrix-dir", str(DEMO_DIR / "RM261012-1" / "matrix" / "filtered"),
                "--out-dir", str(pcb_out_u),
                "--drop-thirdparty-union",
            ],
            check=True,
        )
        pcb_sum_u = json.loads((pcb_out_u / "post_cellbender_filter_summary.json").read_text())
        assert pcb_sum_u["drop_thirdparty_union"] is True
        assert pcb_sum_u["drop_rpu_gmm_flagged"] is True and pcb_sum_u["drop_snp_flagged"] is True
        print("[PASS 2/9] --enable-t4-snp audit schema + post_cellbender_filter joint (AND) vs union (OR)")

        # -----------------------------------------------------------------
        # Test 3: fit_rpu_mixture_v040 unit checks (Q90 fix, 0.5% anchor, failed empty)
        # -----------------------------------------------------------------
        rng = np.random.default_rng(42)
        # 3a. 75% foreign heavy contamination (median collapses to ~1.2x, Q90 ~ 22x)
        rpu_heavy = np.concatenate([2.0 ** rng.normal(0.2, 0.15, 1500), 2.0 ** rng.normal(4.5, 0.35, 500)])
        df_heavy = pd.DataFrame({"cb": [f"c{i}" for i in range(2000)], "umis": 200, "rpu": np.clip(rpu_heavy, 1.0, None)})
        s_h, pm_h = fit_rpu_mixture_v040("heavy75", df_heavy)
        assert s_h["model_status"] == "bimodal_active" and s_h["n_gmm_low_cells"] >= 1450, f"Heavy75 failed: {s_h}"

        # 3b. 0.5% sparse foreign contamination (10 foreign + 1990 native at ~20x)
        rpu_sparse = np.concatenate([2.0 ** rng.normal(0.15, 0.12, 10), 2.0 ** rng.normal(4.3, 0.35, 1990)])
        df_sparse = pd.DataFrame({"cb": [f"c{i}" for i in range(2000)], "umis": 200, "rpu": np.clip(rpu_sparse, 1.0, None)})
        s_sp, pm_sp = fit_rpu_mixture_v040("sparse05", df_sparse)
        assert s_sp["model_status"] in ("bimodal_low_anchor", "bimodal_active") and s_sp["n_gmm_low_cells"] == 10, f"Sparse05 failed: {s_sp}"

        # 3c. 100% foreign failed library (RM260625-2 regime)
        rpu_fail = np.clip(2.0 ** rng.normal(0.1, 0.12, 1000), 1.0, None)
        df_fail = pd.DataFrame({"cb": [f"c{i}" for i in range(1000)], "umis": 200, "rpu": rpu_fail})
        s_f, _ = fit_rpu_mixture_v040("failed100", df_fail)
        assert s_f["failed_all_foreign_suspect"] is True and s_f["model_status"] == "failed_all_foreign_suspect", f"Failed100 failed: {s_f}"
        print("[PASS 3/9] fit_rpu_mixture_v040 (Q90 heavy-75% fix, 0.5% low-anchor rescue, 100%-foreign alert)")

        # -----------------------------------------------------------------
        # Test 4: build_lane_manifests.py automatic physical lane discovery
        # -----------------------------------------------------------------
        lane_out = tmp / "lane_auto"
        subprocess.run(
            [
                "python3", str(LANE_BUILDER_PY),
                "--input-tsv", str(demo_man),
                "--out-dir", str(lane_out),
                "--sample-reads", "10000",
            ],
            check=True,
        )
        lidx = pd.read_csv(lane_out / "lane_manifest_index.tsv", sep="\t")
        lanes_found = set(lidx["lane"].astype(str))
        assert "ML150035287L1" in lanes_found and "E250222762L1" in lanes_found, f"Unexpected lanes: {lanes_found}"
        n_ml = int(lidx.loc[lidx["lane"] == "ML150035287L1", "n_samples"].iloc[0])
        assert n_ml == 4, f"Expected 4 samples on ML150035287L1, got {n_ml}"
        print("[PASS 4/9] build_lane_manifests.py auto lane topology discovery (4 samples on ML150035287L1, 1 on E250222762L1)")

        # -----------------------------------------------------------------
        # Test 5: --matrix-mode recount (exact C++ bam_recount_engine from read-only BAM + 1-bit mask)
        # -----------------------------------------------------------------
        out_rc = tmp / "out_recount"
        subprocess.run(
            [
                "python3", str(DECONTAM_PY),
                "--manifest", str(demo_man),
                "--out-dir", str(out_rc),
                "--ownership-mode", "dominance",
                "--min-pair-hits", "10",
                "--out-bam-mode", "index_only",
                "--matrix-mode", "recount",
                "--platform", "auto",
                "--drop-foreign-barcodes",
                "--purge-foreign-barcodes-in-bam",
                "--workers", "2",
                "--threads", "2",
                "--scan-threads", "2",
            ],
            check=True,
        )
        for r in rows:
            s = r["sample"]
            sdir = out_rc / "samples" / s
            assert (sdir / "recount_stats.json").exists(), f"Missing recount_stats.json for {s}"
            rc_st = json.loads((sdir / "recount_stats.json").read_text())
            assert rc_st["platform"] == "dapu", f"Expected auto-detected dapu, got {rc_st['platform']}"
            assert rc_st.get("wrote_filtered") is True, f"bam_recount_engine did not write filtered_clean directly for {s}"
            assert rc_st.get("ref_raw_total_umis", -1) > 0 and rc_st.get("ref_filtered_total_umis", -1) > 0
            assert int(rc_st.get("unmatched_gx_reads", -1)) == 0, f"Unexpected unmatched_gx_reads for {s}: {rc_st}"
            assert "any_cr_tag_seen" in rc_st, f"Missing any_cr_tag_seen in recount_stats for {s}"
            assert (sdir / "matrix" / "raw_clean" / "matrix.mtx.gz").exists()
            assert (sdir / "matrix" / "filtered_clean" / "matrix.mtx.gz").exists()
            assert not (sdir / "bam" / f"{s}.clean.bam").exists(), "index_only + recount must not write .clean.bam"
            # Verify non-filtered raw ambient droplets are NOT added to purge_lane_barcodes.tsv (protects CellBender plateau)
            pbc_path = sdir / "purge_lane_barcodes.tsv"
            if pbc_path.exists():
                pbc_df = pd.read_csv(pbc_path, sep="\t")
                bc_aud = pd.read_csv(out_rc / "audit" / "barcode_audit.tsv", sep="\t")
                nonfilt_cbs = set(bc_aud[(bc_aud["sample"] == s) & (bc_aud["in_starsolo_filtered"] == False)]["cb"])
                leaked_raw = set(pbc_df["cb"]) & nonfilt_cbs
                assert not leaked_raw, f"Non-filtered raw ambient droplets leaked into purge_lane_barcodes.tsv for {s}: {len(leaked_raw)}"
        # Verify mismatched BAM rejection in bam_recount_engine
        rc_bin = SCRIPT_DIR / "bam_recount_engine"
        bad_rc = subprocess.run(
            [
                str(rc_bin),
                "--bam", rows[1]["bam"],
                "--read-index", str(out_rc / "samples" / "RM261008-7" / "bam" / "RM261008-7.read_mask.bin.gz"),
                "--ref-matrix-dir", rows[1]["raw_matrix_dir"],
                "--out-dir", str(tmp / "bad_rc_out"),
            ],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        assert bad_rc.returncode != 0, "bam_recount_engine failed to reject mismatched BAM!"

        # Verify merge-index bitwise OR (idempotency on identical masks + superset check)
        m_a = out_idx / "samples" / "RM261012-1" / "bam" / "RM261012-1.read_mask.bin.gz"
        m_b = out_rc / "samples" / "RM261012-1" / "bam" / "RM261012-1.read_mask.bin.gz"
        m_out = tmp / "RM261012-1.merged.read_mask.bin.gz"
        m_stats = tmp / "RM261012-1.merged.stats.json"
        subprocess.run(
            [
                str(ENGINE), "merge-index",
                "--bam", rows[2]["bam"],
                "--in-index", str(m_a),
                "--in-index", str(m_b),
                "--out-index", str(m_out),
                "--stats", str(m_stats),
            ],
            check=True,
        )
        ms = json.loads(m_stats.read_text())
        s_a = json.loads((out_idx / "samples" / "RM261012-1" / "bam_filter_stats.json").read_text())
        s_b = json.loads((out_rc / "samples" / "RM261012-1" / "bam_filter_stats.json").read_text())
        assert ms["total_records"] == s_a["total_in"] == s_b["total_in"]
        assert ms["merged_contaminated_reads"] >= max(s_a["removed_total"], s_b["removed_total"])
        print("[PASS 5/9] --matrix-mode recount + merge-index bitwise OR + mismatch guard")

        # -----------------------------------------------------------------
        # Test 6: Single-sample manifest (Scene 6) + relative-path build_lane_manifests
        # -----------------------------------------------------------------
        single_man = tmp / "single.manifest.tsv"
        pd.DataFrame([rows[0]]).to_csv(single_man, sep="\t", index=False)
        out_single = tmp / "out_single"
        subprocess.run(
            [
                "python3", str(DECONTAM_PY),
                "--manifest", str(single_man),
                "--out-dir", str(out_single),
                "--out-bam-mode", "index_only",
                "--matrix-mode", "recount",
                "--enable-t4-snp",
                "--drop-thirdparty-joint",
                "--workers", "1",
                "--threads", "2",
                "--scan-threads", "2",
            ],
            check=True,
            stdout=subprocess.DEVNULL,
        )
        s_meta = json.loads((out_single / "audit" / "run_metadata.json").read_text())
        assert s_meta["n_samples"] == 1 and s_meta["n_linked_undirected_lane_pairs"] == 0
        assert (out_single / "samples" / "RM261008-7" / "bam" / "RM261008-7.read_mask.bin.gz").exists()
        assert (out_single / "samples" / "RM261008-7" / "matrix" / "raw_clean" / "matrix.mtx.gz").exists()

        rel_lane_out = tmp / "rel_lane_auto"
        subprocess.run(
            [
                "python3", str(LANE_BUILDER_PY),
                "--input-tsv", str(DEMO_DIR / "manifest.tsv"),
                "--out-dir", str(rel_lane_out),
                "--sample-reads", "5000",
            ],
            cwd=str(tmp),
            check=True,
            stdout=subprocess.DEVNULL,
        )
        rel_lidx = pd.read_csv(rel_lane_out / "lane_manifest_index.tsv", sep="\t")
        assert len(rel_lidx) == 2, f"Relative-path build_lane_manifests failed: {rel_lidx}"
        emitted_man = pd.read_csv(rel_lidx.iloc[0]["manifest_path"], sep="\t")
        assert all(Path(p).is_absolute() and Path(p).exists() for p in emitted_man["bam"])

        # Verify native htslib --probe-platform & fail-fast missing .bai guard
        probe_res = subprocess.run(
            [str(rc_bin), "--probe-platform", "--bam", rows[0]["bam"]],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=True,
        )
        probe_j = json.loads(probe_res.stdout.strip().splitlines()[-1])
        assert probe_j["platform"] == "dapu" and probe_j["n_ur_sampled"] > 0, f"Bad probe: {probe_j}"

        nobai_bam = tmp / "nobai.bam"
        shutil.copyfile(rows[0]["bam"], nobai_bam)
        nobai_man = tmp / "nobai.manifest.tsv"
        pd.DataFrame([{"sample": "NOBAI", "family": "NOBAI", "bam": str(nobai_bam)}]).to_csv(nobai_man, sep="\t", index=False)
        nobai_res = subprocess.run(
            ["python3", str(DECONTAM_PY), "--manifest", str(nobai_man), "--out-dir", str(tmp / "nobai_out"), "--enable-t4-snp"],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
        )
        assert nobai_res.returncode != 0 and ".bai" in nobai_res.stderr, f"Missing .bai did not fail-fast: {nobai_res.stderr}"
        print("[PASS 6/9] Single-sample manifest + relative-path lanes + native platform probe + fail-fast .bai guard")

        # -----------------------------------------------------------------
        # Test 7: Residual shadow SNP rescue + BAM-inferred genetic donor guard + --follow-audit-drop + prepare_pileup_inputs.py
        # -----------------------------------------------------------------
        from v040_thirdparty_snp import compare_host_genotypes, run_t4_snp_for_sample

        samtools = _find_samtools()
        syn_dir = tmp / "syn_rescue"
        syn_dir.mkdir()
        syn_vcf = syn_dir / "syn.vcf.gz"
        n_syn_snps = 250
        with gzip.open(syn_vcf, "wt") as vf:
            vf.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            for k in range(n_syn_snps):
                vf.write(f"chr1\t{1000 + k * 100}\t.\tA\tG\t.\tPASS\t.\n")

        n_host_cells = 60
        host_cbs = [f"HOST{i:05d}AAAAAAAAA_BBBBBBBBB" for i in range(n_host_cells)]
        cb_mixed_host = "MIXEDHOST_AAAAAAAAA_BBBBBBBBB"
        cb_true_foreign = "TRUEFORGN_AAAAAAAAA_BBBBBBBBB"
        all_syn_cbs = host_cbs + [cb_mixed_host, cb_true_foreign]

        syn_sam = syn_dir / "syn.sam"
        excl_rows = []
        seq_ref = "C" * 10 + "A" + "C" * 29
        seq_alt = "C" * 10 + "G" + "C" * 29
        qual_str = "I" * 40
        _ACGT = "ACGT"
        def _umi10(v: int) -> str:
            return "".join(_ACGT[(v >> (2 * b)) & 3] for b in range(10))
        with open(syn_sam, "w") as sf:
            sf.write("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:50000\n")
            rec_id = 0
            for k in range(n_syn_snps):
                pos1 = 1000 + k * 100 - 10
                for ci in range(25):
                    cb = host_cbs[(ci + k) % n_host_cells]
                    sf.write(
                        f"ML150009434L1C001R001_{rec_id}\t0\tchr1\t{pos1}\t255\t40M\t*\t0\t0\t"
                        f"{seq_ref}\t{qual_str}\tCB:Z:{cb}\tUB:Z:{_umi10(k * 64 + ci)}\n"
                    )
                    rec_id += 1
                if k < 150:
                    sf.write(
                        f"ML150009434L1C001R001_{rec_id}\t0\tchr1\t{pos1}\t255\t40M\t*\t0\t0\t"
                        f"{seq_ref}\t{qual_str}\tCB:Z:{cb_mixed_host}\tUB:Z:{_umi10(100000 + k)}\n"
                    )
                    rec_id += 1
                elif k < 210:
                    ub_f = _umi10(200000 + k)
                    sf.write(
                        f"ML150009434L1C001R001_{rec_id}\t0\tchr1\t{pos1}\t255\t40M\t*\t0\t0\t"
                        f"{seq_alt}\t{qual_str}\tCB:Z:{cb_mixed_host}\tUB:Z:{ub_f}\n"
                    )
                    excl_rows.append(("ML150009434L1", cb_mixed_host.replace("_", ""), ub_f))
                    rec_id += 1
                if k < 210:
                    ub_tf = _umi10(300000 + k)
                    sf.write(
                        f"ML150009434L1C001R001_{rec_id}\t0\tchr1\t{pos1}\t255\t40M\t*\t0\t0\t"
                        f"{seq_alt}\t{qual_str}\tCB:Z:{cb_true_foreign}\tUB:Z:{ub_tf}\n"
                    )
                    if k >= 150:
                        excl_rows.append(("ML150009434L1", cb_true_foreign.replace("_", ""), ub_tf))
                    rec_id += 1

        syn_bam = syn_dir / "syn.bam"
        subprocess.run([samtools, "view", "-bS", "-o", str(syn_bam), str(syn_sam)], check=True)
        subprocess.run([samtools, "index", str(syn_bam)], check=True)

        syn_excl_tsv = syn_dir / "rescue_excl.tsv"
        with open(syn_excl_tsv, "w") as ef:
            ef.write("lane\tcb\tub\n")
            for ln, cb, ub in excl_rows:
                ef.write(f"{ln}\t{cb}\t{ub}\n")

        syn_cell_df = pd.DataFrame({
            "cb": [c.replace("_", "") for c in all_syn_cbs],
            "umis": [500] * len(all_syn_cbs),
            "rpu": [15.0] * len(all_syn_cbs),
        })
        syn_cb_map = {c.replace("_", ""): c for c in all_syn_cbs}
        mh_key = cb_mixed_host.replace("_", "")
        tf_key = cb_true_foreign.replace("_", "")
        sum_no_r, cells_no_r = run_t4_snp_for_sample(
            sample="SYN", bam_path=syn_bam, cell_df=syn_cell_df, bam_cb_map=syn_cb_map,
            rpu_flagged_cbs={mh_key, tf_key}, t4_vcf=syn_vcf, t4_bin=T4_BIN, threads=2,
        )
        sum_w_r, cells_w_r = run_t4_snp_for_sample(
            sample="SYN", bam_path=syn_bam, cell_df=syn_cell_df, bam_cb_map=syn_cb_map,
            rpu_flagged_cbs={mh_key, tf_key}, t4_vcf=syn_vcf, t4_bin=T4_BIN, threads=2,
            rescue_cbs=[mh_key, tf_key], rescue_exclude_molecules_tsv=syn_excl_tsv,
        )
        assert sum_no_r["n_t4_snps_dp20"] == sum_w_r["n_t4_snps_dp20"] == n_syn_snps
        assert sum_no_r["n_host_hom_snps"] == sum_w_r["n_host_hom_snps"] == n_syn_snps
        assert cells_no_r[mh_key]["snp_llr"] == cells_w_r[mh_key]["snp_llr"] > 8.0
        assert cells_w_r[mh_key]["snp_foreign_flag"] is True
        assert cells_w_r[mh_key]["resid_snp_n_hom_sites"] == 150, cells_w_r[mh_key]
        assert cells_w_r[mh_key]["resid_snp_disc_rate"] == 0.0, cells_w_r[mh_key]
        assert cells_w_r[mh_key]["resid_snp_llr"] <= -10.0, cells_w_r[mh_key]
        assert cells_w_r[tf_key]["resid_snp_n_hom_sites"] == 150, cells_w_r[tf_key]
        assert cells_w_r[tf_key]["resid_snp_disc_rate"] == 1.0, cells_w_r[tf_key]
        assert cells_w_r[tf_key]["resid_snp_llr"] > 100.0, cells_w_r[tf_key]

        # 7b. Verify pure BAM-inferred genetic donor concordance (zero patient ID metadata)
        g_host = {("1", pos): (0 if pos % 2 == 0 else 1) for pos in range(1, 501)}
        g_same = dict(g_host)
        g_same[("1", 10)] = 1  # 0.2% noise
        g_diff = {(ch, pos): ((1 - v) if pos % 4 == 0 else v) for (ch, pos), v in g_host.items()}  # 25% opposite hom
        g_low = {k: (1 - v) for k, v in list(g_host.items())[:50]}  # <200 shared
        assert compare_host_genotypes(g_host, g_same)["inferred_donor_relation"] == "same_donor"
        assert compare_host_genotypes(g_host, g_diff)["inferred_donor_relation"] == "cross_donor"
        assert compare_host_genotypes(g_host, g_low)["inferred_donor_relation"] == "insufficient_overlap"

        # End-to-end --rescue-snp-host with zero external metadata (demo mini BAM has low SNP coverage -> safely 0 rescues)
        out_res_guard = tmp / "out_rescue_guard"
        subprocess.run(
            [
                "python3", str(DECONTAM_PY),
                "--manifest", str(demo_man),
                "--out-dir", str(out_res_guard),
                "--out-bam-mode", "index_only",
                "--matrix-mode", "recount",
                "--enable-t4-snp",
                "--rescue-snp-host",
                "--min-pair-hits", "10",
                "--drop-foreign-barcodes",
                "--purge-foreign-barcodes-in-bam",
                "--workers", "2",
                "--threads", "2",
                "--scan-threads", "2",
            ],
            check=True,
            stdout=subprocess.DEVNULL,
        )
        rg_meta = json.loads((out_res_guard / "audit" / "run_metadata.json").read_text())
        assert rg_meta["rescue_snp_host"] is True
        assert rg_meta["total_snp_host_rescued_barcodes"] == 0, f"Low-SNP-overlap pair was wrongly rescued: {rg_meta}"
        assert (out_res_guard / "audit" / "sample_genotype_concordance.tsv").exists()
        rg_audit = pd.read_csv(out_res_guard / "audit" / "barcode_audit.tsv", sep="\t")
        for col in ("resid_snp_n_hom_sites", "resid_snp_disc_rate", "resid_snp_llr", "gmm_snp_host_guarded", "snp_host_rescued", "matrix_dropped"):
            assert col in rg_audit.columns, f"Missing column {col}"

        # 7c. Verify post_cellbender_filter.py --follow-audit-drop respects rescue & multi-lane protection
        cb_test_audit = tmp / "cb_follow_audit.tsv"
        src_mat = Path(rows[1]["filtered_matrix_dir"])
        with gzip.open(src_mat / "barcodes.tsv.gz", "rt") as bf:
            demo_bcs = [l.strip() for l in bf if l.strip()]
        assert len(demo_bcs) >= 4
        b0, b1, b2, b3 = demo_bcs[0], demo_bcs[1], demo_bcs[2], demo_bcs[3]
        pd.DataFrame([
            {"sample": "RM261008-8", "cb": b0, "in_starsolo_filtered": True, "barcode_status": "traceable_foreign_barcode", "rpu_gmm_flag": False, "snp_foreign_flag": True, "snp_host_rescued": True, "matrix_dropped": False},
            {"sample": "RM261008-8", "cb": b1, "in_starsolo_filtered": True, "barcode_status": "traceable_foreign_barcode", "rpu_gmm_flag": False, "snp_foreign_flag": False, "snp_host_rescued": False, "matrix_dropped": False},
            {"sample": "RM261008-8", "cb": b2, "in_starsolo_filtered": True, "barcode_status": "traceable_foreign_barcode", "rpu_gmm_flag": False, "snp_foreign_flag": True, "snp_host_rescued": False, "matrix_dropped": True},
            {"sample": "RM261008-8", "cb": b3, "in_starsolo_filtered": False, "barcode_status": "traceable_foreign_barcode", "rpu_gmm_flag": False, "snp_foreign_flag": False, "snp_host_rescued": False, "matrix_dropped": False},
        ]).to_csv(cb_test_audit, sep="\t", index=False)
        pcb_follow_out = tmp / "pcb_follow_out"
        subprocess.run(
            [
                "python3", str(POST_CB_PY),
                "--audit-barcode-tsv", str(cb_test_audit),
                "--sample", "RM261008-8",
                "--matrix-dir", str(src_mat),
                "--out-dir", str(pcb_follow_out),
                "--follow-audit-drop",
            ],
            check=True,
            stdout=subprocess.DEVNULL,
        )
        pcb_sum = json.loads((pcb_follow_out / "post_cellbender_filter_summary.json").read_text())
        kept_list = set((pcb_follow_out / "kept_barcodes.txt").read_text().splitlines())
        assert pcb_sum["follow_audit_drop"] is True and pcb_sum["rescued_barcodes_in_audit"] == 1
        assert b0 in kept_list and b1 in kept_list, f"Rescued/multi-lane protected barcodes dropped: {pcb_sum}"
        assert b2 not in kept_list and b3 not in kept_list, f"Dropped/non-filtered foreign barcodes kept: {pcb_sum}"

        # 7d. Verify prepare_pileup_inputs.py produces clean SNP BAM + .bai + barcodes.tsv + Han staging
        first_sam_line = subprocess.check_output(
            [samtools, "view", rows[1]["bam"]], text=True
        ).splitlines()[0].split("\t")
        bed_p = tmp / "demo_snps.bed"
        pos0_demo = max(0, int(first_sam_line[3]) - 1)
        bed_p.write_text(f"{first_sam_line[2]}\t{pos0_demo}\t{pos0_demo + 100}\n")
        mask_idx_path = out_idx / "samples" / "RM261008-8" / "bam" / "RM261008-8.read_mask.bin.gz"
        fake_h5 = tmp / "RM261008-8_post_cb_clean.h5"
        fake_h5.write_bytes(b"H5PLACEHOLDER")
        han_stage = tmp / "han_stage"
        (han_stage / "RM261008-8" / "pileup").mkdir(parents=True)
        (han_stage / "RM261008-8" / "pileup" / "stale.txt").write_text("stale")
        pile_prep_out = tmp / "pileup_prep_out"
        subprocess.run(
            [
                "python3", str(PILEUP_PREP_PY),
                "--sample", "RM261008-8",
                "--bam", rows[1]["bam"],
                "--read-index", str(mask_idx_path),
                "--snp-vcf", str(bed_p),
                "--bridge-dir", str(pcb_follow_out),
                "--stage-han-dir", str(han_stage),
                "--clean-h5", str(fake_h5),
                "--out-dir", str(pile_prep_out),
                "--threads", "2",
            ],
            check=True,
            stdout=subprocess.DEVNULL,
        )
        pp_sum = json.loads((pile_prep_out / "pileup_inputs_summary.json").read_text())
        assert pp_sum["kept_out"] > 0 and pp_sum["removed_masked"] > 0, f"Unexpected pileup_inputs_summary: {pp_sum}"
        assert Path(pp_sum["clean_snp_bam"]).exists() and Path(pp_sum["clean_snp_bai"]).exists()
        assert Path(pp_sum["barcodes_tsv"]).exists() and pp_sum["n_barcodes"] == len(kept_list)
        assert Path(pp_sum["staged_cellbender_h5"]).is_symlink()
        assert not (han_stage / "RM261008-8" / "pileup").exists(), "Stale pileup cache was not cleared!"
        print("[PASS 7/9] Residual shadow SNP rescue + BAM genetic donor guard + --follow-audit-drop + prepare_pileup_inputs.py")

        # ------------------------------------------------------------------
        # Test 8: v0.4.1 End-to-end T4-SNP strong-host guard on untraced RPU-GMM cells
        # ------------------------------------------------------------------
        gdir = tmp / "syn_gmm_guard"
        gdir.mkdir()
        n_g_snps = 220
        g_vcf = gdir / "g.vcf.gz"
        with gzip.open(g_vcf, "wt") as vf:
            vf.write("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=50000>\n")
            vf.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            for k in range(n_g_snps):
                vf.write(f"chr1\t{1000 + k * 100}\t.\tA\tG\t.\tPASS\tAF=0.5\n")

        def _mk_cb(idx: int) -> str:
            # 27-bp pure ACGT Dapu-style barcode (9_9_9)
            s = "".join(_ACGT[(idx >> (2 * b)) & 3] for b in range(27))
            return f"{s[:9]}_{s[9:18]}_{s[18:]}"

        cbs_high_host = [_mk_cb(100 + i) for i in range(80)]
        cbs_low_host = [_mk_cb(300 + i) for i in range(15)]
        cbs_low_foreign = [_mk_cb(500 + i) for i in range(15)]
        cbs_low_nosnp = [_mk_cb(700 + i) for i in range(10)]
        all_g_cbs = cbs_high_host + cbs_low_host + cbs_low_foreign + cbs_low_nosnp

        g_sam = gdir / "g.sam"
        g_recs = []
        rid = 0
        # High-RPU host cells: 12 reads/UMI across 70 SNPs each (80*70/220 = 25.5 UMIs/SNP >= DP 20) + 12x RPU
        for ci, cb in enumerate(cbs_high_host):
            for u in range(70):
                k = (ci * 70 + u) % n_g_snps
                pos1 = 1000 + k * 100 - 10
                ub = _umi10(10000 + ci * 128 + u)
                for dup in range(12):
                    g_recs.append((pos1, f"ML150009434L1C001R001_{rid}\t0\tchr1\t{pos1}\t255\t40M\t*\t0\t0\t{seq_ref}\t{qual_str}\tCB:Z:{cb}\tUB:Z:{ub}\tGX:Z:ENSG00000000001\n"))
                    rid += 1
        # Untraced low-RPU pure-host cells: 70 REF SNPs at 1.5x RPU (70 UMIs, 105 reads -> RPU=1.5)
        for ci, cb in enumerate(cbs_low_host):
            for k in range(70):
                pos1 = 1000 + k * 100 - 10
                ub = _umi10(200000 + ci * 128 + k)
                n_dup = 2 if (k % 2 == 0) else 1
                for dup in range(n_dup):
                    g_recs.append((pos1, f"ML150009434L1C001R001_{rid}\t0\tchr1\t{pos1}\t255\t40M\t*\t0\t0\t{seq_ref}\t{qual_str}\tCB:Z:{cb}\tUB:Z:{ub}\tGX:Z:ENSG00000000001\n"))
                    rid += 1
        # Untraced low-RPU third-party foreign cells: 70 ALT SNPs at 1.2x RPU
        for ci, cb in enumerate(cbs_low_foreign):
            for k in range(70):
                pos1 = 1000 + k * 100 - 10
                ub = _umi10(400000 + ci * 128 + k)
                n_dup = 2 if (k % 5 == 0) else 1
                for dup in range(n_dup):
                    g_recs.append((pos1, f"ML150009434L1C001R001_{rid}\t0\tchr1\t{pos1}\t255\t40M\t*\t0\t0\t{seq_alt}\t{qual_str}\tCB:Z:{cb}\tUB:Z:{ub}\tGX:Z:ENSG00000000001\n"))
                    rid += 1
        # Untraced low-RPU low-SNP-coverage cells: 5 REF SNPs + 15 off-SNP UMIs at 1.2x RPU
        for ci, cb in enumerate(cbs_low_nosnp):
            for u in range(20):
                pos1 = (1000 + u * 100 - 10) if u < 5 else 25000 + u * 50
                ub = _umi10(600000 + ci * 64 + u)
                n_dup = 2 if (u % 5 == 0) else 1
                for dup in range(n_dup):
                    g_recs.append((pos1, f"ML150009434L1C001R001_{rid}\t0\tchr1\t{pos1}\t255\t40M\t*\t0\t0\t{seq_ref}\t{qual_str}\tCB:Z:{cb}\tUB:Z:{ub}\tGX:Z:ENSG00000000001\n"))
                    rid += 1

        g_recs.sort(key=lambda x: x[0])
        with open(g_sam, "w") as sf:
            sf.write("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:50000\n")
            for _, line in g_recs:
                sf.write(line)
        g_bam = gdir / "g.bam"
        subprocess.run([samtools, "view", "-bS", "-o", str(g_bam), str(g_sam)], check=True)
        subprocess.run([samtools, "index", str(g_bam)], check=True)

        # Build matching minimal 10x filtered & raw matrices (1 gene x 120 cells)
        g_filt = gdir / "filtered"
        g_filt.mkdir()
        with gzip.open(g_filt / "barcodes.tsv.gz", "wt") as bf:
            for cb in all_g_cbs:
                bf.write(f"{cb}\n")
        with gzip.open(g_filt / "features.tsv.gz", "wt") as ff:
            ff.write("ENSG00000000001\tG1\tGene Expression\n")
        with gzip.open(g_filt / "matrix.mtx.gz", "wt") as mf:
            mf.write(f"%%MatrixMarket matrix coordinate integer general\n1 {len(all_g_cbs)} {len(all_g_cbs)}\n")
            for col_i in range(1, len(all_g_cbs) + 1):
                mf.write(f"1 {col_i} 10\n")

        g_man = gdir / "g.manifest.tsv"
        pd.DataFrame([{
            "sample": "SYN_GUARD",
            "family": "SYN_GUARD",
            "bam": str(g_bam),
            "raw_matrix_dir": str(g_filt),
            "filtered_matrix_dir": str(g_filt),
        }]).to_csv(g_man, sep="\t", index=False)

        # Run A: union mode with default v0.4.1 guard ON (protects 15 low-RPU host, drops 15 foreign + 10 low-SNP)
        out_ga = gdir / "out_guard_on"
        subprocess.run(
            [
                sys.executable, str(DECONTAM_PY),
                "--manifest", str(g_man),
                "--out-dir", str(out_ga),
                "--out-bam-mode", "index_only",
                "--matrix-mode", "deduct",
                "--enable-t4-snp",
                "--t4-vcf", str(g_vcf),
                "--drop-thirdparty-union",
                "--workers", "1", "--threads", "2", "--scan-threads", "1",
            ],
            check=True,
            stdout=subprocess.DEVNULL,
        )
        ba_ga = pd.read_csv(out_ga / "audit" / "barcode_audit.tsv", sep="\t").set_index("cb")
        lh_keys = [c.replace("_", "") for c in cbs_low_host]
        lf_keys = [c.replace("_", "") for c in cbs_low_foreign]
        ln_keys = [c.replace("_", "") for c in cbs_low_nosnp]
        assert all(ba_ga.loc[k, "gmm_snp_host_guarded"] == True for k in lh_keys), "Low-RPU strong-host cells were not guarded!"
        assert all(ba_ga.loc[k, "matrix_dropped"] == False for k in lh_keys), "Guarded host cells were dropped!"
        assert all(ba_ga.loc[k, "recommended_filter_action"] == "keep_low_rpu_host_review" for k in lh_keys)
        assert all(ba_ga.loc[k, "matrix_dropped"] == True for k in lf_keys), "Low-RPU foreign cells were not dropped!"
        assert all(ba_ga.loc[k, "matrix_dropped"] == True for k in ln_keys), "Low-RPU low-SNP cells were not dropped!"
        with gzip.open(out_ga / "samples" / "SYN_GUARD" / "matrix" / "filtered_clean" / "barcodes.tsv.gz", "rt") as bf:
            kept_ga = [l.strip() for l in bf if l.strip()]
        assert len(kept_ga) == 95, f"Expected 95 kept cells (80 high-RPU + 15 guarded host), got {len(kept_ga)}"

        # Run B: union mode with opt-out --no-gmm-snp-host-guard
        out_gb = gdir / "out_guard_off"
        subprocess.run(
            [
                sys.executable, str(DECONTAM_PY),
                "--manifest", str(g_man),
                "--out-dir", str(out_gb),
                "--out-bam-mode", "index_only",
                "--matrix-mode", "deduct",
                "--enable-t4-snp",
                "--t4-vcf", str(g_vcf),
                "--drop-thirdparty-union",
                "--no-gmm-snp-host-guard",
                "--workers", "1", "--threads", "2", "--scan-threads", "1",
            ],
            check=True,
            stdout=subprocess.DEVNULL,
        )
        ba_gb = pd.read_csv(out_gb / "audit" / "barcode_audit.tsv", sep="\t").set_index("cb")
        assert all(ba_gb.loc[k, "gmm_snp_host_guarded"] == False for k in lh_keys)
        assert all(ba_gb.loc[k, "matrix_dropped"] == True for k in lh_keys)
        with gzip.open(out_gb / "samples" / "SYN_GUARD" / "matrix" / "filtered_clean" / "barcodes.tsv.gz", "rt") as bf:
            kept_gb = [l.strip() for l in bf if l.strip()]
        assert len(kept_gb) == 80, f"Expected 80 kept cells with guard off, got {len(kept_gb)}"

        # Run C: strict joint intersection (--drop-thirdparty-joint) drops ONLY dual-confirmed (15 low-RPU AND SNP-foreign)
        out_gc = gdir / "out_joint_and"
        subprocess.run(
            [
                sys.executable, str(DECONTAM_PY),
                "--manifest", str(g_man),
                "--out-dir", str(out_gc),
                "--out-bam-mode", "index_only",
                "--matrix-mode", "deduct",
                "--enable-t4-snp",
                "--t4-vcf", str(g_vcf),
                "--drop-thirdparty-joint",
                "--workers", "1", "--threads", "2", "--scan-threads", "1",
            ],
            check=True,
            stdout=subprocess.DEVNULL,
        )
        ba_gc = pd.read_csv(out_gc / "audit" / "barcode_audit.tsv", sep="\t").set_index("cb")
        assert all(ba_gc.loc[k, "matrix_dropped"] == True for k in lf_keys), "Dual-confirmed foreign cells were not dropped!"
        assert all(ba_gc.loc[k, "matrix_dropped"] == False for k in lh_keys), "Guarded host cells were dropped in joint mode!"
        assert all(ba_gc.loc[k, "matrix_dropped"] == False for k in ln_keys), "Unconfirmed low-SNP cells were wrongly dropped in strict joint mode!"
        with gzip.open(out_gc / "samples" / "SYN_GUARD" / "matrix" / "filtered_clean" / "barcodes.tsv.gz", "rt") as bf:
            kept_gc = [l.strip() for l in bf if l.strip()]
        assert len(kept_gc) == 105, f"Expected 105 kept cells in strict joint AND mode, got {len(kept_gc)}"
        print("[PASS 8/9] T4-SNP strong-host guard + --drop-thirdparty-union (OR) vs --drop-thirdparty-joint (AND)")

        # -----------------------------------------------------------------
        # Test 9: 2-donor spike-in host-consensus inversion circuit breaker,
        #         disabling inverted gmm_snp_host_guard, post_cellbender_filter parity,
        #         and shallow single-donor non-false-trip
        # -----------------------------------------------------------------
        sp_dir = tmp / "syn_spikein_circuit_breaker"
        sp_dir.mkdir()
        n_sp_snps = 220
        sp_vcf = sp_dir / "sp.vcf.gz"
        with gzip.open(sp_vcf, "wt") as vf:
            vf.write("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=50000>\n")
            vf.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            for k in range(n_sp_snps):
                vf.write(f"chr1\t{1000 + k * 100}\t.\tA\tG\t.\tPASS\tAF=0.5\n")

        # 2-donor mixture where >500 high-UMI Donor A cells fill top-500 Pass-1 seed ->
        # consensus locks onto Donor A -> 220 native high-RPU Donor B cells (30.1% > 25%)
        # become snp_foreign_flag=True. Also includes 10 low-RPU Donor A ghosts covering 60
        # Donor A hom SNPs to verify inverted consensus never guards low-RPU ghosts.
        cbs_donor_a = [_mk_cb(1000 + i) for i in range(510)]       # High-UMI REF (fills top-500 Pass-1 seed)
        cbs_donor_b = [_mk_cb(2000 + i) for i in range(220)]       # Native ALT at normal high RPU (9x)
        cbs_ghost_b = [_mk_cb(2500 + i) for i in range(20)]        # Genuine low-RPU (1.2x) ALT ghosts
        cbs_ghost_a = [_mk_cb(2600 + i) for i in range(10)]        # Genuine low-RPU (1.1x) REF ghosts (60 hom SNPs)
        all_sp_cbs = cbs_donor_a + cbs_donor_b + cbs_ghost_b + cbs_ghost_a

        sp_recs = []
        rid = 0
        for ci, cb in enumerate(cbs_donor_a):
            for u in range(15):
                k = (ci * 15 + u) % n_sp_snps
                pos1 = 1000 + k * 100 - 10
                ub = _umi10(10000 + ci * 32 + u)
                for _ in range(10):
                    sp_recs.append((pos1, f"SYNFLOWCELL1L1C001R001_{rid}\t0\tchr1\t{pos1}\t255\t40M\t*\t0\t0\t{seq_ref}\t{qual_str}\tCB:Z:{cb}\tUB:Z:{ub}\tGX:Z:ENSG00000000001\n"))
                    rid += 1
        for ci, cb in enumerate(cbs_donor_b):
            for u in range(10):
                k = (ci * 10 + u) % n_sp_snps
                pos1 = 1000 + k * 100 - 10
                ub = _umi10(300000 + ci * 16 + u)
                for _ in range(9):
                    sp_recs.append((pos1, f"SYNFLOWCELL1L1C001R001_{rid}\t0\tchr1\t{pos1}\t255\t40M\t*\t0\t0\t{seq_alt}\t{qual_str}\tCB:Z:{cb}\tUB:Z:{ub}\tGX:Z:ENSG00000000001\n"))
                    rid += 1
        for ci, cb in enumerate(cbs_ghost_b):
            for u in range(10):
                k = (ci * 10 + u) % n_sp_snps
                pos1 = 1000 + k * 100 - 10
                ub = _umi10(600000 + ci * 16 + u)
                n_dup = 2 if (u % 5 == 0) else 1
                for _ in range(n_dup):
                    sp_recs.append((pos1, f"SYNFLOWCELL1L1C001R001_{rid}\t0\tchr1\t{pos1}\t255\t40M\t*\t0\t0\t{seq_alt}\t{qual_str}\tCB:Z:{cb}\tUB:Z:{ub}\tGX:Z:ENSG00000000001\n"))
                    rid += 1
        for ci, cb in enumerate(cbs_ghost_a):
            for u in range(60):
                k = (ci * 6 + u) % n_sp_snps
                pos1 = 1000 + k * 100 - 10
                ub = _umi10(700000 + ci * 64 + u)
                n_dup = 2 if (u % 10 == 0) else 1
                for _ in range(n_dup):
                    sp_recs.append((pos1, f"SYNFLOWCELL1L1C001R001_{rid}\t0\tchr1\t{pos1}\t255\t40M\t*\t0\t0\t{seq_ref}\t{qual_str}\tCB:Z:{cb}\tUB:Z:{ub}\tGX:Z:ENSG00000000001\n"))
                    rid += 1

        sp_recs.sort(key=lambda x: x[0])
        sp_sam = sp_dir / "sp.sam"
        with open(sp_sam, "w") as sf:
            sf.write("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:50000\n")
            for _, ln in sp_recs:
                sf.write(ln)
        sp_bam = sp_dir / "sp.bam"
        subprocess.run([samtools, "view", "-bS", "-o", str(sp_bam), str(sp_sam)], check=True)
        subprocess.run([samtools, "index", str(sp_bam)], check=True)

        sp_mat = sp_dir / "filtered"
        sp_mat.mkdir()
        with gzip.open(sp_mat / "barcodes.tsv.gz", "wt") as bf:
            for cb in all_sp_cbs:
                bf.write(f"{cb}\n")
        with gzip.open(sp_mat / "features.tsv.gz", "wt") as ff:
            ff.write("ENSG00000000001\tG1\tGene Expression\n")
        with gzip.open(sp_mat / "matrix.mtx.gz", "wt") as mf:
            mf.write(f"%%MatrixMarket matrix coordinate integer general\n1 {len(all_sp_cbs)} {len(all_sp_cbs)}\n")
            for ci in range(1, len(all_sp_cbs) + 1):
                mf.write(f"1 {ci} 40\n")

        sp_man = sp_dir / "sp.manifest.tsv"
        pd.DataFrame([{
            "sample": "SYN_SPIKE",
            "family": "SYN_SPIKE",
            "bam": str(sp_bam),
            "raw_matrix_dir": str(sp_mat),
            "filtered_matrix_dir": str(sp_mat),
        }]).to_csv(sp_man, sep="\t", index=False)

        # 9a: Under --drop-thirdparty-union, circuit breaker aborts SNP drop AND disables gmm_snp_host_guard
        out_sp_u = sp_dir / "out_union"
        subprocess.run(
            [
                sys.executable, str(DECONTAM_PY),
                "--manifest", str(sp_man), "--out-dir", str(out_sp_u),
                "--out-bam-mode", "index_only", "--matrix-mode", "deduct",
                "--enable-t4-snp", "--t4-vcf", str(sp_vcf), "--drop-thirdparty-union",
                "--workers", "1", "--threads", "2", "--scan-threads", "1",
            ],
            check=True, stdout=subprocess.DEVNULL,
        )
        sp_sum = pd.read_csv(out_sp_u / "audit" / "sample_decontam_summary.tsv", sep="\t").iloc[0]
        assert bool(sp_sum["snp_host_inversion_detected"]) is True
        assert bool(sp_sum["snp_drop_aborted_host_inversion"]) is True
        assert int(sp_sum["gmm_snp_host_guarded_barcodes"]) == 0
        ba_sp = pd.read_csv(out_sp_u / "audit" / "barcode_audit.tsv", sep="\t").set_index("cb")
        donor_b_keys = [c.replace("_", "") for c in cbs_donor_b]
        donor_a_keys = [c.replace("_", "") for c in cbs_donor_a]
        ghost_b_keys = [c.replace("_", "") for c in cbs_ghost_b]
        ghost_a_keys = [c.replace("_", "") for c in cbs_ghost_a]
        assert all(ba_sp.loc[k, "snp_drop_aborted_host_inversion"] == True for k in donor_b_keys)
        assert all(ba_sp.loc[k, "snp_foreign_flag"] == True for k in donor_b_keys)
        assert all(ba_sp.loc[k, "matrix_dropped"] == False for k in donor_b_keys), "Native Donor B cells were dropped!"
        assert all(ba_sp.loc[k, "recommended_filter_action"] == "review_snp_inversion_aborted" for k in donor_b_keys)
        assert all(ba_sp.loc[k, "matrix_dropped"] == False for k in donor_a_keys)
        assert all(ba_sp.loc[k, "matrix_dropped"] == True for k in ghost_b_keys + ghost_a_keys)
        assert all(ba_sp.loc[k, "gmm_snp_host_guarded"] == False for k in ghost_a_keys), "Inverted consensus guarded Donor A ghosts!"
        assert all(ba_sp.loc[k, "recommended_filter_action"] == "drop_untraced_low_rpu_gmm" for k in ghost_b_keys + ghost_a_keys)

        # Verify post_cellbender_filter.py --drop-thirdparty-union WITHOUT --follow-audit-drop matches cell-for-cell
        pcb_sp_u = sp_dir / "pcb_union_nofollow"
        subprocess.run(
            [
                sys.executable, str(POST_CB_PY),
                "--audit-barcode-tsv", str(out_sp_u / "audit" / "barcode_audit.tsv"),
                "--sample", "SYN_SPIKE", "--matrix-dir", str(sp_mat),
                "--drop-thirdparty-union", "--out-dir", str(pcb_sp_u),
            ],
            check=True, stdout=subprocess.DEVNULL,
        )
        pcb_sp_u_sum = json.loads((pcb_sp_u / "post_cellbender_filter_summary.json").read_text())
        pcb_sp_u_kept = set((pcb_sp_u / "kept_barcodes.txt").read_text().splitlines())
        assert pcb_sp_u_sum["snp_drop_aborted_barcodes_in_audit"] == len(all_sp_cbs)
        assert pcb_sp_u_sum["dropped_barcodes"] == len(cbs_ghost_b) + len(cbs_ghost_a)
        assert all(c in pcb_sp_u_kept for c in cbs_donor_b)
        assert all(c not in pcb_sp_u_kept for c in cbs_ghost_b + cbs_ghost_a)

        # 9b: Explicit sample_type=spike_in_mixture under strict --drop-thirdparty-joint
        sp_man_mix = sp_dir / "sp_mix.manifest.tsv"
        pd.DataFrame([{
            "sample": "SYN_SPIKE_DECL",
            "family": "SYN_SPIKE_DECL",
            "sample_type": "spike_in_mixture",
            "bam": str(sp_bam),
            "raw_matrix_dir": str(sp_mat),
            "filtered_matrix_dir": str(sp_mat),
        }]).to_csv(sp_man_mix, sep="\t", index=False)
        out_sp_m = sp_dir / "out_mix"
        subprocess.run(
            [
                sys.executable, str(DECONTAM_PY),
                "--manifest", str(sp_man_mix), "--out-dir", str(out_sp_m),
                "--out-bam-mode", "index_only", "--matrix-mode", "deduct",
                "--enable-t4-snp", "--t4-vcf", str(sp_vcf), "--drop-thirdparty-joint",
                "--workers", "1", "--threads", "2", "--scan-threads", "1",
            ],
            check=True, stdout=subprocess.DEVNULL,
        )
        ba_spm = pd.read_csv(out_sp_m / "audit" / "barcode_audit.tsv", sep="\t").set_index("cb")
        assert all(ba_spm.loc[k, "matrix_dropped"] == False for k in donor_b_keys + ghost_b_keys + ghost_a_keys)
        assert all(ba_spm.loc[k, "recommended_filter_action"] == "review_low_rpu_snp_aborted" for k in ghost_b_keys + ghost_a_keys)
        pcb_sp_j = sp_dir / "pcb_joint_nofollow"
        subprocess.run(
            [
                sys.executable, str(POST_CB_PY),
                "--audit-barcode-tsv", str(out_sp_m / "audit" / "barcode_audit.tsv"),
                "--sample", "SYN_SPIKE_DECL", "--matrix-dir", str(sp_mat),
                "--drop-thirdparty-joint", "--out-dir", str(pcb_sp_j),
            ],
            check=True, stdout=subprocess.DEVNULL,
        )
        assert json.loads((pcb_sp_j / "post_cellbender_filter_summary.json").read_text())["dropped_barcodes"] == 0

        # 9c: Shallow single-donor library (rpu_gmm_active=False, Q90=5.5) with 30% low-RPU (1.2x) foreign ghosts
        # must NOT falsely trip snp_host_inversion_detected
        sh_sd_dir = sp_dir / "shallow_single_donor"
        sh_sd_dir.mkdir()
        cbs_sh_nat = [_mk_cb(2700 + i) for i in range(140)]
        cbs_sh_for = [_mk_cb(2900 + i) for i in range(60)]
        sh_sd_recs = []
        rid_sh = 0
        for ci, cb in enumerate(cbs_sh_nat):
            for u in range(35):
                k = (ci * 35 + u) % n_sp_snps
                pos1 = 1000 + k * 100 - 10
                ub = _umi10(10000 + ci * 64 + u)
                for _ in range(6 if (u % 2 == 0) else 5):
                    sh_sd_recs.append((pos1, f"SYNFLOWCELL1L1C001R001_{rid_sh}\t0\tchr1\t{pos1}\t255\t40M\t*\t0\t0\t{seq_ref}\t{qual_str}\tCB:Z:{cb}\tUB:Z:{ub}\tGX:Z:ENSG00000000001\n"))
                    rid_sh += 1
        for ci, cb in enumerate(cbs_sh_for):
            for u in range(15):
                k = (ci * 15 + u) % n_sp_snps
                pos1 = 1000 + k * 100 - 10
                ub = _umi10(500000 + ci * 32 + u)
                for _ in range(2 if (u % 5 == 0) else 1):
                    sh_sd_recs.append((pos1, f"SYNFLOWCELL1L1C001R001_{rid_sh}\t0\tchr1\t{pos1}\t255\t40M\t*\t0\t0\t{seq_alt}\t{qual_str}\tCB:Z:{cb}\tUB:Z:{ub}\tGX:Z:ENSG00000000001\n"))
                    rid_sh += 1
        sh_sd_recs.sort(key=lambda x: x[0])
        sh_sd_sam = sh_sd_dir / "sh_sd.sam"
        with open(sh_sd_sam, "w") as sf:
            sf.write("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:50000\n")
            for _, ln in sh_sd_recs:
                sf.write(ln)
        sh_sd_bam = sh_sd_dir / "sh_sd.bam"
        subprocess.run([samtools, "view", "-bS", "-o", str(sh_sd_bam), str(sh_sd_sam)], check=True)
        subprocess.run([samtools, "index", str(sh_sd_bam)], check=True)
        sh_sd_mat = sh_sd_dir / "filtered"
        sh_sd_mat.mkdir()
        all_sh_sd_cbs = cbs_sh_nat + cbs_sh_for
        with gzip.open(sh_sd_mat / "barcodes.tsv.gz", "wt") as bf:
            for cb in all_sh_sd_cbs:
                bf.write(f"{cb}\n")
        with gzip.open(sh_sd_mat / "features.tsv.gz", "wt") as ff:
            ff.write("ENSG00000000001\tG1\tGene Expression\n")
        with gzip.open(sh_sd_mat / "matrix.mtx.gz", "wt") as mf:
            mf.write(f"%%MatrixMarket matrix coordinate integer general\n1 {len(all_sh_sd_cbs)} {len(all_sh_sd_cbs)}\n")
            for ci in range(1, len(all_sh_sd_cbs) + 1):
                mf.write(f"1 {ci} 20\n")
        sh_sd_man = sh_sd_dir / "sh_sd.manifest.tsv"
        pd.DataFrame([{
            "sample": "SYN_SHALLOW_30PCT",
            "family": "SYN_SHALLOW_30PCT",
            "bam": str(sh_sd_bam),
            "raw_matrix_dir": str(sh_sd_mat),
            "filtered_matrix_dir": str(sh_sd_mat),
        }]).to_csv(sh_sd_man, sep="\t", index=False)
        out_sh_sd = sh_sd_dir / "out"
        subprocess.run(
            [
                sys.executable, str(DECONTAM_PY),
                "--manifest", str(sh_sd_man), "--out-dir", str(out_sh_sd),
                "--out-bam-mode", "index_only", "--matrix-mode", "deduct",
                "--enable-t4-snp", "--t4-vcf", str(sp_vcf), "--drop-thirdparty-union",
                "--workers", "1", "--threads", "2", "--scan-threads", "1",
            ],
            check=True, stdout=subprocess.DEVNULL,
        )
        sh_sd_sum = pd.read_csv(out_sh_sd / "audit" / "sample_decontam_summary.tsv", sep="\t").iloc[0]
        assert sh_sd_sum["rpu_gmm_status"] == "disabled_shallow_sample"
        assert bool(sh_sd_sum["snp_host_inversion_detected"]) is False
        assert bool(sh_sd_sum["snp_drop_aborted_host_inversion"]) is False
        ba_sh_sd = pd.read_csv(out_sh_sd / "audit" / "barcode_audit.tsv", sep="\t").set_index("cb")
        assert all(ba_sh_sd.loc[c.replace("_", ""), "matrix_dropped"] == True for c in cbs_sh_for)
        assert all(ba_sh_sd.loc[c.replace("_", ""), "matrix_dropped"] == False for c in cbs_sh_nat)
        print("[PASS 9/9] Host-inversion circuit breaker, inverted host-guard block, post_cb parity, joint+aborted consistency & shallow 30% non-false-trip")

        print("\n[ALL PASS] All 9 regression checks succeeded!")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
