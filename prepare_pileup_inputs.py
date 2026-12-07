#!/usr/bin/env python3
"""Prepare contamination-clean SNP-slice BAM and synchronized cellsnp-lite / Numbat inputs.

Reads the original BAM in read-only mode, applies the 1-bit contamination mask from
`scbamclean.py --out-bam-mode index_only`, and writes a compact SNP-overlapping clean BAM
(`<out-dir>/<sample>.clean.snp.bam` + `.bai`) matching `--snp-vcf`.

Downstream integration modes:
  1) Direct synchronized `cellsnp-lite` matrix rebuild (`--run-cellsnp`, requires `--bridge-dir`):
     Runs `cellsnp-lite` on `<sample>.clean.snp.bam` + `<out-dir>/barcodes.tsv` to immediately emit
     decontaminated `cellSNP.tag.AD.mtx`, `cellSNP.tag.DP.mtx`, `cellSNP.tag.OTH.mtx`,
     `cellSNP.base.vcf.gz`, and `cellSNP.samples.tsv` for Eagle2 phasing / Numbat.
     Pass `--cleanup-bam` to remove the intermediate `.clean.snp.bam` after `cellsnp-lite` succeeds.
  2) Automated CellBender -> bridge -> pileup -> Numbat workflow staging (`--stage-han-dir` + `--clean-h5`):
     Links/stages `<clean-h5>` to `<han_out_dir>/<sample>/cellbender/<sample>_out_filtered.h5` and
     removes any stale `<han_out_dir>/<sample>/pileup/` cache so the downstream workflow rebuilds
     `bridge/` + `.bridge_hash` and runs fresh `cellsnp-lite` + Eagle2 + Numbat against `clean.snp.bam`.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Optional


def _find_cellsnp(explicit: Optional[str]) -> str:
    if explicit:
        return explicit
    hit = shutil.which("cellsnp-lite")
    if hit:
        return hit
    for env_key in ("HTSLIB_PREFIX", "CONDA_PREFIX"):
        pref = os.environ.get(env_key, "").strip()
        if pref and (Path(pref) / "bin" / "cellsnp-lite").exists():
            return str(Path(pref) / "bin" / "cellsnp-lite")
    return "cellsnp-lite"


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sample", required=True, help="Sample ID")
    p.add_argument("--bam", type=Path, required=True, help="Original (read-only) STARsolo/CeleScope BAM")
    p.add_argument("--read-index", type=Path, required=True, help="<sample>.read_mask.bin.gz from scbamclean.py")
    p.add_argument("--snp-vcf", type=Path, required=True, help="SNP panel VCF.GZ or BED used by cellsnp-lite (-R)")
    p.add_argument("--out-dir", type=Path, required=True, help="Output directory for clean SNP BAM (+ optional barcodes/pileup)")
    p.add_argument(
        "--bridge-dir",
        type=Path,
        default=None,
        help="Optional post_cellbender_filter.py --out-dir (writes plain-text barcodes.tsv; required with --run-cellsnp)",
    )
    p.add_argument("--snp-pad", type=int, default=0, help="Optional padding bp around SNP sites (default: 0)")
    p.add_argument("--engine", type=Path, default=Path(__file__).resolve().parent / "bam_decontam_engine")
    p.add_argument("--threads", type=int, default=8)

    # Optional direct cellsnp-lite execution to rebuild synchronized AD/DP/OTH matrices
    p.add_argument(
        "--run-cellsnp",
        action="store_true",
        help="Also run cellsnp-lite on the clean SNP BAM + barcodes.tsv to emit updated AD/DP/OTH matrices",
    )
    p.add_argument(
        "--cellsnp-out-dir",
        type=Path,
        default=None,
        help="Output directory for cellsnp-lite matrices (default: <out-dir>/pileup)",
    )
    p.add_argument("--cellsnp-bin", type=str, default=None, help="Path to cellsnp-lite binary (default: auto-detect in PATH)")
    p.add_argument("--cellsnp-min-maf", type=float, default=0.0, help="cellsnp-lite --minMAF (default: 0.0, matching Numbat)")
    p.add_argument("--cellsnp-min-count", type=int, default=0, help="cellsnp-lite --minCOUNT (default: 0, matching Numbat)")
    p.add_argument("--cell-tag", type=str, default=None, help="Optional cellsnp-lite --cellTAG (default: cellsnp-lite default CB)")
    p.add_argument("--umi-tag", type=str, default=None, help="Optional cellsnp-lite --UMItag (default: cellsnp-lite default Auto)")
    p.add_argument(
        "--cleanup-bam",
        action="store_true",
        help="Remove intermediate <sample>.clean.snp.bam (+ .bai) after --run-cellsnp completes cleanly",
    )

    # Optional staging for downstream CellBender -> bridge -> pileup -> Numbat workflow directory
    p.add_argument(
        "--stage-han-dir",
        type=Path,
        default=None,
        help="Optional downstream workflow out_dir; stages <clean-h5> at <dir>/<sample>/cellbender/<sample>_out_filtered.h5 and clears stale pileup cache",
    )
    p.add_argument(
        "--clean-h5",
        type=Path,
        default=None,
        help="Post-CellBender filtered H5 from post_cellbender_filter.py --out-h5 (required with --stage-han-dir)",
    )
    a = p.parse_args(argv)

    for f in (a.bam, a.read_index, a.snp_vcf, a.engine):
        if not f.exists():
            print(f"[ERROR] missing required input: {f}", file=sys.stderr)
            return 2
    if a.run_cellsnp and a.bridge_dir is None:
        print("[ERROR] --run-cellsnp requires --bridge-dir (containing barcodes.tsv.gz or barcodes.tsv)", file=sys.stderr)
        return 2
    if a.stage_han_dir is not None:
        if a.clean_h5 is None or not a.clean_h5.exists():
            print("[ERROR] --stage-han-dir requires an existing --clean-h5 from post_cellbender_filter.py --out-h5", file=sys.stderr)
            return 2

    a.out_dir.mkdir(parents=True, exist_ok=True)
    n_cbs = 0
    bc_out = a.out_dir / "barcodes.tsv"
    if a.bridge_dir is not None:
        bc = a.bridge_dir / "barcodes.tsv.gz"
        if not bc.exists():
            bc = a.bridge_dir / "barcodes.tsv"
        if not bc.exists():
            print(f"[ERROR] no barcodes.tsv(.gz) in {a.bridge_dir}", file=sys.stderr)
            return 2
        opener = gzip.open if bc.suffix == ".gz" else open
        with opener(bc, "rt") as fin:
            cbs = [l.strip() for l in fin if l.strip()]
        bc_out.write_text("\n".join(cbs) + ("\n" if cbs else ""))
        n_cbs = len(cbs)

    out_bam = a.out_dir / f"{a.sample}.clean.snp.bam"
    stats_json = a.out_dir / "apply_index_stats.json"
    cmd = [
        str(a.engine),
        "apply-index",
        "--bam", str(a.bam),
        "--read-index", str(a.read_index),
        "--target-bed", str(a.snp_vcf),
        "--snp-pad", str(a.snp_pad),
        "--out-bam", str(out_bam),
        "--stats", str(stats_json),
        "--threads", str(a.threads),
    ]
    rc = subprocess.run(cmd).returncode
    bai_path = Path(str(out_bam) + ".bai")
    if rc != 0 or not out_bam.exists() or not bai_path.exists():
        print(f"[ERROR] apply-index failed (rc={rc})", file=sys.stderr)
        return rc or 1

    st = json.loads(stats_json.read_text()) if stats_json.exists() else {}
    kept_out = int(st.get("kept_out", 0))
    if kept_out == 0:
        print(
            f"[ERROR] apply-index produced 0 reads in {out_bam} (check --snp-vcf assembly/contig naming).",
            file=sys.stderr,
        )
        return 3

    cellsnp_dir_str = ""
    if a.run_cellsnp:
        cs_out = a.cellsnp_out_dir if a.cellsnp_out_dir is not None else (a.out_dir / "pileup")
        cs_out.mkdir(parents=True, exist_ok=True)
        cs_bin = _find_cellsnp(a.cellsnp_bin)
        cs_cmd = [
            cs_bin,
            "-s", str(out_bam),
            "-b", str(bc_out),
            "-O", str(cs_out),
            "-R", str(a.snp_vcf),
            "-p", str(a.threads),
            "--minMAF", str(a.cellsnp_min_maf),
            "--minCOUNT", str(a.cellsnp_min_count),
            "--gzip",
        ]
        if a.cell_tag:
            cs_cmd.extend(["--cellTAG", a.cell_tag])
        if a.umi_tag:
            cs_cmd.extend(["--UMItag", a.umi_tag])
        cs_rc = subprocess.run(cs_cmd).returncode
        if cs_rc != 0:
            print(f"[ERROR] cellsnp-lite failed (rc={cs_rc})", file=sys.stderr)
            return cs_rc
        for req_name in ("cellSNP.tag.AD.mtx", "cellSNP.tag.DP.mtx", "cellSNP.samples.tsv"):
            if not (cs_out / req_name).exists():
                print(f"[ERROR] cellsnp-lite missing expected output: {cs_out / req_name}", file=sys.stderr)
                return 4
        cellsnp_dir_str = str(cs_out.resolve())
        if a.cleanup_bam:
            out_bam.unlink(missing_ok=True)
            bai_path.unlink(missing_ok=True)

    staged_h5_str = ""
    if a.stage_han_dir is not None and a.clean_h5 is not None:
        sample_root = a.stage_han_dir / a.sample
        cb_dir = sample_root / "cellbender"
        cb_dir.mkdir(parents=True, exist_ok=True)
        dst_h5 = cb_dir / f"{a.sample}_out_filtered.h5"
        if dst_h5.exists() or dst_h5.is_symlink():
            dst_h5.unlink()
        dst_h5.symlink_to(a.clean_h5.resolve())
        staged_h5_str = str(dst_h5)
        # Clear any stale pileup/bridge cache so downstream workflow regenerates bridge/.bridge_hash & pileup
        for stale_sub in ("pileup", "bridge"):
            sp = sample_root / stale_sub
            if sp.exists():
                shutil.rmtree(sp)

    summary = {
        "sample": a.sample,
        "clean_snp_bam": str(out_bam.resolve()) if out_bam.exists() else "",
        "clean_snp_bai": str(bai_path.resolve()) if bai_path.exists() else "",
        "barcodes_tsv": str(bc_out.resolve()) if a.bridge_dir is not None else "",
        "n_barcodes": n_cbs,
        "total_in": int(st.get("total_in", 0)),
        "removed_masked": int(st.get("removed_masked", st.get("removed_total", 0))),
        "skipped_off_target_reads": int(st.get("skipped_off_target_reads", 0)),
        "kept_out": kept_out,
        "cellsnp_out_dir": cellsnp_dir_str,
        "staged_cellbender_h5": staged_h5_str,
    }
    (a.out_dir / "pileup_inputs_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n"
    )
    print(json.dumps(summary, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
