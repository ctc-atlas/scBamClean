#!/usr/bin/env python3
"""
Post-Quantification BAM Cross-Sample Decontamination Tool (`scbamclean.py` v0.4.2)
for Dapu (StarScope) and Singleron (CeleScope) scRNA-seq data.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
import pandas as pd
from scipy.io import mmread, mmwrite
from scipy.sparse import coo_matrix, csc_matrix

SCRIPT_DIR = Path(__file__).resolve().parent
ENGINE_SRC = SCRIPT_DIR / "bam_decontam_engine.cpp"
ENGINE_BIN = SCRIPT_DIR / "bam_decontam_engine"
RECOUNT_SRC = SCRIPT_DIR / "bam_recount_engine.cpp"
RECOUNT_BIN = SCRIPT_DIR / "bam_recount_engine"
T4_SRC = SCRIPT_DIR / "t4_fast_pileup.cpp"
T4_BIN = SCRIPT_DIR / "t4_fast_pileup"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))
from v040_thirdparty_snp import (  # noqa: E402
    DEFAULT_T4_VCF,
    compare_host_genotypes,
    fit_rpu_mixture_v040,
    run_t4_snp_for_sample,
)

VERSION = "0.4.2"
SPIKE_IN_SAMPLE_TYPES = {"spike_in_mixture", "two_donor_mixture", "multi_donor", "spike_in"}


@dataclass
class SampleSpec:
    sample: str
    family: str
    bam: Path
    raw_matrix_dir: Optional[Path]
    filtered_matrix_dir: Optional[Path]
    cell_reads_stats: Optional[Path]
    sample_type: str = "standard"


def normalize_cb_str(s: str) -> str:
    s = s.strip()
    if not s or s == "-":
        return ""
    if "-" in s:
        base, suf = s.rsplit("-", 1)
        if suf.isdigit():
            s = base
    s = s.replace("_", "")
    return s


def detect_htslib_prefix(explicit: Optional[Path] = None) -> Optional[Path]:
    candidates: List[Path] = []
    if explicit is not None:
        candidates.append(explicit)
    env_p = os.environ.get("HTSLIB_PREFIX", "").strip()
    if env_p:
        candidates.append(Path(env_p))
    conda_p = os.environ.get("CONDA_PREFIX", "").strip()
    if conda_p:
        candidates.append(Path(conda_p))
    st_which = shutil.which("samtools")
    if st_which:
        candidates.append(Path(st_which).resolve().parent.parent)
    candidates.extend([
        Path("/usr/local"),
        Path("/usr"),
    ])
    for c in candidates:
        if (c / "include/htslib/sam.h").exists():
            return c
    return None


def _binary_is_runnable(bin_path: Path) -> bool:
    try:
        res = subprocess.run([str(bin_path)], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        return res.returncode == 1 and b"merge-pairs" in res.stderr
    except OSError:
        return False


def ensure_engine_compiled(htslib_prefix: Optional[Path] = None, force: bool = False) -> Path:
    if (
        not force
        and ENGINE_BIN.exists()
        and ENGINE_BIN.stat().st_mtime >= ENGINE_SRC.stat().st_mtime
        and _binary_is_runnable(ENGINE_BIN)
    ):
        return ENGINE_BIN

    cxx = os.environ.get("CXX", "g++")
    tmp_bin = ENGINE_BIN.with_name(f"{ENGINE_BIN.name}.tmp.{os.getpid()}")
    prefix = detect_htslib_prefix(htslib_prefix)
    try:
        if prefix is not None:
            inc_dir = prefix / "include"
            lib_dir = prefix / "lib"
            cmd = [
                cxx,
                "-std=c++17",
                "-O3",
                "-pthread",
                str(ENGINE_SRC),
                f"-I{inc_dir}",
                f"-L{lib_dir}",
                f"-Wl,-rpath,{lib_dir}",
                "-lhts",
                "-lz",
                "-o",
                str(tmp_bin),
            ]
            subprocess.run(cmd, check=True)
            os.replace(tmp_bin, ENGINE_BIN)
            return ENGINE_BIN

        if shutil.which("pkg-config"):
            pc = subprocess.run(["pkg-config", "--cflags", "--libs", "htslib"], capture_output=True, text=True)
            if pc.returncode == 0:
                flags = pc.stdout.strip().split()
                subprocess.run(
                    [cxx, "-std=c++17", "-O3", "-pthread", str(ENGINE_SRC), *flags, "-lz", "-o", str(tmp_bin)],
                    check=True,
                )
                os.replace(tmp_bin, ENGINE_BIN)
                return ENGINE_BIN
    finally:
        if tmp_bin.exists():
            try:
                tmp_bin.unlink()
            except OSError:
                pass

    raise RuntimeError(
        "Could not locate htslib headers/libraries (htslib/sam.h & libhts). "
        "Activate a conda environment with htslib/samtools or pass --htslib-prefix /path/to/env."
    )


def infer_base_family(sample: str) -> str:
    cur = sample.strip()
    while True:
        nxt = re.sub(r"(_reseq(?:\d*|_\d{6,8})?|_old\d*|_sailu_[A-Za-z0-9]+|_\d{8})$", "", cur)
        if nxt == cur or not nxt:
            return cur
        cur = nxt


def _resolve_manifest_path(raw_str: str, base_dir: Path) -> Optional[Path]:
    raw_str = raw_str.strip()
    if not raw_str:
        return None
    p = Path(raw_str)
    if p.is_absolute():
        return p.resolve()
    cand_rel_manifest = (base_dir / p).resolve()
    if cand_rel_manifest.exists():
        return cand_rel_manifest
    return p.resolve()


def parse_manifest(manifest_path: Path, infer_family: bool = False) -> List[SampleSpec]:
    manifest_abs = manifest_path.resolve()
    base_dir = manifest_abs.parent
    df = pd.read_csv(manifest_abs, sep="\t", dtype=str).fillna("")
    required = {"sample", "bam"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Manifest {manifest_path} missing required columns: {sorted(missing)}")

    specs: List[SampleSpec] = []
    seen_samples: Set[str] = set()
    for _, row in df.iterrows():
        sample = row["sample"].strip()
        if not sample:
            continue
        if sample in seen_samples:
            raise ValueError(f"Duplicate sample in manifest: {sample}")
        seen_samples.add(sample)

        bam = _resolve_manifest_path(row["bam"], base_dir)
        if bam is None or not bam.exists():
            raise FileNotFoundError(f"BAM does not exist for {sample}: {row['bam']}")

        fam = row.get("family", "").strip()
        if not fam:
            fam = infer_base_family(sample) if infer_family else sample

        mat_root = _resolve_manifest_path(row.get("matrix_dir", ""), base_dir)
        raw_dir = _resolve_manifest_path(row.get("raw_matrix_dir", ""), base_dir) or (
            mat_root / "raw" if mat_root and (mat_root / "raw").exists() else None
        )
        filt_dir = _resolve_manifest_path(row.get("filtered_matrix_dir", ""), base_dir) or (
            mat_root / "filtered" if mat_root and (mat_root / "filtered").exists() else None
        )
        crs = _resolve_manifest_path(row.get("cell_reads_stats", ""), base_dir)
        stype = str(row.get("sample_type", "")).strip().lower() or "standard"

        specs.append(
            SampleSpec(
                sample=sample,
                family=fam,
                bam=bam,
                raw_matrix_dir=raw_dir,
                filtered_matrix_dir=filt_dir,
                cell_reads_stats=crs,
                sample_type=stype,
            )
        )
    if not specs:
        raise ValueError(f"No valid sample rows found in {manifest_path}")
    return specs


def load_barcodes_list(matrix_dir: Path) -> Tuple[List[str], List[str]]:
    """Returns `(raw_barcodes_in_file, normalized_acgt_barcodes)`."""
    for fn in ("barcodes.tsv.gz", "barcodes.tsv"):
        p = matrix_dir / fn
        if p.exists():
            opener = gzip.open if fn.endswith(".gz") else open
            with opener(p, "rt") as f:
                raw = [line.strip() for line in f if line.strip()]
            norm = [normalize_cb_str(x) for x in raw]
            return raw, norm
    raise FileNotFoundError(f"No barcodes.tsv(.gz) found in {matrix_dir}")


def load_features_table(matrix_dir: Path) -> List[List[str]]:
    for fn in ("features.tsv.gz", "features.tsv", "genes.tsv.gz", "genes.tsv"):
        p = matrix_dir / fn
        if p.exists():
            opener = gzip.open if fn.endswith(".gz") else open
            with opener(p, "rt") as f:
                return [line.rstrip("\r\n").split("\t") for line in f if line.strip()]
    raise FileNotFoundError(f"No features.tsv(.gz) found in {matrix_dir}")


def extract_one_sample(
    engine: Path,
    spec: SampleSpec,
    work_dir: Path,
    threads: int,
    scan_threads: int,
    chunk_mb: int,
    regions: str,
    min_mapq: int = 255,
    resume: bool = False,
) -> Tuple[str, Path, Path, Path, dict]:
    mol_bin = work_dir / f"{spec.sample}.mols.bin"
    cell_stats_tsv = work_dir / f"{spec.sample}.cell_stats.tsv"
    cell_total_stats_tsv = work_dir / f"{spec.sample}.cell_total_stats.tsv"
    stats_json = work_dir / f"{spec.sample}.extract_stats.json"
    if (
        resume
        and mol_bin.exists() and mol_bin.stat().st_size > 0
        and cell_stats_tsv.exists() and cell_stats_tsv.stat().st_size > 0
        and cell_total_stats_tsv.exists() and cell_total_stats_tsv.stat().st_size > 0
        and stats_json.exists() and stats_json.stat().st_size > 0
    ):
        stats = json.loads(stats_json.read_text())
        cur_bam_size = spec.bam.stat().st_size
        if (
            int(stats.get("min_mapq", 255)) == int(min_mapq)
            and str(stats.get("regions", "")) == str(regions or "")
            and int(stats.get("bam_size", cur_bam_size)) == cur_bam_size
        ):
            print(f"[RESUME] Reusing cached extract shard for {spec.sample}", file=sys.stderr)
            return spec.sample, mol_bin, cell_stats_tsv, cell_total_stats_tsv, stats

    cmd = [
        str(engine),
        "extract",
        "--bam",
        str(spec.bam),
        "--out-bin",
        str(mol_bin),
        "--cell-stats",
        str(cell_stats_tsv),
        "--cell-total-stats",
        str(cell_total_stats_tsv),
        "--stats",
        str(stats_json),
        "--min-mapq",
        str(min_mapq),
        "--threads",
        str(threads),
        "--scan-threads",
        str(scan_threads),
        "--chunk-mb",
        str(chunk_mb),
    ]
    if regions:
        cmd.extend(["--regions", regions])
    subprocess.run(cmd, check=True)
    stats = json.loads(stats_json.read_text())
    return spec.sample, mol_bin, cell_stats_tsv, cell_total_stats_tsv, stats


def compute_anchor_cells_from_stats(
    cell_tot_df: pd.DataFrame,
    filtered_cbs: Optional[Set[str]],
    min_anchor_rpu_floor: float = 5.0,
) -> Tuple[Set[str], float, float, pd.DataFrame]:
    """
    Identifies high-confidence anchor cells from per-cell `(cb, umis, reads)` totals:
      - Restricts to `filtered` barcodes if available (otherwise cells with >= 3 UMIs).
      - When median `reads/UMI >= 8.0`, excludes shallow ghost barcodes below
        `max(min_anchor_rpu_floor, 0.25 * median_rpu)`.
    """
    if cell_tot_df.empty:
        return set(), 0.0, 0.0, pd.DataFrame(columns=["cb", "umis", "reads", "rpu"])

    if filtered_cbs is not None:
        sub = cell_tot_df[cell_tot_df["cb"].isin(filtered_cbs)].copy()
    else:
        sub = cell_tot_df[cell_tot_df["umis"] >= 3].copy()

    if sub.empty:
        return set(), 0.0, 0.0, sub

    sub["rpu"] = sub["reads"] / sub["umis"].clip(lower=1)
    median_rpu = float(sub["rpu"].median())
    q90_rpu = float(sub["rpu"].quantile(0.90))
    if q90_rpu >= 8.0:
        # Use Q90 rather than median so heavily contaminated (>50% foreign) deep libraries
        # do not suffer median collapse and leak 1-read ghost cells into anchor barcodes.
        cutoff = max(min_anchor_rpu_floor, min(10.0, 0.25 * q90_rpu))
        anchors = set(sub.loc[sub["rpu"] >= cutoff, "cb"])
    else:
        cutoff = 0.0
        anchors = set(sub["cb"])
    return anchors, median_rpu, cutoff, sub


# -----------------------------------------------------------------------------
# TODO 2: Single-sample internal RPU 2-component Gaussian mixture model (v0.4.0)
# -----------------------------------------------------------------------------

def fit_rpu_mixture_model(
    sample: str,
    cell_sub_df: pd.DataFrame,
    enabled: bool = True,
    min_median_rpu: float = 8.0,
    min_cells: int = 50,
    min_umis: int = 3,
    posterior_thresh: float = 0.90,
    max_pi_low: float = 0.85,
    enable_low_anchor: bool = True,
) -> Tuple[dict, Dict[str, Tuple[float, bool]]]:
    """
    v0.4.0 single-sample internal RPU mixture model (delegating to `v040_thirdparty_snp.fit_rpu_mixture_v040`):
      - High-quantile gate (`Q90 >= min_median_rpu`, default 8.0; `pi_low <= 0.85`) eliminates
        median-collapse on heavily contaminated libraries (>25%-80% foreign).
      - Constrained low-proportion anchor rescues 0.2%-1% sparse foreign cells with 0% clean FPR.
      - Emits `failed_all_foreign_suspect = True` on 100% foreign failed capture libraries.
    """
    return fit_rpu_mixture_v040(
        sample=sample,
        cell_sub_df=cell_sub_df,
        enabled=enabled,
        min_q90_rpu=min_median_rpu,
        max_pi_low=max_pi_low,
        enable_low_anchor=enable_low_anchor,
        min_cells=min_cells,
        min_umis=min_umis,
        posterior_thresh=posterior_thresh,
    )


def write_10x_matrix_clean(
    in_dir: Path,
    out_dir: Path,
    purged_cb_gx_counts: Dict[Tuple[str, str], int],
    drop_barcodes: Optional[Set[str]] = None,
) -> Dict[str, int]:
    """
    Subtracts purged `(cb, gx)` UMI counts from an existing 10x matrix directory (`raw/` or `filtered/`)
    and writes `matrix.mtx.gz`, `barcodes.tsv.gz`, `features.tsv.gz` into `out_dir`.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    raw_bcs, norm_bcs = load_barcodes_list(in_dir)
    feats = load_features_table(in_dir)

    mtx_path = in_dir / "matrix.mtx.gz"
    if not mtx_path.exists():
        mtx_path = in_dir / "matrix.mtx"
    mat_csc = mmread(str(mtx_path)).tocsc().astype(np.int64, copy=False)

    cb_to_col = {cb: j for j, cb in enumerate(norm_bcs)}
    gx_to_row = {f[0]: i for i, f in enumerate(feats)}
    # Fallback gene maps: stripped Ensembl version (`ENSG...12 -> ENSG...`) and unique gene symbol (`f[1]`)
    gx_nover_to_row: Dict[str, Optional[int]] = {}
    name_to_row: Dict[str, Optional[int]] = {}
    for i, f in enumerate(feats):
        base_id = f[0].split(".", 1)[0]
        gx_nover_to_row[base_id] = None if base_id in gx_nover_to_row else i
        if len(f) > 1 and f[1]:
            name_to_row[f[1]] = None if f[1] in name_to_row else i

    start_umis = int(mat_csc.data.sum())

    drop_col_set: Set[int] = set()
    if drop_barcodes:
        for cb in drop_barcodes:
            c = cb_to_col.get(cb)
            if c is not None:
                drop_col_set.add(c)

    d_rows: List[int] = []
    d_cols: List[int] = []
    d_vals: List[int] = []
    matched_purged_umis = 0
    unmatched_purged_umis = 0
    for (cb, gx), cnt in purged_cb_gx_counts.items():
        r = gx_to_row.get(gx)
        if r is None:
            r = gx_nover_to_row.get(gx.split(".", 1)[0])
        if r is None:
            r = name_to_row.get(gx)
        c = cb_to_col.get(cb)
        if r is not None and c is not None:
            matched_purged_umis += cnt
            if c not in drop_col_set:
                d_rows.append(r)
                d_cols.append(c)
                d_vals.append(cnt)
        else:
            unmatched_purged_umis += cnt

    dropped_barcode_umis = 0
    if drop_col_set:
        keep_mask = np.ones(len(raw_bcs), dtype=bool)
        keep_mask[list(drop_col_set)] = False
        dropped_barcode_umis = int(mat_csc[:, ~keep_mask].data.sum())
        old_to_new_col = np.full(len(raw_bcs), -1, dtype=np.int32)
        old_to_new_col[keep_mask] = np.arange(int(keep_mask.sum()), dtype=np.int32)
        work_csc = mat_csc[:, keep_mask].tocsc()
        out_bcs = [rbc for i, rbc in enumerate(raw_bcs) if keep_mask[i]]
        if d_vals:
            mapped_cols = old_to_new_col[np.asarray(d_cols, dtype=np.int32)]
            delta_csc = coo_matrix(
                (np.asarray(d_vals, dtype=np.int64), (np.asarray(d_rows, dtype=np.int32), mapped_cols)),
                shape=work_csc.shape,
            ).tocsc()
        else:
            delta_csc = None
    else:
        work_csc = mat_csc
        out_bcs = raw_bcs
        if d_vals:
            delta_csc = coo_matrix(
                (np.asarray(d_vals, dtype=np.int64), (np.asarray(d_rows, dtype=np.int32), np.asarray(d_cols, dtype=np.int32))),
                shape=work_csc.shape,
            ).tocsc()
        else:
            delta_csc = None

    if delta_csc is not None:
        clean_csc = work_csc - delta_csc
        np.maximum(clean_csc.data, 0, out=clean_csc.data)
        clean_csc.eliminate_zeros()
    else:
        clean_csc = work_csc

    end_umis = int(clean_csc.data.sum())
    subtracted_umis = start_umis - dropped_barcode_umis - end_umis

    with gzip.open(out_dir / "barcodes.tsv.gz", "wt", compresslevel=1) as fb:
        for bc in out_bcs:
            fb.write(bc + "\n")
    with gzip.open(out_dir / "features.tsv.gz", "wt", compresslevel=1) as ff:
        for f in feats:
            ff.write("\t".join(f) + "\n")
    with gzip.open(out_dir / "matrix.mtx.gz", "wb", compresslevel=1) as fm:
        mmwrite(fm, clean_csc, field="integer")

    return {
        "start_umis": start_umis,
        "end_umis": end_umis,
        "subtracted_umis": subtracted_umis,
        "dropped_barcode_umis": dropped_barcode_umis,
        "matched_purged_umis": matched_purged_umis,
        "unmatched_purged_umis": unmatched_purged_umis,
        "start_barcodes": len(raw_bcs),
        "end_barcodes": len(out_bcs),
    }


def _recount_binary_is_runnable(bin_path: Path) -> bool:
    try:
        res = subprocess.run([str(bin_path)], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        return res.returncode == 2 and b"bam_recount_engine" in res.stderr
    except OSError:
        return False


def ensure_recount_compiled(htslib_prefix: Optional[Path] = None, force: bool = False) -> Path:
    if (
        not force
        and RECOUNT_BIN.exists()
        and RECOUNT_BIN.stat().st_mtime >= RECOUNT_SRC.stat().st_mtime
        and _recount_binary_is_runnable(RECOUNT_BIN)
    ):
        return RECOUNT_BIN

    cxx = os.environ.get("CXX", "g++")
    tmp_bin = RECOUNT_BIN.with_name(f"{RECOUNT_BIN.name}.tmp.{os.getpid()}")
    prefix = detect_htslib_prefix(htslib_prefix)
    try:
        if prefix is not None:
            inc_dir = prefix / "include"
            lib_dir = prefix / "lib"
            cmd = [
                cxx, "-std=c++17", "-O3", "-pthread",
                str(RECOUNT_SRC),
                f"-I{inc_dir}", f"-L{lib_dir}", f"-Wl,-rpath,{lib_dir}",
                "-lhts", "-lz", "-o", str(tmp_bin),
            ]
            subprocess.run(cmd, check=True)
            os.replace(tmp_bin, RECOUNT_BIN)
            return RECOUNT_BIN

        if shutil.which("pkg-config"):
            pc = subprocess.run(["pkg-config", "--cflags", "--libs", "htslib"], capture_output=True, text=True)
            if pc.returncode == 0:
                flags = pc.stdout.strip().split()
                subprocess.run(
                    [cxx, "-std=c++17", "-O3", "-pthread", str(RECOUNT_SRC), *flags, "-lz", "-o", str(tmp_bin)],
                    check=True,
                )
                os.replace(tmp_bin, RECOUNT_BIN)
                return RECOUNT_BIN
    finally:
        if tmp_bin.exists():
            try:
                tmp_bin.unlink()
            except OSError:
                pass

    raise RuntimeError(
        "Failed to compile bam_recount_engine.cpp: htslib headers/libraries not found. "
        "Please run build.sh or pass --htslib-prefix /path/to/env."
    )


def _t4_binary_is_runnable(bin_path: Path) -> bool:
    try:
        res = subprocess.run([str(bin_path)], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        return res.returncode == 2 and b"t4_fast_pileup" in res.stderr
    except OSError:
        return False


def ensure_t4_compiled(htslib_prefix: Optional[Path] = None, force: bool = False) -> Path:
    if (
        not force
        and T4_BIN.exists()
        and T4_BIN.stat().st_mtime >= T4_SRC.stat().st_mtime
        and _t4_binary_is_runnable(T4_BIN)
    ):
        return T4_BIN

    cxx = os.environ.get("CXX", "g++")
    tmp_bin = T4_BIN.with_name(f"{T4_BIN.name}.tmp.{os.getpid()}")
    prefix = detect_htslib_prefix(htslib_prefix)
    try:
        if prefix is not None:
            inc_dir = prefix / "include"
            lib_dir = prefix / "lib"
            cmd = [
                cxx, "-std=c++17", "-O3", "-pthread",
                str(T4_SRC),
                f"-I{inc_dir}", f"-L{lib_dir}", f"-Wl,-rpath,{lib_dir}",
                "-lhts", "-lz", "-o", str(tmp_bin),
            ]
            subprocess.run(cmd, check=True)
            os.replace(tmp_bin, T4_BIN)
            return T4_BIN

        if shutil.which("pkg-config"):
            pc = subprocess.run(["pkg-config", "--cflags", "--libs", "htslib"], capture_output=True, text=True)
            if pc.returncode == 0:
                flags = pc.stdout.strip().split()
                subprocess.run(
                    [cxx, "-std=c++17", "-O3", "-pthread", str(T4_SRC), *flags, "-lz", "-o", str(tmp_bin)],
                    check=True,
                )
                os.replace(tmp_bin, T4_BIN)
                return T4_BIN
    finally:
        if tmp_bin.exists():
            try:
                tmp_bin.unlink()
            except OSError:
                pass

    raise RuntimeError(
        "Failed to compile t4_fast_pileup.cpp: htslib headers/libraries not found. "
        "Please run build.sh or pass --htslib-prefix /path/to/env."
    )


def detect_bam_platform(bam_path: Path, recount_bin: Optional[Path] = None, htslib_prefix: Optional[Path] = None) -> str:
    """Auto-detect Dapu (StarScope, 8-bp UR / sS tag) vs Singleron (CeleScope, 12-bp UR) natively via htslib."""
    rb = recount_bin if (recount_bin is not None and recount_bin.exists()) else ensure_recount_compiled(htslib_prefix)
    res = subprocess.run(
        [str(rb), "--probe-platform", "--bam", str(bam_path)],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=True,
    )
    info = json.loads(res.stdout.strip().splitlines()[-1])
    plat = str(info.get("platform", "")).strip()
    if plat not in ("dapu", "singleron"):
        raise RuntimeError(f"Unexpected platform probe output for {bam_path}: {info}")
    return plat


def recount_10x_matrices(
    recount_bin: Path,
    orig_bam: Path,
    read_index_path: Path,
    raw_ref_dir: Path,
    filt_ref_dir: Optional[Path],
    raw_out_dir: Path,
    filt_out_dir: Optional[Path],
    platform: str,
    singleron_umi_mode: str,
    threads: int,
    raw_drop_bcs: Optional[Set[str]] = None,
    filt_drop_bcs: Optional[Set[str]] = None,
) -> Tuple[Dict[str, int], Dict[str, int], dict]:
    """
    Exact STARsolo-equivalent UMI recount directly from read-only `orig_bam` + 1-bit `read_index_path`
    via `bam_recount_engine` (0 GB temporary BAM / FASTQ).
    Produces `raw_clean/` and (if `filt_ref_dir` exists) exact column-sliced `filtered_clean/`.
    """
    raw_out_dir.mkdir(parents=True, exist_ok=True)
    if platform == "singleron":
        umi_dedup = "1MM_All_STAR2711" if singleron_umi_mode == "star2711" else "1MM_All"
        umi_filter = "None"
    else:
        umi_dedup = "1MM_CR"
        umi_filter = "MultiGeneUMI_CR"

    cmd = [
        str(recount_bin),
        "--bam", str(orig_bam),
        "--read-index", str(read_index_path),
        "--ref-matrix-dir", str(raw_ref_dir),
        "--out-dir", str(raw_out_dir),
        "--feature-mode", "gx_tag",
        "--umi-dedup", umi_dedup,
        "--umi-filter", umi_filter,
        "--threads", str(max(1, threads)),
    ]
    if platform == "singleron" and singleron_umi_mode == "star2711":
        cmd.extend(["--star-mask-bits", "10"])
    elif platform == "dapu":
        cmd.append("--require-exact-cb")

    tmp_drop_files: List[Path] = []
    try:
        if raw_drop_bcs:
            dr_path = raw_out_dir.parent / f".drop_raw_bcs.{os.getpid()}.txt"
            dr_path.write_text("\n".join(sorted(raw_drop_bcs)) + "\n")
            tmp_drop_files.append(dr_path)
            cmd.extend(["--drop-raw-barcodes", str(dr_path)])

        want_filt = bool(filt_ref_dir and filt_ref_dir.exists() and filt_out_dir is not None)
        if want_filt and filt_ref_dir is not None and filt_out_dir is not None:
            filt_out_dir.mkdir(parents=True, exist_ok=True)
            cmd.extend(["--filtered-ref-dir", str(filt_ref_dir), "--filtered-out-dir", str(filt_out_dir)])
            if filt_drop_bcs:
                df_path = filt_out_dir.parent / f".drop_filt_bcs.{os.getpid()}.txt"
                df_path.write_text("\n".join(sorted(filt_drop_bcs)) + "\n")
                tmp_drop_files.append(df_path)
                cmd.extend(["--drop-filtered-barcodes", str(df_path)])

        res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=True)
        rc_meta = json.loads(res.stdout.strip().splitlines()[-1])
    finally:
        for tp in tmp_drop_files:
            if tp.exists():
                try:
                    tp.unlink()
                except OSError:
                    pass

    start_raw_umis = int(rc_meta.get("ref_raw_total_umis", -1))
    end_raw_umis = int(rc_meta.get("out_total_umis", 0))
    dropped_raw_bc_umis = int(rc_meta.get("raw_dropped_barcode_umis", 0))
    raw_stats = {
        "start_umis": start_raw_umis,
        "end_umis": end_raw_umis,
        "subtracted_umis": max(0, start_raw_umis - dropped_raw_bc_umis - end_raw_umis) if start_raw_umis >= 0 else 0,
        "dropped_barcode_umis": dropped_raw_bc_umis,
        "matched_purged_umis": max(0, start_raw_umis - end_raw_umis) if start_raw_umis >= 0 else 0,
        "unmatched_purged_umis": 0,
        "start_barcodes": int(rc_meta.get("raw_barcodes_start", 0)),
        "end_barcodes": int(rc_meta.get("raw_barcodes_end", 0)),
    }

    filt_stats: Dict[str, int] = {}
    if rc_meta.get("wrote_filtered"):
        start_filt_umis = int(rc_meta.get("ref_filtered_total_umis", -1))
        end_filt_umis = int(rc_meta.get("filtered_out_total_umis", 0))
        dropped_filt_bc_umis = int(rc_meta.get("filtered_dropped_barcode_umis", 0))
        filt_stats = {
            "start_umis": start_filt_umis,
            "end_umis": end_filt_umis,
            "subtracted_umis": max(0, start_filt_umis - dropped_filt_bc_umis - end_filt_umis) if start_filt_umis >= 0 else 0,
            "dropped_barcode_umis": dropped_filt_bc_umis,
            "matched_purged_umis": max(0, start_filt_umis - end_filt_umis) if start_filt_umis >= 0 else 0,
            "unmatched_purged_umis": 0,
            "start_barcodes": int(rc_meta.get("filtered_barcodes_start", 0)),
            "end_barcodes": int(rc_meta.get("filtered_barcodes_end", 0)),
        }

    return raw_stats, filt_stats, rc_meta


def _resolve_bam_mode(args: argparse.Namespace) -> str:
    if args.out_bam_mode == "auto":
        if args.target_bed is not None:
            return "snp_slice"
        if getattr(args, "write_read_index", False):
            return "index_only"
        return "full"
    if args.out_bam_mode in ("snp_slice", "both") and args.target_bed is None:
        raise ValueError(f"--out-bam-mode {args.out_bam_mode} requires --target-bed <snps.bed|snps.vcf.gz>")
    return args.out_bam_mode


def run_pipeline(args: argparse.Namespace) -> Dict[str, object]:
    out_bam_mode = _resolve_bam_mode(args)
    if args.target_bed is not None and not args.target_bed.exists():
        raise FileNotFoundError(f"--target-bed does not exist: {args.target_bed}")

    out_dir = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    work_dir = out_dir / "_work_molecules"
    audit_dir = out_dir / "audit"
    samples_out_dir = out_dir / "samples"
    work_dir.mkdir(parents=True, exist_ok=True)
    audit_dir.mkdir(parents=True, exist_ok=True)
    samples_out_dir.mkdir(parents=True, exist_ok=True)

    engine = ensure_engine_compiled(args.htslib_prefix)
    recount_bin = ensure_recount_compiled(args.htslib_prefix) if getattr(args, "matrix_mode", "deduct") == "recount" else None
    specs = parse_manifest(args.manifest, infer_family=args.infer_family)
    if args.enable_t4_snp or bool(args.regions):
        missing_bai = [
            f"{s.sample} ({s.bam})"
            for s in specs
            if not (Path(str(s.bam) + ".bai").exists() or s.bam.with_suffix(".bai").exists())
        ]
        if missing_bai:
            req_reason = "--enable-t4-snp" if args.enable_t4_snp else "--regions"
            raise FileNotFoundError(
                f"{req_reason} requires BAM index (.bai) files, missing for {len(missing_bai)} sample(s): "
                + "; ".join(missing_bai[:5])
                + (" ..." if len(missing_bai) > 5 else "")
                + ". Run `samtools index <bam>` first."
            )
    spec_by_sample = {s.sample: s for s in specs}

    # -------------------------------------------------------------------------
    # Stage 1: Parallel C++17 BAM extraction -> 128-bit sorted binary shards
    #          (TODO 6 binary shards + TODO 7 `.bai` parallel contig scanning)
    # -------------------------------------------------------------------------
    extract_stats_by_sample: Dict[str, dict] = {}
    shard_bin_by_sample: Dict[str, Path] = {}
    cell_stats_path_by_sample: Dict[str, Path] = {}
    cell_total_stats_path_by_sample: Dict[str, Path] = {}

    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        futs = [
            pool.submit(
                extract_one_sample,
                engine,
                s,
                work_dir,
                args.threads,
                args.scan_threads,
                args.chunk_mb,
                args.regions,
                args.min_mapq,
                args.resume,
            )
            for s in specs
        ]
        for fut in concurrent.futures.as_completed(futs):
            sname, mbin, cs_path, cts_path, st = fut.result()
            shard_bin_by_sample[sname] = mbin
            cell_stats_path_by_sample[sname] = cs_path
            cell_total_stats_path_by_sample[sname] = cts_path
            extract_stats_by_sample[sname] = st
            if int(st.get("skipped_noncompact_key", 0)) > 0:
                print(
                    f"[WARNING] {sname}: skipped {st['skipped_noncompact_key']} reads with non-compact CB/UB "
                    f"(CB > 29 bp or UB > 12 bp).",
                    file=sys.stderr,
                )
            if int(st.get("unresolved_lane_reads", 0)) > 0:
                print(
                    f"[WARNING] {sname}: {st['unresolved_lane_reads']} reads had UNRESOLVED physical lane.",
                    file=sys.stderr,
                )

    total_mols_extracted = sum(int(st.get("unique_molecules", 0)) for st in extract_stats_by_sample.values())
    if total_mols_extracted == 0:
        raise RuntimeError("Zero valid (lane, CB, UB, GX) molecules extracted across all input BAMs.")

    # -------------------------------------------------------------------------
    # Stage 1.5: Per-sample anchor cells + TODO 2 per-lane RPU mixture model
    #            (uses exact cross-lane deduplicated cell_total_stats + per-lane cell_stats!)
    # -------------------------------------------------------------------------
    filtered_cbs_by_sample: Dict[str, Optional[Set[str]]] = {}
    anchor_cbs_by_sample: Dict[str, Set[str]] = {}
    rpu_meta_by_sample: Dict[str, Tuple[float, float]] = {}
    cell_lane_df_by_sample: Dict[str, pd.DataFrame] = {}
    cell_tot_df_by_sample: Dict[str, pd.DataFrame] = {}
    cell_sub_df_by_sample: Dict[str, pd.DataFrame] = {}
    rpu_gmm_summaries: List[dict] = []
    rpu_gmm_lane_summaries: List[dict] = []
    rpu_gmm_summary_by_sample: Dict[str, dict] = {}
    rpu_gmm_post_by_sample: Dict[str, Dict[str, Tuple[float, bool, Set[str]]]] = {}

    merge_pairs_inputs_rows: List[dict] = []
    merge_purge_inputs_rows: List[dict] = []

    for s in specs:
        cs_df = pd.read_csv(
            cell_stats_path_by_sample[s.sample],
            sep="\t",
            dtype={"lane": str, "cb": str, "umis": np.int64, "reads": np.int64},
        )
        cell_lane_df_by_sample[s.sample] = cs_df

        cts_df = pd.read_csv(
            cell_total_stats_path_by_sample[s.sample],
            sep="\t",
            dtype={"cb": str, "umis": np.int64, "reads": np.int64},
        )
        cell_tot_df_by_sample[s.sample] = cts_df

        filt_cbs: Optional[Set[str]] = None
        filt_file_str = "-"
        if s.filtered_matrix_dir and s.filtered_matrix_dir.exists():
            _, norm_f = load_barcodes_list(s.filtered_matrix_dir)
            filt_cbs = set(norm_f)
            filt_path = work_dir / f"{s.sample}.filtered_cbs.txt"
            filt_path.write_text("\n".join(sorted(filt_cbs)) + ("\n" if filt_cbs else ""))
            filt_file_str = str(filt_path)
        filtered_cbs_by_sample[s.sample] = filt_cbs

        anchors, med_rpu, cut_rpu, cell_sub = compute_anchor_cells_from_stats(cts_df, filt_cbs)
        anchor_cbs_by_sample[s.sample] = anchors
        rpu_meta_by_sample[s.sample] = (med_rpu, cut_rpu)
        cell_sub_df_by_sample[s.sample] = cell_sub

        anc_path = work_dir / f"{s.sample}.anchor_cbs.txt"
        anc_path.write_text("\n".join(sorted(anchors)) + ("\n" if anchors else ""))

        # TODO 2: Fit 2-component RPU GMM per physical lane (for single-lane samples identical to sample-level;
        # for multi-lane samples prevents mixing a shallow lane with a deep clean lane!)
        uniq_lanes = sorted(cs_df["lane"].dropna().unique().tolist()) if not cs_df.empty else []
        merged_gmm_post: Dict[str, Tuple[float, bool, Set[str]]] = {}
        sample_lane_gmm_rows: List[dict] = []

        if len(uniq_lanes) <= 1:
            gmm_sum, gmm_post_1 = fit_rpu_mixture_model(
                sample=s.sample,
                cell_sub_df=cell_sub,
                enabled=not args.disable_rpu_gmm,
                min_median_rpu=args.rpu_gmm_min_median,
                min_cells=args.rpu_gmm_min_cells,
                min_umis=args.rpu_gmm_min_umis,
                posterior_thresh=args.rpu_gmm_posterior,
            )
            ln0 = uniq_lanes[0] if uniq_lanes else ""
            gmm_sum["lanes_modeled"] = ln0
            gmm_sum["active_gmm_lanes"] = (
                ln0 if gmm_sum["model_status"] in ("bimodal_active", "bimodal_low_anchor") else ""
            )
            lane_row = dict(gmm_sum)
            lane_row["lane"] = ln0
            sample_lane_gmm_rows.append(lane_row)
            rpu_gmm_lane_summaries.append(lane_row)
            for cb, (pl, fl) in gmm_post_1.items():
                merged_gmm_post[cb] = (pl, fl, ({ln0} if (fl and ln0) else set()))
            rpu_gmm_summaries.append(gmm_sum)
            rpu_gmm_summary_by_sample[s.sample] = gmm_sum
        else:
            active_lanes: List[str] = []
            for ln in uniq_lanes:
                ln_df = cs_df[cs_df["lane"] == ln][["cb", "umis", "reads"]].copy()
                if filt_cbs is not None:
                    ln_sub = ln_df[ln_df["cb"].isin(filt_cbs)].copy()
                else:
                    ln_sub = ln_df[ln_df["umis"] >= 3].copy()
                if not ln_sub.empty:
                    ln_sub["rpu"] = ln_sub["reads"] / ln_sub["umis"].clip(lower=1)
                else:
                    ln_sub = pd.DataFrame(columns=["cb", "umis", "reads", "rpu"])

                ln_sum, ln_post = fit_rpu_mixture_model(
                    sample=s.sample,
                    cell_sub_df=ln_sub,
                    enabled=not args.disable_rpu_gmm,
                    min_median_rpu=args.rpu_gmm_min_median,
                    min_cells=args.rpu_gmm_min_cells,
                    min_umis=args.rpu_gmm_min_umis,
                    posterior_thresh=args.rpu_gmm_posterior,
                )
                ln_row = dict(ln_sum)
                ln_row["lane"] = ln
                sample_lane_gmm_rows.append(ln_row)
                rpu_gmm_lane_summaries.append(ln_row)
                if ln_sum["model_status"] in ("bimodal_active", "bimodal_low_anchor"):
                    active_lanes.append(ln)
                for cb, (pl, fl) in ln_post.items():
                    prev_pl, prev_fl, prev_lns = merged_gmm_post.get(cb, (0.0, False, set()))
                    if fl:
                        prev_lns.add(ln)
                    merged_gmm_post[cb] = (max(prev_pl, pl), prev_fl or fl, prev_lns)

            # Summarize sample-level row (1 row per sample for backward compatibility):
            # pick the active lane with highest n_gmm_low_cells, or highest n_cells_modeled if none active
            active_rows = [r for r in sample_lane_gmm_rows if r["model_status"] in ("bimodal_active", "bimodal_low_anchor")]
            rep_row = (
                max(active_rows, key=lambda r: (r["n_gmm_low_cells"], r["n_cells_modeled"]))
                if active_rows
                else max(sample_lane_gmm_rows, key=lambda r: r["n_cells_modeled"])
            )
            gmm_sum = {k: v for k, v in rep_row.items() if k != "lane"}
            gmm_sum["n_cells_total"] = int(len(cell_sub))
            gmm_sum["n_gmm_low_cells"] = int(sum(1 for _, (_, fl, _) in merged_gmm_post.items() if fl))
            gmm_sum["lanes_modeled"] = ",".join(uniq_lanes)
            gmm_sum["active_gmm_lanes"] = ",".join(active_lanes)
            rpu_gmm_summaries.append(gmm_sum)
            rpu_gmm_summary_by_sample[s.sample] = gmm_sum

        rpu_gmm_post_by_sample[s.sample] = merged_gmm_post

        merge_pairs_inputs_rows.append(
            {
                "sample": s.sample,
                "family": s.family,
                "shard_bin": str(shard_bin_by_sample[s.sample]),
                "barcode_file": str(anc_path),
            }
        )
        merge_purge_inputs_rows.append(
            {
                "sample": s.sample,
                "family": s.family,
                "shard_bin": str(shard_bin_by_sample[s.sample]),
                "barcode_file": filt_file_str,
            }
        )

    pairs_inputs_tsv = work_dir / "merge_pairs_inputs.tsv"
    purge_inputs_tsv = work_dir / "merge_purge_inputs.tsv"
    pd.DataFrame(merge_pairs_inputs_rows).to_csv(pairs_inputs_tsv, sep="\t", index=False)
    pd.DataFrame(merge_purge_inputs_rows).to_csv(purge_inputs_tsv, sep="\t", index=False)

    # -------------------------------------------------------------------------
    # Stage 2: C++ K-way External Merge Sort Pair Linkage (`merge-pairs`, TODO 6)
    # -------------------------------------------------------------------------
    pair_raw_tsv = work_dir / "pair_raw.tsv"
    anchor_counts_tsv = work_dir / "anchor_lane_counts.tsv"
    subprocess.run(
        [
            str(engine),
            "merge-pairs",
            "--inputs",
            str(pairs_inputs_tsv),
            "--out-pairs",
            str(pair_raw_tsv),
            "--out-anchor-counts",
            str(anchor_counts_tsv),
        ],
        check=True,
    )

    anc_df = pd.read_csv(anchor_counts_tsv, sep="\t", dtype={"sample": str, "lane": str, "anchor_molecules": np.int64})
    src_anchor_by_sample_lane: Dict[Tuple[str, str], int] = {
        (r["sample"], r["lane"]): int(r["anchor_molecules"]) for _, r in anc_df.iterrows()
    }

    raw_pairs_df = pd.read_csv(
        pair_raw_tsv,
        sep="\t",
        dtype={"lane": str, "source_sample": str, "receiver_sample": str},
    )

    pair_rows: List[dict] = []
    linked_lanes_sample_pair: Set[Tuple[str, str, str]] = set()
    for _, r in raw_pairs_df.iterrows():
        lane = str(r["lane"])
        s_src = str(r["source_sample"])
        s_dst = str(r["receiver_sample"])
        f_src = spec_by_sample[s_src].family
        f_dst = spec_by_sample[s_dst].family
        same_family = f_src == f_dst

        n_src_anchor_lane = src_anchor_by_sample_lane.get((s_src, lane), 0)
        hits_total = int(r["shared_anchor_molecules"])
        hits_src_gt_dst = int(r["shared_src_dominant_molecules"])
        shared_cells = int(r["shared_distinct_barcodes"])
        shared_genes = int(r["shared_distinct_genes"])
        med_ratio = float(r["median_src_to_dst_read_ratio"])
        pct_of_src_lane = (100.0 * hits_total / n_src_anchor_lane) if n_src_anchor_lane > 0 else 0.0

        f_cbs_a = filtered_cbs_by_sample.get(s_src) or anchor_cbs_by_sample[s_src]
        f_cbs_b = filtered_cbs_by_sample.get(s_dst) or anchor_cbs_by_sample[s_dst]
        bc_ov_pct = 100.0 * len(f_cbs_a & f_cbs_b) / max(1, min(len(f_cbs_a), len(f_cbs_b)))
        a_cbs_a = anchor_cbs_by_sample[s_src]
        a_cbs_b = anchor_cbs_by_sample[s_dst]
        anc_bc_ov_pct = 100.0 * len(a_cbs_a & a_cbs_b) / max(1, min(len(a_cbs_a), len(a_cbs_b)))

        suspect_same_capture = (
            (not same_family)
            and (anc_bc_ov_pct >= 40.0)
            and (0.4 <= med_ratio <= 2.5)
            and (pct_of_src_lane >= 10.0)
        )
        pass_pct_gate = (
            (pct_of_src_lane >= args.min_pair_pct)
            and (hits_total >= args.min_pair_hits)
            and (shared_cells >= args.min_pair_cells)
            and (shared_genes >= args.min_pair_genes)
        )
        pass_abs_gate = (
            (args.min_pair_abs_hits > 0)
            and (hits_total >= args.min_pair_abs_hits)
            and (shared_cells >= max(args.min_pair_cells, 50))
            and (shared_genes >= max(args.min_pair_genes, 20))
        )
        is_linked = (not same_family) and (pass_pct_gate or pass_abs_gate)
        if is_linked:
            a, b = (s_src, s_dst) if s_src < s_dst else (s_dst, s_src)
            linked_lanes_sample_pair.add((lane, a, b))

        pair_rows.append(
            {
                "lane": lane,
                "source_sample": s_src,
                "source_family": f_src,
                "receiver_sample": s_dst,
                "receiver_family": f_dst,
                "same_family": same_family,
                "source_lane_anchor_molecules": n_src_anchor_lane,
                "shared_anchor_molecules": hits_total,
                "shared_src_dominant_molecules": hits_src_gt_dst,
                "shared_pct_of_source_lane": round(pct_of_src_lane, 4),
                "shared_distinct_barcodes": shared_cells,
                "shared_distinct_genes": shared_genes,
                "median_src_to_dst_read_ratio": round(med_ratio, 3),
                "filtered_barcode_overlap_pct": round(bc_ov_pct, 3),
                "is_linked_contamination_pair": is_linked,
                "same_capture_suspect_warning": suspect_same_capture,
            }
        )

    pair_df = pd.DataFrame(
        pair_rows,
        columns=[
            "lane",
            "source_sample",
            "source_family",
            "receiver_sample",
            "receiver_family",
            "same_family",
            "source_lane_anchor_molecules",
            "shared_anchor_molecules",
            "shared_src_dominant_molecules",
            "shared_pct_of_source_lane",
            "shared_distinct_barcodes",
            "shared_distinct_genes",
            "median_src_to_dst_read_ratio",
            "filtered_barcode_overlap_pct",
            "is_linked_contamination_pair",
            "same_capture_suspect_warning",
        ],
    )
    if not pair_df.empty:
        pair_df = pair_df.sort_values(
            ["is_linked_contamination_pair", "shared_pct_of_source_lane", "shared_anchor_molecules"],
            ascending=[False, False, False],
        )
    pair_df.to_csv(audit_dir / "pair_linkage.tsv", sep="\t", index=False)

    # P0 safety guard: block catastrophic mutual purging when undeclared same-capture dual libraries
    # share the same physical lane without a shared `family` value in manifest.tsv.
    suspect_rows = pair_df[pair_df["same_capture_suspect_warning"] == True] if not pair_df.empty else pd.DataFrame()
    if not suspect_rows.empty and not args.allow_suspect_same_capture:
        suspect_pairs = sorted(
            {
                f"{r['lane']}:{min(r['source_sample'], r['receiver_sample'])}<->{max(r['source_sample'], r['receiver_sample'])}"
                f" (bc_ov={r['filtered_barcode_overlap_pct']}%, med_ratio={r['median_src_to_dst_read_ratio']}, shared={r['shared_pct_of_source_lane']}%)"
                for _, r in suspect_rows.iterrows()
            }
        )
        raise RuntimeError(
            "Detected suspected undeclared same-capture/replicate library pair(s) with different `family` values:\n  - "
            + "\n  - ".join(suspect_pairs)
            + "\nAssign these samples the same `family` in manifest.tsv to prevent mutual deletion of real molecules "
            "(or pass --allow-suspect-same-capture if you explicitly intend to purge between them). "
            f"Full details written to: {audit_dir / 'pair_linkage.tsv'}"
        )

    linked_tsv = work_dir / "linked_pairs.tsv"
    with open(linked_tsv, "w") as lf:
        lf.write("lane\tsample_a\tsample_b\n")
        for lane, sa, sb in sorted(linked_lanes_sample_pair):
            lf.write(f"{lane}\t{sa}\t{sb}\n")

    # -------------------------------------------------------------------------
    # Stage 3: C++ K-way Streaming Ownership & Purge Resolution (`merge-purge`)
    # -------------------------------------------------------------------------
    merge_purge_cmd = [
        str(engine),
        "merge-purge",
        "--inputs",
        str(purge_inputs_tsv),
        "--linked-pairs",
        str(linked_tsv),
        "--out-dir",
        str(out_dir),
        "--ownership-mode",
        args.ownership_mode,
        "--dominance-frac",
        str(args.dominance_frac),
        "--intron-flank",
        str(args.intron_flank),
    ]
    if args.write_molecule_audit:
        merge_purge_cmd.append("--write-molecule-audit")
    subprocess.run(merge_purge_cmd, check=True)

    lane_purge_df = pd.read_csv(
        work_dir / "sample_lane_purge_stats.tsv",
        sep="\t",
        dtype={"sample": str, "lane": str, "total_molecules": np.int64, "purged_molecules": np.int64, "purged_reads": np.int64},
    )
    cell_purge_df = pd.read_csv(
        work_dir / "cell_purge_stats.tsv",
        sep="\t",
        dtype={"sample": str, "lane": str, "cb": str, "purged_umis": np.int64, "purged_reads": np.int64, "owner_fam_counts": str},
    ).fillna("")

    # -------------------------------------------------------------------------
    # Stage 4: Barcode-level Classification + TODO 1 Lane-Scoped Purge + TODO 2 GMM
    # -------------------------------------------------------------------------
    # Index cell_purge_df by (sample, cb) and (sample, lane, cb)
    cp_by_sample_cb: Dict[Tuple[str, str], Tuple[int, int, Dict[str, int], Set[str]]] = {}
    cp_by_sample_lane_cb: Dict[Tuple[str, str, str], int] = {}
    for _, r in cell_purge_df.iterrows():
        sname = str(r["sample"])
        lane = str(r["lane"])
        cb = str(r["cb"])
        pu = int(r["purged_umis"])
        pr = int(r["purged_reads"])
        ofc_str = str(r["owner_fam_counts"])
        cp_by_sample_lane_cb[(sname, lane, cb)] = pu

        cur_u, cur_r, fam_cnts, lanes_set = cp_by_sample_cb.get((sname, cb), (0, 0, defaultdict(int), set()))
        cur_u += pu
        cur_r += pr
        if pu > 0:
            lanes_set.add(lane)
        if ofc_str:
            for item in ofc_str.split(";"):
                if ":" in item:
                    fn, fc = item.rsplit(":", 1)
                    fam_cnts[fn] += int(fc)
        cp_by_sample_cb[(sname, cb)] = (cur_u, cur_r, fam_cnts, lanes_set)

    barcode_audit_rows: List[dict] = []
    # Whole-barcode drops for matrices (`filtered_clean`, and `raw_clean` only if explicitly forced)
    drop_matrix_barcodes_by_sample: Dict[str, Set[str]] = defaultdict(set)
    # Lane-scoped `(lane, cb)` drops for BAM (`TODO 1`: protects clean lanes on multi-lane samples!)
    drop_bam_lane_barcodes_by_sample: Dict[str, Set[Tuple[str, str]]] = defaultdict(set)

    want_bam_foreign_drop = args.drop_foreign_barcodes or args.purge_foreign_barcodes_in_bam
    want_mat_foreign_drop = args.drop_foreign_barcodes
    want_untraced_gmm_drop = args.drop_untraced_low_rpu_barcodes or args.drop_thirdparty_union
    want_snp_only_drop = args.drop_snp_flagged or args.drop_thirdparty_union
    want_joint_and_drop = bool(args.drop_thirdparty_joint)
    want_rescue_host = bool(args.rescue_snp_host)
    if want_rescue_host and not args.enable_t4_snp:
        raise SystemExit("--rescue-snp-host requires --enable-t4-snp")

    # Lane-specific RPU shallow cutoff (prevents comparing a shallow supplemental lane's RPU
    # against a deep sibling lane's sample-level cutoff on multi-lane samples!)
    lane_cut_rpu_by_sample_lane: Dict[Tuple[str, str], float] = {}
    for _lr in rpu_gmm_lane_summaries:
        _sn = str(_lr.get("sample", ""))
        _ln = str(_lr.get("lane", ""))
        _q90 = float(_lr.get("q90_rpu", 0.0))
        if _sn and _ln:
            lane_cut_rpu_by_sample_lane[(_sn, _ln)] = (
                max(5.0, min(10.0, 0.25 * _q90)) if _q90 >= 8.0 else 0.0
            )

    # v0.4.0 Stage 4a: Optional T4 exonic SNP 2-pass third-party genotyping (parallel across samples)
    snp_summary_by_sample: Dict[str, dict] = {}
    snp_per_cell_by_sample: Dict[str, Dict[str, dict]] = {}
    host_geno_by_sample: Dict[str, Dict[Tuple[str, int], int]] = {}
    is_genetic_cross_donor: Dict[Tuple[str, str], bool] = {}

    if args.enable_t4_snp:
        t4_vcf = args.t4_vcf if args.t4_vcf is not None else DEFAULT_T4_VCF
        t4_bin = ensure_t4_compiled(args.htslib_prefix)

        def _score_snp_one(spec: SampleSpec) -> Tuple[str, dict, Dict[str, dict]]:
            cell_tot = cell_tot_df_by_sample[spec.sample]
            if cell_tot.empty:
                return spec.sample, {"sample": spec.sample, "snp_status": "empty", "n_cells": 0, "n_snp_flagged": 0}, {}
            filt_cbs = filtered_cbs_by_sample[spec.sample]
            sub_df = cell_tot[cell_tot["cb"].isin(filt_cbs)].copy() if filt_cbs is not None else cell_tot[cell_tot["umis"] >= 3].copy()
            if sub_df.empty:
                return spec.sample, {"sample": spec.sample, "snp_status": "empty", "n_cells": 0, "n_snp_flagged": 0}, {}
            sub_df["rpu"] = sub_df["reads"] / sub_df["umis"].clip(lower=1)
            # Map normalized cb back to exact BAM cb from filtered_matrix_dir if available
            cb_map: Dict[str, str] = {}
            if spec.filtered_matrix_dir and spec.filtered_matrix_dir.exists():
                orig_bcs, norm_bcs = load_barcodes_list(spec.filtered_matrix_dir)
                cb_map = dict(zip(norm_bcs, orig_bcs))
            gmm_post_s = rpu_gmm_post_by_sample.get(spec.sample, {})
            rpu_flagged = {cb for cb, (_, fl, _) in gmm_post_s.items() if fl}

            # Pre-identify Stage 3 traceable_foreign_barcode cells so that:
            #   1) Pass 1 host consensus seed excludes both RPU-flagged and known traceable-foreign cells;
            #   2) `t4_fast_pileup` skips Stage 3 purged molecules ONLY for non-traceable host cells,
            #      preventing 10-16% traced cross-talk from causing SNP false positives on true host cells
            #      while preserving independent SNP cross-validation on traceable_foreign_barcode cells;
            #   3) When `--rescue-snp-host` is enabled, shadow residual columns score post-purge residual
            #      molecules of candidate cells in the exact same single BAM pass (zero extra I/O).
            _, cut_rpu_s = rpu_meta_by_sample[spec.sample]
            known_traced_foreign: Set[str] = set()
            host_with_purged: Set[str] = set()
            rescue_cand_cbs: List[str] = []
            for cb_v, u_v, rpu_v in zip(sub_df["cb"], sub_df["umis"], sub_df["rpu"]):
                cb_s = str(cb_v)
                pu_s, _, fam_c_s, _ = cp_by_sample_cb.get((spec.sample, cb_s), (0, 0, {}, set()))
                if pu_s <= 0:
                    continue
                pfrac_s = pu_s / max(1, int(u_v))
                top_src_u = max(fam_c_s.values()) if fam_c_s else 0
                is_sh_s = (cut_rpu_s > 0.0) and (float(rpu_v) < cut_rpu_s)
                if (pfrac_s >= 0.20 and pu_s >= 2) or (pfrac_s >= 0.10 and top_src_u >= 5 and is_sh_s):
                    known_traced_foreign.add(cb_s)
                    if (
                        want_rescue_host
                        and cb_s not in rpu_flagged
                        and (int(u_v) - pu_s) >= args.rescue_min_clean_umis
                        and any(fc > 0 for fc in fam_c_s.values())
                    ):
                        rescue_cand_cbs.append(cb_s)
                else:
                    host_with_purged.add(cb_s)

            seed_excl_cbs = rpu_flagged | known_traced_foreign
            excl_mol_tmp: Optional[Path] = None
            rescue_excl_mol_tmp: Optional[Path] = None
            rescue_cand_set = set(rescue_cand_cbs)
            purge_mol_src = samples_out_dir / spec.sample / "purge_molecules.tsv"
            try:
                if (host_with_purged or rescue_cand_set) and purge_mol_src.exists():
                    n_excl = 0
                    n_rexcl = 0
                    fout_h = None
                    fout_r = None
                    if host_with_purged:
                        excl_mol_tmp = work_dir / f"{spec.sample}.t4_excl_host_mols.tsv"
                        fout_h = open(excl_mol_tmp, "w")
                    if rescue_cand_set:
                        rescue_excl_mol_tmp = work_dir / f"{spec.sample}.t4_excl_rescue_mols.tsv"
                        fout_r = open(rescue_excl_mol_tmp, "w")
                    try:
                        with open(purge_mol_src, "r") as fin:
                            hdr_line = fin.readline()
                            if fout_h is not None:
                                fout_h.write(hdr_line)
                            if fout_r is not None:
                                fout_r.write(hdr_line)
                            for line in fin:
                                p1 = line.find("\t")
                                if p1 < 0:
                                    continue
                                p2 = line.find("\t", p1 + 1)
                                if p2 < 0:
                                    continue
                                cb_tok = line[p1 + 1:p2]
                                if fout_h is not None and cb_tok in host_with_purged:
                                    fout_h.write(line)
                                    n_excl += 1
                                elif fout_r is not None and cb_tok in rescue_cand_set:
                                    fout_r.write(line)
                                    n_rexcl += 1
                    finally:
                        if fout_h is not None:
                            fout_h.close()
                        if fout_r is not None:
                            fout_r.close()
                    if excl_mol_tmp is not None and n_excl == 0:
                        excl_mol_tmp.unlink(missing_ok=True)
                        excl_mol_tmp = None
                    if rescue_excl_mol_tmp is not None and n_rexcl == 0:
                        rescue_excl_mol_tmp.unlink(missing_ok=True)
                        rescue_excl_mol_tmp = None

                gmm_status_s = str(rpu_gmm_summary_by_sample.get(spec.sample, {}).get("model_status", ""))
                rpu_gmm_active_s = gmm_status_s in ("bimodal_active", "bimodal_low_anchor")
                s_sum, s_cells = run_t4_snp_for_sample(
                    sample=spec.sample,
                    bam_path=spec.bam,
                    cell_df=sub_df[["cb", "umis", "rpu"]],
                    bam_cb_map=cb_map,
                    rpu_flagged_cbs=seed_excl_cbs if seed_excl_cbs else None,
                    rpu_gmm_active=rpu_gmm_active_s,
                    t4_vcf=t4_vcf,
                    t4_bin=t4_bin,
                    threads=args.scan_threads,
                    llr_thresh=args.snp_llr_thresh,
                    disc_thresh=args.snp_disc_thresh,
                    min_hom_sites=args.snp_min_hom_sites,
                    min_site_vaf=args.snp_min_site_vaf,
                    exclude_molecules_tsv=excl_mol_tmp,
                    rescue_cbs=rescue_cand_cbs if rescue_cand_cbs else None,
                    rescue_exclude_molecules_tsv=rescue_excl_mol_tmp,
                )
            finally:
                if excl_mol_tmp is not None and excl_mol_tmp.exists():
                    excl_mol_tmp.unlink(missing_ok=True)
                if rescue_excl_mol_tmp is not None and rescue_excl_mol_tmp.exists():
                    rescue_excl_mol_tmp.unlink(missing_ok=True)
            return spec.sample, s_sum, s_cells

        with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
            futs = [pool.submit(_score_snp_one, s) for s in specs]
            for fut in concurrent.futures.as_completed(futs):
                sn, s_sum, s_cells = fut.result()
                host_geno_by_sample[sn] = s_sum.pop("_host_hom_genotypes", {})
                snp_summary_by_sample[sn] = s_sum
                snp_per_cell_by_sample[sn] = s_cells
        snp_sum_rows = [snp_summary_by_sample[s.sample] for s in specs if s.sample in snp_summary_by_sample]
        pd.DataFrame(snp_sum_rows).to_csv(audit_dir / "snp_thirdparty_summary.tsv", sep="\t", index=False)

        # Pure BAM-derived pairwise genetic donor concordance (zero patient ID / external metadata!)
        # For each family, use the sample with the largest homozygous host T4 SNP map as representative.
        host_geno_by_family: Dict[str, Dict[Tuple[str, int], int]] = {}
        for sp in specs:
            gmap = host_geno_by_sample.get(sp.sample, {})
            if len(gmap) > len(host_geno_by_family.get(sp.family, {})):
                host_geno_by_family[sp.family] = gmap

        if len(specs) >= 2:
            conc_rows: List[dict] = []
            for i in range(len(specs)):
                for j in range(i + 1, len(specs)):
                    sa, sb = specs[i], specs[j]
                    cmp_res = compare_host_genotypes(
                        host_geno_by_sample.get(sa.sample, {}),
                        host_geno_by_sample.get(sb.sample, {}),
                        min_shared_hom=args.rescue_min_shared_hom_snps,
                        cross_donor_opp_rate=args.rescue_cross_donor_opp_rate,
                    )
                    conc_rows.append(
                        {
                            "sample_a": sa.sample,
                            "family_a": sa.family,
                            "sample_b": sb.sample,
                            "family_b": sb.family,
                            **cmp_res,
                        }
                    )
            pd.DataFrame(conc_rows).to_csv(audit_dir / "sample_genotype_concordance.tsv", sep="\t", index=False)

        for sp in specs:
            g_host = host_geno_by_sample.get(sp.sample, {})
            for src_fam, g_src in host_geno_by_family.items():
                if src_fam == sp.family:
                    is_genetic_cross_donor[(sp.sample, src_fam)] = False
                    continue
                cmp_sf = compare_host_genotypes(
                    g_host,
                    g_src,
                    min_shared_hom=args.rescue_min_shared_hom_snps,
                    cross_donor_opp_rate=args.rescue_cross_donor_opp_rate,
                )
                is_genetic_cross_donor[(sp.sample, src_fam)] = (cmp_sf["inferred_donor_relation"] == "cross_donor")
        host_geno_by_sample.clear()
        host_geno_by_family.clear()

    def _all_traced_sources_genetic_cross_donor(host_sample: str, fam_cnts_map: Dict[str, int]) -> bool:
        pos_fams = [fn for fn, fc in fam_cnts_map.items() if fc > 0]
        if not pos_fams:
            return False
        return all(is_genetic_cross_donor.get((host_sample, fn), False) for fn in pos_fams)

    rescued_count_by_sample: Dict[str, int] = defaultdict(int)
    gmm_guarded_count_by_sample: Dict[str, int] = defaultdict(int)
    snp_drop_aborted_by_sample: Dict[str, bool] = {}
    want_gmm_snp_host_guard = not bool(getattr(args, "no_gmm_snp_host_guard", False))
    gmm_guard_min_hom = int(getattr(args, "gmm_host_guard_min_hom_sites", 50))
    gmm_guard_max_disc = float(getattr(args, "gmm_host_guard_max_disc_rate", 0.02))
    gmm_guard_max_llr = float(getattr(args, "gmm_host_guard_max_llr", -8.0))
    for s in specs:
        cell_tot = cell_tot_df_by_sample[s.sample]
        if cell_tot.empty:
            snp_drop_aborted_by_sample[s.sample] = False
            continue

        filt_cbs = filtered_cbs_by_sample[s.sample]
        med_rpu, cut_rpu = rpu_meta_by_sample[s.sample]
        gmm_sum = rpu_gmm_summary_by_sample[s.sample]
        gmm_post = rpu_gmm_post_by_sample[s.sample]
        rpu_cap = float(gmm_sum.get("effective_rpu_cap", 0.0))

        # Per-sample host-inversion / multi-donor spike-in circuit breaker:
        # Abort single-donor SNP dropping AND disable gmm_snp_host_guard whenever host-consensus
        # inversion is detected or manifest declares `sample_type=spike_in_mixture`.
        s_snp_sum = snp_summary_by_sample.get(s.sample, {})
        inv_detected = bool(s_snp_sum.get("snp_host_inversion_detected", False))
        is_spike_mix = s.sample_type in SPIKE_IN_SAMPLE_TYPES
        snp_drop_aborted = bool((inv_detected or is_spike_mix) and not args.allow_snp_drop_on_inversion)
        # Never trust an inverted or 2-donor-mixture SNP consensus to guard low-RPU ghosts.
        eff_gmm_snp_host_guard = bool(want_gmm_snp_host_guard and not inv_detected and not is_spike_mix)
        if snp_drop_aborted and (inv_detected or args.enable_t4_snp or want_snp_only_drop or want_joint_and_drop):
            reason = "sample_type=" + s.sample_type if is_spike_mix else "host_consensus_inversion"
            disabled_parts = []
            if want_gmm_snp_host_guard:
                disabled_parts.append("gmm_snp_host_guard disabled")
            if want_rescue_host:
                disabled_parts.append("rescue_snp_host disabled")
            guard_note = ("; " + ", ".join(disabled_parts)) if disabled_parts else ""
            print(
                f"[CIRCUIT-BREAKER] {s.sample}: disabling single-donor T4-SNP barcode dropping ({reason}; "
                f"high-RPU SNP-flagged={s_snp_sum.get('n_high_rpu_snp_flagged', 0)}/{s_snp_sum.get('n_high_rpu_cells', 0)}"
                f"{guard_note}). Traceable molecule/barcode cleaning and RPU-GMM remain active.",
                file=sys.stderr,
            )
        elif (inv_detected or is_spike_mix) and want_gmm_snp_host_guard and not eff_gmm_snp_host_guard:
            print(
                f"[CIRCUIT-BREAKER] {s.sample}: disabling gmm_snp_host_guard on inverted/spike-in sample "
                f"(even with --allow-snp-drop-on-inversion).",
                file=sys.stderr,
            )
        snp_drop_aborted_by_sample[s.sample] = snp_drop_aborted
        if s.sample in snp_summary_by_sample:
            snp_summary_by_sample[s.sample]["sample_type"] = s.sample_type
            snp_summary_by_sample[s.sample]["snp_drop_aborted_host_inversion"] = bool(snp_drop_aborted)

        # Build Stage 4 audit barcode universe:
        #   - all STARsolo `filtered` barcodes (or `umis >= 3` when filtered_matrix_dir is absent), PLUS
        #   - all non-filtered `raw` barcodes that received >= `min_raw_audit_purged_umis` (default 2)
        #     purged molecules — closing the CellBender rescue blind spot for low-UMI foreign droplets!
        raw_purged_cbs = {
            cb for (sname, cb), (pu, _, _, _) in cp_by_sample_cb.items()
            if sname == s.sample and pu >= args.min_raw_audit_purged_umis
        }
        if filt_cbs is not None:
            audit_cbs = filt_cbs | raw_purged_cbs
            audit_df = cell_tot[cell_tot["cb"].isin(audit_cbs)].copy()
        else:
            audit_df = cell_tot[(cell_tot["umis"] >= 3) | (cell_tot["cb"].isin(raw_purged_cbs))].copy()

        if audit_df.empty:
            continue
        audit_df["rpu"] = audit_df["reads"] / audit_df["umis"].clip(lower=1)

        # Per-(cb) -> list of (lane, umis, reads) for TODO 1 lane-scoped purging
        cs_lane_df = cell_lane_df_by_sample[s.sample]
        cb_lanes_map: Dict[str, List[Tuple[str, int, int]]] = defaultdict(list)
        for lane, cb, u, r in zip(cs_lane_df["lane"], cs_lane_df["cb"], cs_lane_df["umis"], cs_lane_df["reads"]):
            cb_lanes_map[str(cb)].append((str(lane), int(u), int(r)))

        n_untraced_gmm_for_sample = 0
        n_rescued_for_sample = 0
        n_gmm_guarded_for_sample = 0

        for cb_val, n_umis_v, n_reads_v, rpu_v in zip(
            audit_df["cb"], audit_df["umis"], audit_df["reads"], audit_df["rpu"]
        ):
            cb = str(cb_val)
            n_umis = int(n_umis_v)
            n_reads = int(n_reads_v)
            rpu = float(rpu_v)
            in_filtered = True if (filt_cbs is None) else (cb in filt_cbs)

            n_purged_umis, n_purged_reads, fam_cnts, purged_lanes = cp_by_sample_cb.get(
                (s.sample, cb), (0, 0, {}, set())
            )
            purged_umi_frac = n_purged_umis / max(1, n_umis)

            top_src_fam = ""
            top_src_umis = 0
            if fam_cnts:
                top_src_fam, top_src_umis = max(fam_cnts.items(), key=lambda kv: (kv[1], kv[0]))

            is_shallow = (cut_rpu > 0.0) and (rpu < cut_rpu)
            post_low, gmm_flag, gmm_lanes = gmm_post.get(cb, (0.0, False, set()))
            # Restrict unsupervised RPU-GMM flagging to filtered cells so raw ambient droplets stay 0 FP
            if not in_filtered:
                gmm_flag = False
                gmm_lanes = set()

            snp_info = snp_per_cell_by_sample.get(s.sample, {}).get(cb, {})
            snp_n_hom = int(snp_info.get("snp_n_hom_sites", 0))
            snp_n_disc = int(snp_info.get("snp_n_disc_sites", 0))
            snp_disc_rate = float(snp_info.get("snp_disc_rate", 0.0))
            snp_llr = float(snp_info.get("snp_llr", 0.0))
            snp_flag = bool(snp_info.get("snp_foreign_flag", False)) if in_filtered else False
            resid_snp_n_hom = int(snp_info.get("resid_snp_n_hom_sites", 0))
            resid_snp_n_disc = int(snp_info.get("resid_snp_n_disc_sites", 0))
            resid_snp_disc_rate = float(snp_info.get("resid_snp_disc_rate", 0.0))
            resid_snp_llr = float(snp_info.get("resid_snp_llr", 0.0))

            # v0.4.1: Strong host-genotype guard for untraced RPU-GMM cells.
            # When T4 SNP genotyping is active and proves a cell is strongly host-genotyped
            # (e.g. >=50 host-hom sites, <=2% mismatch, LLR<=-8; >2980:1 Bayes odds for host),
            # do not blindly drop an UNTRACED low-RPU cell solely on RPU-GMM; retain and mark
            # `keep_low_rpu_host_review` instead (never overrides traceable_foreign_barcode or snp_flag).
            gmm_host_guarded = False

            if (purged_umi_frac >= 0.20 and n_purged_umis >= 2) or (
                purged_umi_frac >= 0.10 and top_src_umis >= 5 and is_shallow
            ):
                bclass = "traceable_foreign_barcode"
                rec_action = "drop_traceable_foreign"
            elif n_purged_umis > 0:
                bclass = "has_foreign_molecules"
                if gmm_flag and snp_flag:
                    if snp_drop_aborted:
                        rec_action = "drop_untraced_low_rpu_gmm" if want_untraced_gmm_drop else "review_low_rpu_snp_aborted"
                    else:
                        rec_action = "drop_untraced_joint_rpu_snp"
                elif snp_flag:
                    rec_action = "review_snp_inversion_aborted" if snp_drop_aborted else "drop_untraced_snp_foreign"
                elif gmm_flag:
                    if (
                        eff_gmm_snp_host_guard
                        and in_filtered
                        and snp_n_hom >= gmm_guard_min_hom
                        and snp_disc_rate <= gmm_guard_max_disc
                        and snp_llr <= gmm_guard_max_llr
                    ):
                        gmm_host_guarded = True
                        n_gmm_guarded_for_sample += 1
                        rec_action = "keep_low_rpu_host_review"
                    elif snp_drop_aborted and not want_untraced_gmm_drop:
                        rec_action = "review_low_rpu_snp_aborted"
                    else:
                        rec_action = "drop_untraced_low_rpu_gmm"
                else:
                    rec_action = "keep"
            elif is_shallow or gmm_flag or snp_flag:
                bclass = "snp_untraced_foreign" if (snp_flag and not is_shallow and not gmm_flag) else "low_depth_untraced"
                if gmm_flag and snp_flag:
                    if snp_drop_aborted:
                        rec_action = "drop_untraced_low_rpu_gmm" if want_untraced_gmm_drop else "review_low_rpu_snp_aborted"
                    else:
                        rec_action = "drop_untraced_joint_rpu_snp"
                    n_untraced_gmm_for_sample += 1
                elif snp_flag:
                    rec_action = "review_snp_inversion_aborted" if snp_drop_aborted else "drop_untraced_snp_foreign"
                elif gmm_flag:
                    if (
                        eff_gmm_snp_host_guard
                        and in_filtered
                        and snp_n_hom >= gmm_guard_min_hom
                        and snp_disc_rate <= gmm_guard_max_disc
                        and snp_llr <= gmm_guard_max_llr
                    ):
                        gmm_host_guarded = True
                        n_gmm_guarded_for_sample += 1
                        rec_action = "keep_low_rpu_host_review"
                    else:
                        rec_action = (
                            "review_low_rpu_snp_aborted"
                            if (snp_drop_aborted and not want_untraced_gmm_drop)
                            else "drop_untraced_low_rpu_gmm"
                        )
                        n_untraced_gmm_for_sample += 1
                else:
                    rec_action = "review_low_depth"
            else:
                bclass = "clean"
                rec_action = "keep"

            # `thirdparty_joint_flag` is strict intersection (AND); `thirdparty_union_flag` is OR.
            tp_joint_flag = bool((gmm_flag and not gmm_host_guarded) and snp_flag)
            tp_union_flag = bool((gmm_flag and not gmm_host_guarded) or snp_flag)

            # Optional host rescue: traceable-foreign by molecule share, but post-purge residual
            # molecules (excluding Stage 3 traced molecules) are strongly host-genotyped against
            # Pass-2 host consensus, AND every traced source family is genetically verified cross-donor
            # directly from BAM T4 consensus genotypes (zero patient ID / external metadata required).
            snp_host_rescued = False
            if (
                bclass == "traceable_foreign_barcode"
                and want_rescue_host
                and not inv_detected
                and not is_spike_mix
                and in_filtered
                and not gmm_flag
                and resid_snp_n_hom >= args.rescue_min_hom_sites
                and resid_snp_llr <= args.rescue_max_llr
                and resid_snp_disc_rate <= args.rescue_max_disc_rate
                and (n_umis - n_purged_umis) >= args.rescue_min_clean_umis
                and _all_traced_sources_genetic_cross_donor(s.sample, fam_cnts)
            ):
                snp_host_rescued = True
                n_rescued_for_sample += 1
                rec_action = "keep_snp_host_rescued"

            # Determine contaminated physical lane(s) for TODO 1 lane-scoped BAM purging.
            # Evaluate traceable-foreign, RPU-GMM, and T4-SNP drop rules independently so enabling
            # `--drop-thirdparty-joint` without `--drop-foreign-barcodes` never skips dual-flagged cells,
            # and keep non-filtered raw ambient droplets out of whole-barcode BAM purging so `raw_clean/`
            # preserves the empty-droplet background plateau for CellBender.
            cb_lane_entries = cb_lanes_map.get(cb, [])
            contam_lanes: Set[str] = set(purged_lanes)

            if bclass == "traceable_foreign_barcode" and not snp_host_rescued:
                for ln, lu, lr in cb_lane_entries:
                    lrpu = lr / max(1, lu)
                    ln_cut = lane_cut_rpu_by_sample_lane.get((s.sample, ln), 0.0)
                    if cp_by_sample_lane_cb.get((s.sample, ln, cb), 0) > 0:
                        contam_lanes.add(ln)
                    elif ln_cut > 0.0 and lrpu < ln_cut:
                        contam_lanes.add(ln)
                    elif len(cb_lane_entries) == 1:
                        contam_lanes.add(ln)
                if want_bam_foreign_drop and in_filtered:
                    for ln in contam_lanes:
                        drop_bam_lane_barcodes_by_sample[s.sample].add((ln, cb))
                if want_mat_foreign_drop and in_filtered:
                    clean_native_umis = sum(lu for ln, lu, lr in cb_lane_entries if ln not in contam_lanes)
                    has_clean_native_cell = (clean_native_umis >= 200) and (clean_native_umis >= 0.50 * n_umis)
                    if not has_clean_native_cell:
                        drop_matrix_barcodes_by_sample[s.sample].add(cb)

            if gmm_flag and want_untraced_gmm_drop and not gmm_host_guarded:
                gmm_drop_lanes: Set[str] = set()
                if gmm_lanes:
                    gmm_drop_lanes.update(gmm_lanes)
                else:
                    for ln, lu, lr in cb_lane_entries:
                        lrpu = lr / max(1, lu)
                        if (rpu_cap > 0.0 and lrpu <= rpu_cap) or len(cb_lane_entries) == 1:
                            gmm_drop_lanes.add(ln)
                for ln in gmm_drop_lanes:
                    contam_lanes.add(ln)
                    drop_bam_lane_barcodes_by_sample[s.sample].add((ln, cb))
                clean_native_umis = sum(lu for ln, lu, lr in cb_lane_entries if ln not in contam_lanes)
                has_clean_native_cell = (clean_native_umis >= 200) and (clean_native_umis >= 0.50 * n_umis)
                if not has_clean_native_cell:
                    drop_matrix_barcodes_by_sample[s.sample].add(cb)

            # Strict joint intersection drop (`--drop-thirdparty-joint`): BOTH unguarded RPU-GMM AND T4-SNP
            if tp_joint_flag and want_joint_and_drop and not snp_drop_aborted and not snp_host_rescued:
                joint_drop_lanes: Set[str] = set()
                if gmm_lanes:
                    joint_drop_lanes.update(gmm_lanes)
                elif bclass == "traceable_foreign_barcode" and contam_lanes:
                    joint_drop_lanes.update(contam_lanes)
                else:
                    joint_drop_lanes = {ln for ln, _, _ in cb_lane_entries}
                for ln in joint_drop_lanes:
                    contam_lanes.add(ln)
                    drop_bam_lane_barcodes_by_sample[s.sample].add((ln, cb))
                clean_native_umis = sum(lu for ln, lu, lr in cb_lane_entries if ln not in contam_lanes)
                has_clean_native_cell = (clean_native_umis >= 200) and (clean_native_umis >= 0.50 * n_umis)
                if not has_clean_native_cell:
                    drop_matrix_barcodes_by_sample[s.sample].add(cb)

            # Single-signal T4-SNP drop (`--drop-snp-flagged` / `--drop-thirdparty-union`), circuit-breaker protected
            if snp_flag and want_snp_only_drop and not snp_drop_aborted and not snp_host_rescued:
                # Respect lane localization when RPU-GMM or Stage 3 traceable-foreign already isolated
                # the contaminated physical lane(s), so uncontaminated sibling lanes remain protected.
                if gmm_flag and want_untraced_gmm_drop and gmm_lanes:
                    snp_drop_lanes = set(gmm_lanes)
                elif bclass == "traceable_foreign_barcode" and contam_lanes:
                    snp_drop_lanes = set(contam_lanes)
                else:
                    snp_drop_lanes = {ln for ln, _, _ in cb_lane_entries}
                for ln in snp_drop_lanes:
                    contam_lanes.add(ln)
                    drop_bam_lane_barcodes_by_sample[s.sample].add((ln, cb))
                clean_native_umis = sum(lu for ln, lu, lr in cb_lane_entries if ln not in contam_lanes)
                has_clean_native_cell = (clean_native_umis >= 200) and (clean_native_umis >= 0.50 * n_umis)
                if not has_clean_native_cell:
                    drop_matrix_barcodes_by_sample[s.sample].add(cb)

            barcode_audit_rows.append(
                {
                    "sample": s.sample,
                    "family": s.family,
                    "cb": cb,
                    "in_starsolo_filtered": in_filtered,
                    "bam_umis": n_umis,
                    "bam_reads": n_reads,
                    "reads_per_umi": round(rpu, 2),
                    "purged_umis": n_purged_umis,
                    "purged_reads": n_purged_reads,
                    "purged_umi_frac": round(purged_umi_frac, 4),
                    "top_foreign_source_family": top_src_fam,
                    "top_foreign_source_umis": top_src_umis,
                    "rpu_gmm_posterior_low": round(post_low, 6),
                    "rpu_gmm_flag": gmm_flag,
                    "snp_n_hom_sites": snp_n_hom,
                    "snp_n_disc_sites": snp_n_disc,
                    "snp_disc_rate": snp_disc_rate,
                    "snp_llr": snp_llr,
                    "snp_foreign_flag": snp_flag,
                    "resid_snp_n_hom_sites": resid_snp_n_hom,
                    "resid_snp_n_disc_sites": resid_snp_n_disc,
                    "resid_snp_disc_rate": resid_snp_disc_rate,
                    "resid_snp_llr": resid_snp_llr,
                    "thirdparty_joint_flag": tp_joint_flag,
                    "thirdparty_union_flag": tp_union_flag,
                    "snp_drop_aborted_host_inversion": snp_drop_aborted,
                    "gmm_snp_host_guarded": gmm_host_guarded,
                    "snp_host_rescued": snp_host_rescued,
                    "matrix_dropped": cb in drop_matrix_barcodes_by_sample[s.sample],
                    "contaminated_lanes": ",".join(sorted(contam_lanes)),
                    "barcode_status": bclass,
                    "recommended_filter_action": rec_action,
                }
            )

        gmm_sum["n_untraced_low_rpu_cells"] = n_untraced_gmm_for_sample
        gmm_sum["n_gmm_snp_host_guarded_cells"] = n_gmm_guarded_for_sample
        rescued_count_by_sample[s.sample] = n_rescued_for_sample
        gmm_guarded_count_by_sample[s.sample] = n_gmm_guarded_for_sample

    # Rewrite snp_thirdparty_summary.tsv with circuit-breaker fields populated
    if args.enable_t4_snp and snp_summary_by_sample:
        snp_sum_rows = [snp_summary_by_sample[s.sample] for s in specs if s.sample in snp_summary_by_sample]
        pd.DataFrame(snp_sum_rows).to_csv(audit_dir / "snp_thirdparty_summary.tsv", sep="\t", index=False)

    rpu_gmm_df = pd.DataFrame(rpu_gmm_summaries)
    rpu_gmm_df.to_csv(audit_dir / "rpu_mixture_summary.tsv", sep="\t", index=False)
    rpu_gmm_lane_df = pd.DataFrame(rpu_gmm_lane_summaries)
    rpu_gmm_lane_df.to_csv(audit_dir / "rpu_mixture_by_lane.tsv", sep="\t", index=False)

    bc_audit_cols = [
        "sample", "family", "cb", "in_starsolo_filtered", "bam_umis", "bam_reads",
        "reads_per_umi", "purged_umis", "purged_reads", "purged_umi_frac",
        "top_foreign_source_family", "top_foreign_source_umis", "rpu_gmm_posterior_low",
        "rpu_gmm_flag", "snp_n_hom_sites", "snp_n_disc_sites", "snp_disc_rate", "snp_llr",
        "snp_foreign_flag", "resid_snp_n_hom_sites", "resid_snp_n_disc_sites",
        "resid_snp_disc_rate", "resid_snp_llr", "thirdparty_joint_flag", "thirdparty_union_flag",
        "snp_drop_aborted_host_inversion", "gmm_snp_host_guarded",
        "snp_host_rescued", "matrix_dropped", "contaminated_lanes", "barcode_status",
        "recommended_filter_action",
    ]
    bc_audit_df = pd.DataFrame(barcode_audit_rows, columns=bc_audit_cols)
    bc_audit_df.to_csv(audit_dir / "barcode_audit.tsv", sep="\t", index=False)

    # -------------------------------------------------------------------------
    # Stage 5: BAM Filtering (TODO 1 + TODO 5) & Matrix Subtraction (TODO 4)
    # -------------------------------------------------------------------------
    lane_stats_by_sample: Dict[str, pd.DataFrame] = {
        str(sname): grp for sname, grp in lane_purge_df.groupby("sample", sort=False)
    }

    def clean_one_sample(spec: SampleSpec) -> dict:
        s_dir = samples_out_dir / spec.sample
        bam_out_dir = s_dir / "bam"
        mat_out_dir = s_dir / "matrix"
        bam_out_dir.mkdir(parents=True, exist_ok=True)
        mat_out_dir.mkdir(parents=True, exist_ok=True)

        purge_tsv = s_dir / "purge_molecules.tsv"
        purge_deltas_tsv = s_dir / "purge_matrix_deltas.tsv"

        drop_lane_bcs = sorted(drop_bam_lane_barcodes_by_sample.get(spec.sample, set()))
        purge_bc_tsv = s_dir / "purge_lane_barcodes.tsv"
        if drop_lane_bcs:
            with open(purge_bc_tsv, "w") as fb:
                fb.write("lane\tcb\n")
                for ln, cb in drop_lane_bcs:
                    fb.write(f"{ln}\t{cb}\n")
        elif purge_bc_tsv.exists():
            purge_bc_tsv.unlink()

        def run_engine_filter(
            out_bam: Optional[Path],
            stats_json: Path,
            use_target_bed: bool,
            out_read_index: Optional[Path] = None,
        ) -> dict:
            cmd = [
                str(engine),
                "filter",
                "--bam",
                str(spec.bam),
                "--out-bam",
                str(out_bam) if out_bam is not None else "none",
                "--purge-molecules",
                str(purge_tsv),
                "--min-mapq",
                str(args.min_mapq),
                "--stats",
                str(stats_json),
                "--threads",
                str(args.threads),
            ]
            if out_read_index is not None:
                cmd.extend(["--out-read-index", str(out_read_index)])
            if not args.no_purge_intron_linked:
                cmd.append("--purge-intron-linked")
            if drop_lane_bcs:
                cmd.extend(["--purge-barcodes", str(purge_bc_tsv)])
            if use_target_bed and args.target_bed is not None:
                cmd.extend(["--target-bed", str(args.target_bed), "--snp-pad", str(args.snp_pad)])
            subprocess.run(cmd, check=True)
            return json.loads(stats_json.read_text())

        clean_bam_path_str = ""
        snp_bam_path_str = ""
        read_index_path_str = ""
        fstats: dict = {
            "total_in": int(extract_stats_by_sample[spec.sample].get("total_records", 0)),
            "kept_out": 0,
            "skipped_off_target_reads": 0,
            "removed_total": 0,
            "removed_molecule_reads": 0,
            "removed_intron_linked_reads": 0,
            "removed_barcode_reads": 0,
        }
        snp_fstats: dict = {}
        want_recount = (getattr(args, "matrix_mode", "deduct") == "recount") and bool(spec.raw_matrix_dir and spec.raw_matrix_dir.exists())
        if getattr(args, "matrix_mode", "deduct") == "recount" and not want_recount:
            print(
                f"[WARNING] {spec.sample}: --matrix-mode recount requires an existing raw_matrix_dir; "
                f"falling back to deduct mode for any available matrix.",
                file=sys.stderr,
            )
        want_idx = args.write_read_index or (out_bam_mode == "index_only") or want_recount
        idx_out = (bam_out_dir / f"{spec.sample}.read_mask.bin.gz") if want_idx else None
        wrote_full_mask = False

        if out_bam_mode == "index_only":
            fstats = run_engine_filter(None, s_dir / "bam_filter_stats.json", use_target_bed=False, out_read_index=idx_out)
            read_index_path_str = str(idx_out)
            wrote_full_mask = True

        if out_bam_mode in ("full", "both"):
            clean_bam = bam_out_dir / f"{spec.sample}.clean.bam"
            fstats = run_engine_filter(clean_bam, s_dir / "bam_filter_stats.json", use_target_bed=False, out_read_index=idx_out)
            clean_bam_path_str = str(clean_bam)
            if idx_out is not None:
                read_index_path_str = str(idx_out)
                wrote_full_mask = True

        if out_bam_mode in ("snp_slice", "both"):
            snp_bam = bam_out_dir / f"{spec.sample}.clean.snp.bam"
            snp_stats_file = s_dir / ("bam_snp_filter_stats.json" if out_bam_mode == "both" else "bam_filter_stats.json")
            # Note: `bam_decontam_engine filter` evaluates contamination across every read when `--out-read-index`
            # is passed, even with `--target-bed`, so a single pass produces both `.clean.snp.bam` and the full mask.
            snp_idx = idx_out if (out_bam_mode == "snp_slice" and idx_out is not None) else None
            snp_fstats = run_engine_filter(snp_bam, snp_stats_file, use_target_bed=True, out_read_index=snp_idx)
            snp_bam_path_str = str(snp_bam)
            if snp_idx is not None:
                read_index_path_str = str(snp_idx)
                wrote_full_mask = True
            if out_bam_mode == "snp_slice":
                fstats = snp_fstats

        # If --matrix-mode recount is requested with --out-bam-mode none, always regenerate the full-BAM 1-bit mask
        if want_recount and idx_out is not None and not wrote_full_mask:
            fstats_full = run_engine_filter(None, s_dir / "bam_filter_stats.json", use_target_bed=False, out_read_index=idx_out)
            read_index_path_str = str(idx_out)
            wrote_full_mask = True
            if out_bam_mode == "none":
                fstats = fstats_full

        # Load cross-lane conserved matrix deltas produced by C++ `merge-purge`
        cb_gx_purged: Dict[Tuple[str, str], int] = {}
        if purge_deltas_tsv.exists():
            ddf = pd.read_csv(purge_deltas_tsv, sep="\t", dtype={"cb": str, "gx": str, "count": np.int64})
            for cb, gx, cnt in zip(ddf["cb"], ddf["gx"], ddf["count"]):
                cb_gx_purged[(str(cb), str(gx))] = int(cnt)

        drop_mat_bcs = drop_matrix_barcodes_by_sample.get(spec.sample, set())
        raw_mat_stats: Dict[str, int] = {}
        filt_mat_stats: Dict[str, int] = {}

        # TODO 4: `raw_clean/` preserves ALL barcode columns by default (protects CellBender ambient plateau!)
        raw_drop_bcs = drop_mat_bcs if (args.drop_foreign_barcodes_raw_matrix and drop_mat_bcs) else None
        if want_recount and recount_bin is not None and idx_out is not None and spec.raw_matrix_dir is not None:
            eff_platform = (
                detect_bam_platform(spec.bam, recount_bin=recount_bin, htslib_prefix=args.htslib_prefix)
                if getattr(args, "platform", "auto") == "auto"
                else args.platform
            )
            raw_mat_stats, filt_mat_stats, _rc_meta = recount_10x_matrices(
                recount_bin=recount_bin,
                orig_bam=spec.bam,
                read_index_path=idx_out,
                raw_ref_dir=spec.raw_matrix_dir,
                filt_ref_dir=spec.filtered_matrix_dir,
                raw_out_dir=mat_out_dir / "raw_clean",
                filt_out_dir=(mat_out_dir / "filtered_clean") if (spec.filtered_matrix_dir and spec.filtered_matrix_dir.exists()) else None,
                platform=eff_platform,
                singleron_umi_mode=getattr(args, "singleron_umi_mode", "star2711"),
                threads=args.threads,
                raw_drop_bcs=raw_drop_bcs,
                filt_drop_bcs=drop_mat_bcs if drop_mat_bcs else None,
            )
            if int(_rc_meta.get("unmatched_gx_reads", 0)) > 0:
                print(
                    f"[WARNING] {spec.sample}: bam_recount_engine had {_rc_meta['unmatched_gx_reads']} reads "
                    f"whose GX tag did not match features.tsv (check gene ID format).",
                    file=sys.stderr,
                )
            (s_dir / "recount_stats.json").write_text(json.dumps({"platform": eff_platform, **_rc_meta}, indent=2))
        else:
            stale_rc = s_dir / "recount_stats.json"
            if stale_rc.exists():
                stale_rc.unlink()
            if spec.raw_matrix_dir and spec.raw_matrix_dir.exists():
                raw_mat_stats = write_10x_matrix_clean(
                    spec.raw_matrix_dir,
                    mat_out_dir / "raw_clean",
                    cb_gx_purged,
                    drop_barcodes=raw_drop_bcs,
                )
                if raw_mat_stats.get("unmatched_purged_umis", 0) > 0:
                    print(
                        f"[WARNING] {spec.sample}: raw_clean had {raw_mat_stats['unmatched_purged_umis']} unmatched "
                        f"purged (cb, gx) UMIs (check GX gene ID format vs features.tsv / barcodes.tsv).",
                        file=sys.stderr,
                    )
            if spec.filtered_matrix_dir and spec.filtered_matrix_dir.exists():
                filt_mat_stats = write_10x_matrix_clean(
                    spec.filtered_matrix_dir,
                    mat_out_dir / "filtered_clean",
                    cb_gx_purged,
                    drop_barcodes=drop_mat_bcs if drop_mat_bcs else None,
                )

        lgrp = lane_stats_by_sample.get(spec.sample, pd.DataFrame())
        lane_summary_parts: List[str] = []
        lanes_list: List[str] = []
        total_purged_mols = 0
        expected_removed_reads = 0
        if not lgrp.empty:
            for _, lr in lgrp.sort_values("lane").iterrows():
                ln = str(lr["lane"])
                tm = int(lr["total_molecules"])
                pm = int(lr["purged_molecules"])
                pr = int(lr["purged_reads"])
                lanes_list.append(ln)
                lane_summary_parts.append(f"{ln}:{pm}/{tm}")
                total_purged_mols += pm
                expected_removed_reads += pr

        estats = extract_stats_by_sample[spec.sample]
        if out_bam_mode in ("full", "both", "index_only") or wrote_full_mask:
            if not drop_lane_bcs:
                assert fstats["removed_molecule_reads"] == expected_removed_reads, (
                    f"Read conservation mismatch in {spec.sample}: BAM filter removed "
                    f"{fstats['removed_molecule_reads']} exonic molecule reads vs expected {expected_removed_reads}"
                )
            else:
                assert (fstats["removed_molecule_reads"] + fstats["removed_barcode_reads"]) >= expected_removed_reads, (
                    f"Read conservation lower-bound mismatch in {spec.sample}: BAM filter removed "
                    f"{fstats['removed_molecule_reads'] + fstats['removed_barcode_reads']} mol+bc reads "
                    f"< expected {expected_removed_reads}"
                )

        gsum = rpu_gmm_summary_by_sample[spec.sample]
        return {
            "sample": spec.sample,
            "family": spec.family,
            "lanes": ",".join(lanes_list),
            "lane_purged_over_total_molecules": ";".join(lane_summary_parts),
            "bam_total_records_in": fstats["total_in"],
            "bam_valid_tagged_reads_in": estats["valid_tagged_reads"],
            "bam_unique_molecules_in": estats["unique_molecules"],
            "purged_molecules": total_purged_mols,
            "purged_molecule_pct": round(100.0 * total_purged_mols / max(1, estats["unique_molecules"]), 4),
            "bam_removed_reads": fstats["removed_total"],
            "bam_removed_molecule_reads": fstats["removed_molecule_reads"],
            "bam_removed_intron_linked_reads": fstats["removed_intron_linked_reads"],
            "bam_removed_barcode_reads": fstats["removed_barcode_reads"],
            "bam_skipped_off_target_reads": fstats.get("skipped_off_target_reads", 0),
            "bam_kept_records_out": fstats["kept_out"],
            "raw_umis_start": raw_mat_stats.get("start_umis", -1),
            "raw_umis_end": raw_mat_stats.get("end_umis", -1),
            "raw_umis_subtracted": raw_mat_stats.get("subtracted_umis", -1),
            "raw_unmatched_purged_umis": raw_mat_stats.get("unmatched_purged_umis", -1),
            "raw_barcodes_preserved": (
                raw_mat_stats.get("start_barcodes", -1) == raw_mat_stats.get("end_barcodes", -1)
                if raw_mat_stats
                else True
            ),
            "filtered_umis_start": filt_mat_stats.get("start_umis", -1),
            "filtered_umis_end": filt_mat_stats.get("end_umis", -1),
            "filtered_umis_subtracted": filt_mat_stats.get("subtracted_umis", -1),
            "filtered_unmatched_purged_umis": filt_mat_stats.get("unmatched_purged_umis", -1),
            "sample_type": spec.sample_type,
            "rpu_gmm_status": gsum["model_status"],
            "failed_all_foreign_suspect": bool(gsum.get("failed_all_foreign_suspect", False)),
            "rpu_gmm_flagged_untraced_barcodes": gsum.get("n_untraced_low_rpu_cells", 0),
            "snp_status": snp_summary_by_sample.get(spec.sample, {}).get("snp_status", "disabled"),
            "snp_flagged_barcodes": int(snp_summary_by_sample.get(spec.sample, {}).get("n_snp_flagged", 0)),
            "snp_host_inversion_detected": bool(snp_summary_by_sample.get(spec.sample, {}).get("snp_host_inversion_detected", False)),
            "snp_drop_aborted_host_inversion": bool(snp_drop_aborted_by_sample.get(spec.sample, False)),
            "gmm_snp_host_guarded_barcodes": int(gmm_guarded_count_by_sample.get(spec.sample, 0)),
            "snp_host_rescued_barcodes": int(rescued_count_by_sample.get(spec.sample, 0)),
            "clean_bam_path": clean_bam_path_str,
            "clean_snp_bam_path": snp_bam_path_str,
            "read_mask_index_path": read_index_path_str,
        }

    sample_summary_rows: List[dict] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        futs = [pool.submit(clean_one_sample, s) for s in specs]
        for fut in concurrent.futures.as_completed(futs):
            sample_summary_rows.append(fut.result())

    sample_order = {s.sample: i for i, s in enumerate(specs)}
    sample_summary_rows.sort(key=lambda r: sample_order[r["sample"]])
    summary_df = pd.DataFrame(sample_summary_rows)
    summary_df.to_csv(audit_dir / "sample_decontam_summary.tsv", sep="\t", index=False)

    if not args.keep_work:
        shutil.rmtree(work_dir, ignore_errors=True)

    run_meta = {
        "version": VERSION,
        "ownership_mode": args.ownership_mode,
        "dominance_frac": args.dominance_frac,
        "min_mapq": args.min_mapq,
        "min_pair_pct": args.min_pair_pct,
        "min_pair_hits": args.min_pair_hits,
        "min_pair_abs_hits": args.min_pair_abs_hits,
        "min_pair_cells": args.min_pair_cells,
        "min_pair_genes": args.min_pair_genes,
        "allow_suspect_same_capture": args.allow_suspect_same_capture,
        "write_molecule_audit": args.write_molecule_audit,
        "min_raw_audit_purged_umis": args.min_raw_audit_purged_umis,
        "purge_intron_linked": not args.no_purge_intron_linked,
        "intron_flank": args.intron_flank,
        "drop_foreign_barcodes": args.drop_foreign_barcodes,
        "purge_foreign_barcodes_in_bam": args.purge_foreign_barcodes_in_bam,
        "drop_foreign_barcodes_raw_matrix": args.drop_foreign_barcodes_raw_matrix,
        "rpu_gmm_enabled": not args.disable_rpu_gmm,
        "drop_untraced_low_rpu_barcodes": args.drop_untraced_low_rpu_barcodes,
        "gmm_snp_host_guard": {
            "enabled": want_gmm_snp_host_guard,
            "min_hom_sites": gmm_guard_min_hom,
            "max_disc_rate": gmm_guard_max_disc,
            "max_llr": gmm_guard_max_llr,
        },
        "enable_t4_snp": args.enable_t4_snp,
        "rescue_snp_host": bool(args.rescue_snp_host),
        "rescue_thresholds": {
            "max_llr": args.rescue_max_llr,
            "max_disc_rate": args.rescue_max_disc_rate,
            "min_hom_sites": args.rescue_min_hom_sites,
            "min_clean_umis": args.rescue_min_clean_umis,
            "min_shared_hom_snps": args.rescue_min_shared_hom_snps,
            "cross_donor_opp_rate": args.rescue_cross_donor_opp_rate,
        },
        "drop_snp_flagged": args.drop_snp_flagged,
        "drop_thirdparty_joint": args.drop_thirdparty_joint,
        "drop_thirdparty_union": args.drop_thirdparty_union,
        "allow_snp_drop_on_inversion": bool(args.allow_snp_drop_on_inversion),
        "snp_drop_aborted_samples": sorted(
            [sn for sn, ab in snp_drop_aborted_by_sample.items() if ab]
        ),
        "out_bam_mode": out_bam_mode,
        "matrix_mode": getattr(args, "matrix_mode", "deduct"),
        "platform": getattr(args, "platform", "auto"),
        "singleron_umi_mode": getattr(args, "singleron_umi_mode", "star2711"),
        "target_bed": str(args.target_bed) if args.target_bed is not None else "",
        "scan_threads": args.scan_threads,
        "resume": args.resume,
        "regions": args.regions or "FULL_BAM",
        "n_samples": len(specs),
        "n_linked_undirected_lane_pairs": len(linked_lanes_sample_pair),
        "total_skipped_noncompact_keys": int(
            sum(int(st.get("skipped_noncompact_key", 0)) for st in extract_stats_by_sample.values())
        ),
        "total_purged_molecule_instances": int(summary_df["purged_molecules"].sum()),
        "total_bam_removed_reads": int(summary_df["bam_removed_reads"].sum()),
        "total_bam_removed_intron_linked_reads": int(summary_df["bam_removed_intron_linked_reads"].sum()),
        "total_gmm_snp_host_guarded_barcodes": int(summary_df["gmm_snp_host_guarded_barcodes"].sum()),
        "total_snp_host_rescued_barcodes": int(summary_df["snp_host_rescued_barcodes"].sum()),
    }
    (audit_dir / "run_metadata.json").write_text(json.dumps(run_meta, indent=2, ensure_ascii=False) + "\n")
    return run_meta


def build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="scbamclean.py",
        description=f"Post-quantification BAM cross-sample decontamination tool for Dapu (StarScope) and Singleron (CeleScope) scRNA-seq (v{VERSION})",
    )
    p.add_argument("--manifest", type=Path, required=True, help="Input sample manifest TSV")
    p.add_argument("--out-dir", type=Path, required=True, help="Output directory")
    p.add_argument(
        "--ownership-mode",
        choices=["dominance", "ihf_beta", "hybrid"],
        default="dominance",
        help="Cross-family molecule ownership rule (default: dominance >= 0.80)",
    )
    p.add_argument("--dominance-frac", type=float, default=0.80, help="Dominance read fraction threshold (default: 0.80)")
    p.add_argument("--min-mapq", type=int, default=255, help="Minimum BAM MAPQ for unique alignments (default: 255 for STARsolo/CeleScope)")
    p.add_argument("--min-pair-pct", type=float, default=0.20, help="Min shared %% of source anchor molecules on lane (default: 0.20)")
    p.add_argument("--min-pair-hits", type=int, default=20, help="Min shared anchor molecules on lane under pct gate (default: 20)")
    p.add_argument(
        "--min-pair-abs-hits",
        type=int,
        default=500,
        help="Absolute shared anchor molecule gate (also requiring >=50 cells & >=20 genes) to link high-molecule libraries below --min-pair-pct (default: 500; 0 disables)",
    )
    p.add_argument("--min-pair-cells", type=int, default=5, help="Min distinct shared barcodes on lane (default: 5)")
    p.add_argument("--min-pair-genes", type=int, default=2, help="Min distinct shared genes on lane (default: 2)")
    p.add_argument("--infer-family", action="store_true", help="Infer base family ID from _reseq / _old / _sailu suffixes when family column is empty")
    p.add_argument(
        "--allow-suspect-same-capture",
        action="store_true",
        help="Override safety stop when two differently-named families look like undeclared same-capture replicates",
    )
    p.add_argument(
        "--min-raw-audit-purged-umis",
        type=int,
        default=2,
        help="Also audit non-filtered raw barcodes with >= N purged UMIs to catch CellBender-rescued foreign droplets (default: 2)",
    )
    p.add_argument(
        "--write-molecule-audit",
        action="store_true",
        help="Write full per-molecule audit/purged_molecules_audit.tsv (disabled by default to avoid multi-GB GPFS I/O; compact decision summary is always written)",
    )

    # TODO 1: Intronic / non-single-GX & lane-scoped foreign barcode cleanup
    p.add_argument(
        "--no-purge-intron-linked",
        action="store_true",
        help="Disable TODO 1 molecule-locus linked removal of intronic/non-single-GX reads (default: enabled)",
    )
    p.add_argument(
        "--intron-flank",
        type=int,
        default=50000,
        help="Flanking bp padded around purged gene locus span for TODO 1 intronic read linkage (default: 50000)",
    )
    p.add_argument(
        "--purge-foreign-barcodes-in-bam",
        action="store_true",
        help="Purge all BAM reads (including intronic) for traceable_foreign_barcode on contaminated lane(s), without altering matrix columns",
    )
    p.add_argument(
        "--drop-foreign-barcodes",
        action="store_true",
        help="Drop traceable_foreign_barcode from BAM (lane-scoped) and filtered_clean/ matrix (raw_clean/ keeps columns for CellBender unless --drop-foreign-barcodes-raw-matrix is also set)",
    )
    p.add_argument(
        "--drop-foreign-barcodes-raw-matrix",
        action="store_true",
        help="Also drop foreign barcode columns from raw_clean/ (NOT recommended before CellBender)",
    )

    # TODO 2: Single-sample internal RPU 2-component mixture model
    p.add_argument("--disable-rpu-gmm", action="store_true", help="Disable TODO 2 single-sample RPU mixture modeling")
    p.add_argument("--rpu-gmm-min-median", type=float, default=8.0, help="Min sample Q90 reads/UMI to activate RPU GMM (default: 8.0)")
    p.add_argument("--rpu-gmm-min-cells", type=int, default=50, help="Min cells required to fit RPU GMM (default: 50)")
    p.add_argument("--rpu-gmm-min-umis", type=int, default=3, help="Min BAM UMIs per cell for RPU GMM flagging (default: 3)")
    p.add_argument("--rpu-gmm-posterior", type=float, default=0.90, help="Min low-RPU posterior probability to flag untraced ghost barcode (default: 0.90)")
    p.add_argument(
        "--drop-untraced-low-rpu-barcodes",
        action="store_true",
        help="Also drop TODO 2 RPU-GMM-flagged untraced third-party barcodes from BAM (lane-scoped) and filtered_clean/",
    )
    p.add_argument(
        "--no-gmm-snp-host-guard",
        action="store_true",
        help="Disable v0.4.1 T4-SNP strong-host protection on untraced RPU-GMM cells (default: enabled whenever --enable-t4-snp provides strong host evidence)",
    )
    p.add_argument("--gmm-host-guard-min-hom-sites", type=int, default=50, help="Min covered host-hom SNP sites to protect an untraced low-RPU cell as host (default: 50)")
    p.add_argument("--gmm-host-guard-max-disc-rate", type=float, default=0.02, help="Max host-hom mismatch rate to protect an untraced low-RPU cell as host (default: 0.02)")
    p.add_argument("--gmm-host-guard-max-llr", type=float, default=-8.0, help="Max SNP LLR to protect an untraced low-RPU cell as host (default: -8.0)")

    # v0.4.0: T4 exonic SNP 2-pass third-party genotyping
    p.add_argument(
        "--enable-t4-snp",
        action="store_true",
        help="v0.4.0: Enable sequential T4 exonic SNP (295K hg38 1000G) 2-pass third-party genotyping via t4_fast_pileup",
    )
    p.add_argument(
        "--t4-vcf",
        type=Path,
        default=None,
        help="Optional custom SNP VCF.GZ panel for --enable-t4-snp (default: bundled panels/T4_exon_all.hg38.vcf.gz)",
    )
    p.add_argument("--snp-llr-thresh", type=float, default=8.0, help="Min Bayesian LLR to flag cross-donor foreign cell (default: 8.0, 0%% tumor FP)")
    p.add_argument("--snp-disc-thresh", type=float, default=0.04, help="Min host-homozygous site mismatch rate (default: 0.04)")
    p.add_argument("--snp-min-hom-sites", type=int, default=6, help="Min covered host-homozygous SNP sites per cell (default: 6)")
    p.add_argument("--snp-min-site-vaf", type=float, default=0.50, help="Min per-site discordant allele fraction to count mismatch (default: 0.50)")
    p.add_argument(
        "--rescue-snp-host",
        action="store_true",
        help="Exempt traceable-foreign cells whose residual (post-purge) molecules are strongly host-genotyped "
        "(likely host cells that merely received cross-talk molecules, which are already removed at molecule level). "
        "Requires --enable-t4-snp; cross-donor vs same-donor relation is inferred directly from BAM T4 consensus "
        "genotypes (zero patient ID or external donor metadata required).",
    )
    p.add_argument("--rescue-max-llr", type=float, default=-10.0, help="Rescue requires residual snp_llr <= this (default: -10)")
    p.add_argument("--rescue-max-disc-rate", type=float, default=0.02, help="Rescue requires residual snp_disc_rate <= this (default: 0.02)")
    p.add_argument("--rescue-min-hom-sites", type=int, default=100, help="Rescue requires residual covered host-hom SNP sites >= this (default: 100)")
    p.add_argument("--rescue-min-clean-umis", type=int, default=300, help="Rescue requires residual UMIs after purge >= this (default: 300)")
    p.add_argument("--rescue-min-shared-hom-snps", type=int, default=200, help="Min shared homozygous T4 SNPs between host and source to infer genetic cross-donor status (default: 200)")
    p.add_argument("--rescue-cross-donor-opp-rate", type=float, default=0.03, help="Min opposite-homozygous T4 SNP rate to confirm host and source are genetically distinct donors (default: 0.03)")
    p.add_argument(
        "--drop-snp-flagged",
        action="store_true",
        help="Also drop T4-SNP-flagged cross-donor third-party barcodes from BAM/index and filtered_clean/ (protected by host-inversion circuit breaker)",
    )
    p.add_argument(
        "--drop-thirdparty-joint",
        action="store_true",
        help="Drop third-party barcodes confirmed by BOTH unguarded RPU-GMM AND T4-SNP (strict intersection; protects 2-donor spike-in high-RPU native cells)",
    )
    p.add_argument(
        "--drop-thirdparty-union",
        action="store_true",
        help="Drop third-party barcodes flagged by EITHER unguarded RPU-GMM OR T4-SNP (shorthand for --drop-untraced-low-rpu-barcodes + --drop-snp-flagged; still protected by host-inversion circuit breaker)",
    )
    p.add_argument(
        "--allow-snp-drop-on-inversion",
        action="store_true",
        help="Override the safety circuit breaker that aborts T4-SNP dropping on host-consensus inversion or spike_in_mixture samples",
    )

    # TODO 5 & v0.4.0: Zero-BAM-bloat 1-bit read mask index & lightweight SNP-slice BAM mode
    p.add_argument(
        "--out-bam-mode",
        choices=["auto", "index_only", "full", "snp_slice", "both", "none"],
        default="auto",
        help="Output BAM mode: auto (snp_slice if --target-bed, index_only if --write-read-index, else full), index_only (1-bit mask, no BAM rewrite), full, snp_slice, both, or none",
    )
    p.add_argument(
        "--write-read-index",
        action="store_true",
        help="Write a compact 1-bit gzip-compressed read contamination mask (<sample>.read_mask.bin.gz) for zero-BAM-bloat storage & on-demand apply-index streaming",
    )
    p.add_argument(
        "--matrix-mode",
        choices=["deduct", "recount"],
        default="deduct",
        help="Matrix cleaning mode: deduct (fast direct UMI subtraction from existing matrix, default) or recount (exact C++ bam_recount_engine UMI recomputation from read-only BAM + 1-bit mask matching STARsolo 100%% with 0 GB temp BAM)",
    )
    p.add_argument(
        "--platform",
        choices=["auto", "dapu", "singleron"],
        default="auto",
        help="Platform counting regime for --matrix-mode recount: auto (detect from BAM UR/tags), dapu (1MM_CR + MultiGeneUMI_CR), or singleron (1MM_All_STAR2711)",
    )
    p.add_argument(
        "--singleron-umi-mode",
        choices=["star2711", "exact_1mm_all"],
        default="star2711",
        help="Singleron 12-bp UMI collapsing mode under --matrix-mode recount: star2711 (100%% bit-for-bit STAR 2.7.11a CeleScope match, default) or exact_1mm_all (bug-free full 12-bp 1MM Hamming graph)",
    )
    p.add_argument(
        "--target-bed",
        type=Path,
        default=None,
        help="Common SNP BED/BED.GZ/VCF/VCF.GZ file for TODO 5 CIGAR-aware lightweight .clean.snp.bam output",
    )
    p.add_argument("--snp-pad", type=int, default=0, help="Optional padding bp around --target-bed intervals (default: 0)")

    # TODO 7 & Parallelism
    p.add_argument("--regions", type=str, default="", help="Optional comma-separated genomic regions (default: full BAM)")
    p.add_argument("--workers", type=int, default=4, help="Parallel sample workers (default: 4)")
    p.add_argument("--threads", type=int, default=4, help="htslib BGZF threads per worker (default: 4)")
    p.add_argument(
        "--scan-threads",
        type=int,
        default=4,
        help="TODO 7: .bai-indexed per-contig/window parallel scan threads per sample during extract (default: 4; 1=sequential)",
    )
    p.add_argument("--chunk-mb", type=int, default=50, help="Genomic window size (Mb) for splitting large contigs in parallel extract (default: 50)")
    p.add_argument("--htslib-prefix", type=Path, default=None, help="Optional prefix providing htslib (auto-detected if omitted)")
    p.add_argument("--keep-work", action="store_true", help="Keep intermediate _work_molecules binary shards and helper files")
    p.add_argument(
        "--resume",
        action="store_true",
        help="Reuse existing per-sample binary shards in _work_molecules/ (combine with --keep-work for checkpointing)",
    )
    return p


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    meta = run_pipeline(args)
    print(json.dumps(meta, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
