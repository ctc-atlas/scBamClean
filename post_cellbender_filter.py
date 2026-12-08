#!/usr/bin/env python3
"""
Post-CellBender Foreign Barcode Bridge Filter (`post_cellbender_filter.py`, TODO 4).

Implements the staged CellBender + decontamination workflow:
  1. Run `scbamclean.py` on STARsolo BAMs & `raw/` matrices (which subtracts contaminated
     molecules while preserving ALL barcode columns in `raw_clean/` so CellBender's empty-droplet
     ambient plateau remains intact).
  2. Run CellBender 0.3.2 on `raw_clean/` to produce `<sample>_out_filtered.h5` (or 10x bridge matrix).
  3. Run `post_cellbender_filter.py` to intercept any residual `traceable_foreign_barcode`
     (and optionally TODO 2 RPU-GMM-flagged `low_depth_untraced` third-party barcodes) from the
     CellBender output before `cellsnp-lite` / Eagle2 / Numbat / Han report generation.

Supports BOTH CellBender 10x HDF5 (`--cellbender-h5`) and 10x MTX directory (`--matrix-dir`) inputs,
and outputs a clean 10x MTX directory (`barcodes.tsv.gz`, `features.tsv.gz`, `matrix.mtx.gz`),
`kept_barcodes.txt`, `dropped_barcodes.tsv`, `post_cellbender_filter_summary.json`, and an optional
filtered HDF5 (`--out-h5`).
"""

from __future__ import annotations

import argparse
import gzip
import json
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
import pandas as pd
from scipy.io import mmread, mmwrite
from scipy.sparse import coo_matrix, csc_matrix


def normalize_cb(s: str) -> str:
    s = s.strip()
    if not s or s == "-":
        return ""
    if "-" in s:
        base, suf = s.rsplit("-", 1)
        if suf.isdigit():
            s = base
    return s.replace("_", "")


def load_drop_set(
    audit_tsv: Path,
    sample: Optional[str],
    drop_statuses: Set[str],
    drop_rpu_gmm_flagged: bool,
    drop_snp_flagged: bool = False,
    drop_thirdparty_joint: bool = False,
    follow_audit_drop: bool = False,
    allow_snp_drop_on_inversion: bool = False,
) -> Tuple[Set[str], pd.DataFrame, int, int]:
    df = pd.read_csv(audit_tsv, sep="\t", dtype={"sample": str, "cb": str, "barcode_status": str}, low_memory=False)
    uniq_samples = sorted(df["sample"].dropna().unique().tolist())
    if sample:
        sub = df[df["sample"] == sample].copy()
        if sub.empty and not df.empty:
            raise ValueError(
                f"Sample '{sample}' not found in {audit_tsv} (available samples: {uniq_samples})."
            )
        df = sub
    else:
        if len(uniq_samples) > 1:
            raise ValueError(
                f"{audit_tsv} contains multiple samples ({uniq_samples}); please specify --sample <sample_id>."
            )

    def _istrue(col: str) -> "pd.Series":
        if col not in df.columns:
            return pd.Series(False, index=df.index)
        return df[col].astype(str).str.lower().isin({"true", "1", "yes"})

    df["norm_cb"] = df["cb"].map(normalize_cb)
    mask = df["barcode_status"].isin(drop_statuses)
    gmm_col = _istrue("rpu_gmm_flag") & ~_istrue("gmm_snp_host_guarded")
    snp_col = _istrue("snp_foreign_flag")

    # Respect host-inversion / spike_in_mixture circuit breaker from barcode_audit.tsv
    aborted_col = _istrue("snp_drop_aborted_host_inversion")
    if "recommended_filter_action" in df.columns:
        rec_aborted = df["recommended_filter_action"].astype(str).isin(
            {"review_snp_inversion_aborted", "review_low_rpu_snp_aborted"}
        )
        if rec_aborted.any():
            aborted_samples = set(df.loc[rec_aborted, "sample"].dropna().astype(str))
            aborted_col = aborted_col | df["sample"].astype(str).isin(aborted_samples)
    n_snp_aborted = int(aborted_col.sum())

    if n_snp_aborted > 0 and (drop_snp_flagged or drop_thirdparty_joint) and not allow_snp_drop_on_inversion:
        eff_snp_col = snp_col & ~aborted_col
        print(
            f"[CIRCUIT-BREAKER] post_cellbender_filter: suppressing single-donor T4-SNP barcode dropping "
            f"for {n_snp_aborted} audit rows marked snp_drop_aborted_host_inversion=True "
            f"(pass --allow-snp-drop-on-inversion to override).",
            file=sys.stderr,
        )
    else:
        eff_snp_col = snp_col

    if drop_rpu_gmm_flagged:
        mask = mask | gmm_col
    if drop_snp_flagged:
        mask = mask | eff_snp_col
    if drop_thirdparty_joint:
        # Strict joint intersection (AND): requires BOTH unguarded low-RPU GMM AND active T4-SNP discordance.
        mask = mask | (gmm_col & eff_snp_col)

    rescued_mask = _istrue("snp_host_rescued")
    n_rescued_in_audit = int(rescued_mask.sum())
    # Cells exempted by --rescue-snp-host in the main run are never dropped by status/flag rules.
    mask = mask & ~rescued_mask
    if follow_audit_drop:
        # Mirror exactly what the main run dropped from filtered_clean (includes multi-lane native-cell
        # protection, host-inversion circuit breaker, and --rescue-snp-host), while still filtering any
        # non-STARsolo CellBender-rescued droplets flagged by the status/flag rules above.
        if "matrix_dropped" not in df.columns or "in_starsolo_filtered" not in df.columns:
            raise ValueError(
                "--follow-audit-drop requires a barcode_audit.tsv with `matrix_dropped` and `in_starsolo_filtered` columns."
            )
        mask = _istrue("matrix_dropped") | (mask & ~_istrue("in_starsolo_filtered"))

    dropped_df = df[mask].copy()
    drop_set = set(dropped_df["norm_cb"])
    return drop_set, dropped_df, n_rescued_in_audit, n_snp_aborted


def load_10x_mtx_dir(mat_dir: Path) -> Tuple[csc_matrix, List[str], List[List[str]]]:
    bc_path = mat_dir / "barcodes.tsv.gz"
    if not bc_path.exists():
        bc_path = mat_dir / "barcodes.tsv"
    opener_bc = gzip.open if bc_path.suffix == ".gz" else open
    with opener_bc(bc_path, "rt") as f:
        barcodes = [l.strip() for l in f if l.strip()]

    feat_path = None
    for cand in ("features.tsv.gz", "features.tsv", "genes.tsv.gz", "genes.tsv"):
        if (mat_dir / cand).exists():
            feat_path = mat_dir / cand
            break
    if feat_path is None:
        raise FileNotFoundError(f"No features.tsv(.gz) found in {mat_dir}")
    opener_f = gzip.open if feat_path.suffix == ".gz" else open
    with opener_f(feat_path, "rt") as f:
        features = [l.rstrip("\r\n").split("\t") for l in f if l.strip()]

    mtx_path = mat_dir / "matrix.mtx.gz"
    if not mtx_path.exists():
        mtx_path = mat_dir / "matrix.mtx"
    mat = mmread(str(mtx_path)).tocsc()
    return mat, barcodes, features


def load_cellbender_h5(h5_path: Path) -> Tuple[csc_matrix, List[str], List[List[str]], dict]:
    try:
        import h5py
    except ImportError as exc:
        raise RuntimeError("h5py is required to read --cellbender-h5 files.") from exc

    with h5py.File(h5_path, "r") as f:
        grp = f["matrix"]
        data = grp["data"][:]
        indices = grp["indices"][:]
        indptr = grp["indptr"][:]
        shape = tuple(int(x) for x in grp["shape"][:])
        barcodes = [
            x.decode("utf-8") if isinstance(x, (bytes, bytearray)) else str(x)
            for x in grp["barcodes"][:]
        ]
        fgrp = grp["features"]
        f_ids = [x.decode("utf-8") if isinstance(x, (bytes, bytearray)) else str(x) for x in fgrp["id"][:]]
        f_names = [x.decode("utf-8") if isinstance(x, (bytes, bytearray)) else str(x) for x in fgrp["name"][:]]
        f_types = [
            x.decode("utf-8") if isinstance(x, (bytes, bytearray)) else str(x)
            for x in (fgrp["feature_type"][:] if "feature_type" in fgrp else ["Gene Expression"] * len(f_ids))
        ]
        f_genomes = [
            x.decode("utf-8") if isinstance(x, (bytes, bytearray)) else str(x)
            for x in (fgrp["genome"][:] if "genome" in fgrp else ["GRCh38"] * len(f_ids))
        ]
        features = [[fid, fname, ftype] for fid, fname, ftype in zip(f_ids, f_names, f_types)]
        mat = csc_matrix((data, indices, indptr), shape=shape)
        extra_meta = {"genomes": f_genomes, "root_attrs": dict(f.attrs.items())}
    return mat, barcodes, features, extra_meta


def write_filtered_h5(
    out_h5: Path,
    mat_csc: csc_matrix,
    kept_barcodes: List[str],
    features: List[List[str]],
    genomes: Optional[List[str]] = None,
    root_attrs: Optional[dict] = None,
) -> None:
    import h5py

    out_h5.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(out_h5, "w") as f:
        if root_attrs:
            for k, v in root_attrs.items():
                try:
                    f.attrs[k] = v
                except Exception:
                    pass
        grp = f.create_group("matrix")
        grp.create_dataset("data", data=mat_csc.data.astype(np.int64), compression="gzip")
        grp.create_dataset("indices", data=mat_csc.indices.astype(np.int32), compression="gzip")
        grp.create_dataset("indptr", data=mat_csc.indptr.astype(np.int64), compression="gzip")
        grp.create_dataset("shape", data=np.asarray(mat_csc.shape, dtype=np.int32))
        grp.create_dataset("barcodes", data=np.asarray([b.encode("utf-8") for b in kept_barcodes]))

        fgrp = grp.create_group("features")
        fgrp.create_dataset("_all_tag_keys", data=np.asarray([b"genome"]))
        fgrp.create_dataset("id", data=np.asarray([row[0].encode("utf-8") for row in features]))
        fgrp.create_dataset("name", data=np.asarray([(row[1] if len(row) > 1 else row[0]).encode("utf-8") for row in features]))
        fgrp.create_dataset(
            "feature_type",
            data=np.asarray([(row[2] if len(row) > 2 else "Gene Expression").encode("utf-8") for row in features]),
        )
        if genomes is None:
            genomes = ["GRCh38"] * len(features)
        fgrp.create_dataset("genome", data=np.asarray([g.encode("utf-8") for g in genomes]))


def subtract_purge_deltas(
    mat_csc: csc_matrix,
    kept_barcodes: List[str],
    features: List[List[str]],
    deltas_tsv: Path,
) -> Tuple[csc_matrix, int, int]:
    """Subtracts purged `(cb, gx, count)` UMI deltas from retained barcodes (for historical H5 backfill)."""
    ddf = pd.read_csv(deltas_tsv, sep="\t", dtype={"cb": str, "gx": str, "count": np.int64})
    if ddf.empty:
        return mat_csc, 0, 0

    cb_to_col = {normalize_cb(bc): j for j, bc in enumerate(kept_barcodes)}
    gx_to_row = {f[0]: i for i, f in enumerate(features)}
    gx_nover_to_row: Dict[str, Optional[int]] = {}
    name_to_row: Dict[str, Optional[int]] = {}
    for i, f in enumerate(features):
        base_id = f[0].split(".", 1)[0]
        gx_nover_to_row[base_id] = None if base_id in gx_nover_to_row else i
        if len(f) > 1 and f[1]:
            name_to_row[f[1]] = None if f[1] in name_to_row else i

    d_rows: List[int] = []
    d_cols: List[int] = []
    d_vals: List[int] = []
    unmatched_gene_umis = 0
    for cb_s, gx_s, cnt_v in zip(ddf["cb"], ddf["gx"], ddf["count"]):
        c = cb_to_col.get(normalize_cb(str(cb_s)))
        if c is None:
            continue
        gx = str(gx_s)
        r = gx_to_row.get(gx)
        if r is None:
            r = gx_nover_to_row.get(gx.split(".", 1)[0])
        if r is None:
            r = name_to_row.get(gx)
        if r is None:
            unmatched_gene_umis += int(cnt_v)
            continue
        d_rows.append(r)
        d_cols.append(c)
        d_vals.append(int(cnt_v))

    if not d_vals:
        return mat_csc, 0, unmatched_gene_umis

    before_umis = int(mat_csc.data.sum())
    delta_csc = coo_matrix(
        (np.asarray(d_vals, dtype=np.int64), (np.asarray(d_rows, dtype=np.int32), np.asarray(d_cols, dtype=np.int32))),
        shape=mat_csc.shape,
    ).tocsc()
    clean_csc = mat_csc.astype(np.int64, copy=False) - delta_csc
    np.maximum(clean_csc.data, 0, out=clean_csc.data)
    clean_csc.eliminate_zeros()
    subtracted_umis = before_umis - int(clean_csc.data.sum())
    return clean_csc, subtracted_umis, unmatched_gene_umis


def main(argv: Optional[Sequence[str]] = None) -> int:
    p = argparse.ArgumentParser(
        prog="post_cellbender_filter.py",
        description="Post-CellBender foreign barcode bridge filter & optional delta subtraction (v0.4.0)",
    )
    p.add_argument("--audit-barcode-tsv", type=Path, required=True, help="Path to audit/barcode_audit.tsv")
    p.add_argument("--sample", type=str, default=None, help="Sample ID in barcode_audit.tsv (required if multi-sample)")
    src_grp = p.add_mutually_exclusive_group(required=True)
    src_grp.add_argument("--cellbender-h5", type=Path, default=None, help="CellBender filtered H5 file")
    src_grp.add_argument("--matrix-dir", type=Path, default=None, help="10x MTX directory (e.g. bridge/ or filtered_clean/)")
    p.add_argument("--out-dir", type=Path, required=True, help="Output 10x clean bridge matrix directory")
    p.add_argument("--out-h5", type=Path, default=None, help="Optional filtered 10x/CellBender-compatible H5 output path")
    p.add_argument(
        "--purge-matrix-deltas",
        type=Path,
        default=None,
        help="Optional purge_matrix_deltas.tsv to subtract residual purged (cb, gx) UMIs from kept cells (useful when backfilling existing CellBender H5 without GPU re-run)",
    )
    p.add_argument(
        "--drop-statuses",
        type=str,
        default="traceable_foreign_barcode",
        help="Comma-separated barcode_status values to drop (default: traceable_foreign_barcode)",
    )
    p.add_argument(
        "--drop-rpu-gmm-flagged",
        action="store_true",
        help="Also drop barcodes flagged by RPU mixture model (rpu_gmm_flag == True)",
    )
    p.add_argument(
        "--drop-snp-flagged",
        action="store_true",
        help="Also drop barcodes flagged by v0.4.0 T4 SNP model (snp_foreign_flag == True)",
    )
    p.add_argument(
        "--follow-audit-drop",
        action="store_true",
        help=(
            "For STARsolo-filtered cells (in_starsolo_filtered==True), mirror the main run's exact "
            "`matrix_dropped` decision (preserving multi-lane native-cell protection and --rescue-snp-host); "
            "for CellBender-rescued droplets outside STARsolo filtered (in_starsolo_filtered==False), still "
            "apply --drop-statuses / --drop-rpu-gmm-flagged / --drop-snp-flagged / --drop-thirdparty-joint."
        ),
    )
    p.add_argument(
        "--drop-thirdparty-joint",
        action="store_true",
        help="Drop barcodes confirmed by BOTH unguarded RPU-GMM AND T4-SNP (strict intersection; protects 2-donor spike-in high-RPU native cells)",
    )
    p.add_argument(
        "--drop-thirdparty-union",
        action="store_true",
        help="Drop barcodes flagged by EITHER unguarded RPU-GMM OR T4-SNP (shorthand for --drop-rpu-gmm-flagged + --drop-snp-flagged; still respects host-inversion circuit breaker)",
    )
    p.add_argument(
        "--allow-snp-drop-on-inversion",
        action="store_true",
        help="Override the safety circuit breaker that suppresses T4-SNP barcode dropping on host-inversion or spike_in_mixture samples",
    )
    args = p.parse_args(argv)

    drop_statuses = {x.strip() for x in args.drop_statuses.split(",") if x.strip()}
    want_rpu = args.drop_rpu_gmm_flagged or args.drop_thirdparty_union
    want_snp = args.drop_snp_flagged or args.drop_thirdparty_union
    want_joint = bool(args.drop_thirdparty_joint)
    drop_set, dropped_audit_df, n_rescued_in_audit, n_snp_aborted = load_drop_set(
        args.audit_barcode_tsv,
        args.sample,
        drop_statuses,
        want_rpu,
        want_snp,
        want_joint,
        args.follow_audit_drop,
        args.allow_snp_drop_on_inversion,
    )

    genomes: Optional[List[str]] = None
    root_attrs: Optional[dict] = None
    if args.cellbender_h5 is not None:
        mat, barcodes, features, extra = load_cellbender_h5(args.cellbender_h5)
        genomes = extra.get("genomes")
        root_attrs = extra.get("root_attrs")
        input_source = str(args.cellbender_h5.resolve())
    else:
        assert args.matrix_dir is not None
        mat, barcodes, features = load_10x_mtx_dir(args.matrix_dir)
        input_source = str(args.matrix_dir.resolve())

    keep_indices: List[int] = []
    kept_barcodes: List[str] = []
    dropped_in_matrix: List[str] = []
    for idx, bc in enumerate(barcodes):
        if normalize_cb(bc) in drop_set:
            dropped_in_matrix.append(bc)
        else:
            keep_indices.append(idx)
            kept_barcodes.append(bc)

    start_umis = int(mat.data.sum())
    filtered_mat = mat[:, keep_indices].tocsc() if keep_indices else csc_matrix((mat.shape[0], 0), dtype=mat.dtype)
    umis_after_drop = int(filtered_mat.data.sum())
    delta_subtracted_umis = 0
    delta_unmatched_gene_umis = 0
    if args.purge_matrix_deltas is not None:
        if not args.purge_matrix_deltas.exists():
            raise FileNotFoundError(f"--purge-matrix-deltas does not exist: {args.purge_matrix_deltas}")
        filtered_mat, delta_subtracted_umis, delta_unmatched_gene_umis = subtract_purge_deltas(
            filtered_mat, kept_barcodes, features, args.purge_matrix_deltas
        )
        if delta_unmatched_gene_umis > 0:
            print(
                f"[WARNING] post_cellbender_filter: {delta_unmatched_gene_umis} delta UMIs had unmatched gene IDs.",
                file=sys.stderr,
            )
    end_umis = int(filtered_mat.data.sum())

    args.out_dir.mkdir(parents=True, exist_ok=True)
    with gzip.open(args.out_dir / "barcodes.tsv.gz", "wt", compresslevel=1) as fb:
        for bc in kept_barcodes:
            fb.write(bc + "\n")
    with gzip.open(args.out_dir / "features.tsv.gz", "wt", compresslevel=1) as ff:
        for frow in features:
            ff.write("\t".join(frow) + "\n")
    with gzip.open(args.out_dir / "matrix.mtx.gz", "wb", compresslevel=1) as fm:
        mmwrite(fm, filtered_mat, field="integer")

    (args.out_dir / "kept_barcodes.txt").write_text("\n".join(kept_barcodes) + ("\n" if kept_barcodes else ""))
    dropped_norm_in_mat = {normalize_cb(x) for x in dropped_in_matrix}
    dropped_matched_df = dropped_audit_df[dropped_audit_df["norm_cb"].isin(dropped_norm_in_mat)].drop(
        columns=["norm_cb"], errors="ignore"
    )
    dropped_matched_df.to_csv(args.out_dir / "dropped_barcodes.tsv", sep="\t", index=False)

    if args.out_h5 is not None:
        write_filtered_h5(args.out_h5, filtered_mat, kept_barcodes, features, genomes=genomes, root_attrs=root_attrs)

    summary = {
        "sample": args.sample or "",
        "input_source": input_source,
        "audit_barcode_tsv": str(args.audit_barcode_tsv.resolve()),
        "purge_matrix_deltas": str(args.purge_matrix_deltas.resolve()) if args.purge_matrix_deltas is not None else "",
        "drop_statuses": sorted(drop_statuses),
        "drop_rpu_gmm_flagged": want_rpu,
        "drop_snp_flagged": want_snp,
        "drop_thirdparty_joint": want_joint,
        "drop_thirdparty_union": bool(args.drop_thirdparty_union),
        "allow_snp_drop_on_inversion": bool(args.allow_snp_drop_on_inversion),
        "snp_drop_aborted_barcodes_in_audit": int(n_snp_aborted),
        "follow_audit_drop": bool(args.follow_audit_drop),
        "rescued_barcodes_in_audit": int(n_rescued_in_audit),
        "audit_candidates_to_drop": len(drop_set),
        "input_barcodes": len(barcodes),
        "dropped_barcodes": len(dropped_in_matrix),
        "kept_barcodes": len(kept_barcodes),
        "input_umis": start_umis,
        "dropped_barcode_umis": start_umis - umis_after_drop,
        "delta_subtracted_umis": delta_subtracted_umis,
        "delta_unmatched_gene_umis": delta_unmatched_gene_umis,
        "kept_umis": end_umis,
        "removed_umis": start_umis - end_umis,
        "out_dir": str(args.out_dir.resolve()),
        "out_h5": str(args.out_h5.resolve()) if args.out_h5 is not None else "",
    }
    (args.out_dir / "post_cellbender_filter_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n"
    )
    print(json.dumps(summary, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
