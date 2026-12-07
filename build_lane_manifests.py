#!/usr/bin/env python3
"""
Auto lane-grouping manifest builder for full-cohort `scBamClean` production runs.

Scans a list of Dapu (StarScope) and Singleron (CeleScope) BAM files by sampling their
first N mapped reads to extract exact physical sequencing lanes (`<flowcell>L<lane>`),
clusters samples that share any physical lane into connected components (or per-lane
manifests), infers `family` IDs (grouping `_reseq` / `_old` repeats), and writes
ready-to-run `manifest.tsv` files plus a global lane topology report.

Never modifies any input BAM or matrix files.
"""

from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Set, Tuple

import pandas as pd


LANE_RE_MGI = re.compile(r"^([^:\s]+L[0-9]+)C[0-9]+")
FAMILY_SUFFIX_RE = re.compile(r"(_reseq(?:\d*|_\d{6,8})?|_old\d*|_sailu(?:_[A-Za-z0-9]+|\d*)?|_v\d+|_\d{8})$")


def infer_family_name(sample: str) -> str:
    cur = sample.strip()
    while True:
        nxt = FAMILY_SUFFIX_RE.sub("", cur)
        if nxt == cur or not nxt:
            return cur
        cur = nxt


def _resolve_input_path(raw: str, base_dir: Path) -> str:
    s = str(raw).strip()
    if not s:
        return ""
    p = Path(s)
    if p.is_absolute():
        return str(p.resolve())
    cand = (base_dir / p).resolve()
    if cand.exists():
        return str(cand)
    return str(p.resolve())


def parse_lane_from_qname(qname: str) -> str:
    # MGI / BGI compact QNAME (e.g. ML150035287L1C001R00100001 or E250222762L1C001R001...)
    m = LANE_RE_MGI.match(qname)
    if m:
        return m.group(1)
    # Colon-delimited QNAME (e.g. INST:RUN:FC:LANE:TILE:X:Y or MGI:FC:L1:...)
    parts = qname.split(":")
    if len(parts) >= 4:
        return f"{parts[2]}L{parts[3]}"
    return "UNKNOWN_LANE"


def detect_samtools() -> str:
    candidates: List[str] = []
    which_st = shutil.which("samtools")
    if which_st:
        candidates.append(which_st)
    for env_key in ("HTSLIB_PREFIX", "CONDA_PREFIX"):
        pref = os.environ.get(env_key, "").strip()
        if pref:
            candidates.append(str(Path(pref) / "bin" / "samtools"))
    for cand in candidates:
        try:
            proc = subprocess.run([cand, "--version"], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            if proc.returncode == 0:
                return cand
        except OSError:
            continue
    raise FileNotFoundError("Could not find `samtools` in PATH (or CONDA_PREFIX / HTSLIB_PREFIX).")


def sample_bam_lanes(
    bam_path: Path,
    samtools_bin: str,
    n_reads: int = 50000,
    min_lane_frac: float = 0.005,
) -> Tuple[List[str], Dict[str, int]]:
    """Sample up to `n_reads` primary reads from BAM (across multiple chromosomes via quick sequential read)."""
    cmd = [samtools_bin, "view", "-F", "2304", str(bam_path)]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    counts: Counter = Counter()
    seen = 0
    assert proc.stdout is not None
    for line in proc.stdout:
        qname = line.split("\t", 1)[0]
        counts[parse_lane_from_qname(qname)] += 1
        seen += 1
        if seen >= n_reads:
            break
    proc.terminate()
    try:
        proc.wait(timeout=3)
    except subprocess.TimeoutExpired:
        proc.kill()
    lanes = sorted([ln for ln, c in counts.items() if ln != "UNKNOWN_LANE" and (c / max(1, seen)) >= min_lane_frac])
    return lanes, dict(counts)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Automatically discover physical sequencing lanes from BAMs and emit per-lane manifests."
    )
    parser.add_argument(
        "--input-tsv",
        required=True,
        help="Master TSV with columns: sample, bam, [family], [raw_matrix_dir], [filtered_matrix_dir], [matrix_dir]",
    )
    parser.add_argument("--out-dir", required=True, help="Directory to write lane manifests and topology summary")
    parser.add_argument("--sample-reads", type=int, default=50000, help="Reads sampled per BAM to detect lanes (default 50000)")
    parser.add_argument("--min-lane-frac", type=float, default=0.005, help="Minimum read fraction to register a lane (default 0.005)")
    parser.add_argument("--min-samples-per-lane", type=int, default=1, help="Minimum samples required to emit a lane manifest (default 1)")
    args = parser.parse_args()

    samtools = detect_samtools()
    out_dir = Path(args.out_dir)
    man_dir = out_dir / "manifests"
    man_dir.mkdir(parents=True, exist_ok=True)

    input_tsv_abs = Path(args.input_tsv).resolve()
    base_dir = input_tsv_abs.parent
    df = pd.read_csv(input_tsv_abs, sep="\t", dtype=str).fillna("")
    if "sample" not in df.columns or "bam" not in df.columns:
        raise ValueError("Input TSV must contain at least `sample` and `bam` columns.")

    for path_col in ("bam", "raw_matrix_dir", "filtered_matrix_dir", "matrix_dir", "cell_reads_stats"):
        if path_col in df.columns:
            df[path_col] = df[path_col].map(lambda v: _resolve_input_path(v, base_dir))

    if "family" not in df.columns:
        df["family"] = df["sample"].astype(str).map(infer_family_name)
    else:
        df["family"] = df["family"].fillna("").astype(str)
        empty = df["family"] == ""
        df.loc[empty, "family"] = df.loc[empty, "sample"].astype(str).map(infer_family_name)

    lane_to_rows: Dict[str, List[int]] = defaultdict(list)
    topo_rows = []

    for idx, r in df.iterrows():
        s = str(r["sample"])
        bam_p = Path(str(r["bam"]))
        if not bam_p.exists():
            print(f"[WARN] Missing BAM for {s}: {bam_p}", file=sys.stderr)
            topo_rows.append({"sample": s, "family": r["family"], "bam": str(bam_p), "status": "missing_bam", "n_lanes": 0, "lanes": ""})
            continue
        lanes, lcounts = sample_bam_lanes(bam_p, samtools, n_reads=args.sample_reads, min_lane_frac=args.min_lane_frac)
        for ln in lanes:
            lane_to_rows[ln].append(int(idx))
        topo_rows.append(
            {
                "sample": s,
                "family": r["family"],
                "bam": str(bam_p),
                "status": "ok" if lanes else "unknown_lane",
                "n_lanes": len(lanes),
                "lanes": ",".join(lanes),
                "lane_read_counts": ";".join(f"{k}:{v}" for k, v in sorted(lcounts.items())),
            }
        )
        print(f"  {s:28s} -> lanes={lanes}", flush=True)

    pd.DataFrame(topo_rows).to_csv(out_dir / "lane_topology.tsv", sep="\t", index=False)

    lane_summary = []
    for ln, idxs in sorted(lane_to_rows.items()):
        sub = df.iloc[idxs].drop_duplicates(subset=["sample"]).copy()
        n_fams = sub["family"].nunique()
        if len(sub) < args.min_samples_per_lane:
            continue
        mpath = man_dir / f"{ln}.manifest.tsv"
        sub.to_csv(mpath, sep="\t", index=False)
        lane_summary.append(
            {
                "lane": ln,
                "n_samples": len(sub),
                "n_families": int(n_fams),
                "mode_recommendation": "four_tuple+v040_snp_rpu" if n_fams >= 2 else "single_sample_v040_snp_rpu",
                "manifest_path": str(mpath),
                "samples": ",".join(sub["sample"].astype(str).tolist()),
            }
        )

    cols = ["lane", "n_samples", "n_families", "mode_recommendation", "manifest_path", "samples"]
    ls_df = pd.DataFrame(lane_summary, columns=cols)
    if not ls_df.empty:
        ls_df = ls_df.sort_values(["n_samples", "lane"], ascending=[False, True])
    ls_df.to_csv(out_dir / "lane_manifest_index.tsv", sep="\t", index=False)
    print(f"\n[OK] Wrote {len(ls_df)} lane manifests to {man_dir} (summary: {out_dir / 'lane_manifest_index.tsv'})", flush=True)


if __name__ == "__main__":
    main()
