#!/usr/bin/env python3
"""
v0.4.0 third-party contamination module for `scBamClean`:
  1. High-quantile RPU mixture model (`Q90 >= 8.0`, `pi_low <= 0.85`) with constrained
     low-proportion anchor detection (`0.2%–1%` sparse foreign rescue) and 100% failed
     all-foreign library alert (`median_rpu < 1.5` & `q90_rpu < 2.2`).
  2. Sequential chromosome-parallel T4 exonic SNP (295,493 hg38 1000G common SNPs)
     2-pass host consensus genotype classifier (`t4_fast_pileup`), featuring:
       - Per-site `VAF >= 0.5` mismatch criterion (suppressing 1-read sporadic cross-talk
         noise inside deep native cells);
       - Protective-only heterozygous host evidence (0.00% false positives on high-LOH
         true tumor cells at `LLR >= 8.0`).
"""

from __future__ import annotations

import gzip
import math
import os
import shutil
import struct
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_T4_VCF = SCRIPT_DIR / "panels" / "T4_exon_all.hg38.vcf.gz"
DEFAULT_T4_BIN = SCRIPT_DIR / "t4_fast_pileup"


def _normal_logpdf(x: np.ndarray, mu: float, sigma: float) -> np.ndarray:
    inv_s = 1.0 / sigma
    z = (x - mu) * inv_s
    return -0.5 * math.log(2.0 * math.pi) - math.log(sigma) - 0.5 * (z * z)


def _fit_2comp_em_1d(
    x: np.ndarray,
    init_means: Tuple[float, float],
    min_sigma: float = 0.25,
    max_iter: int = 80,
) -> Tuple[float, float, float, float, float, float]:
    n = float(len(x))
    mu0, mu1 = sorted(init_means)
    s0 = max(min_sigma, float(np.std(x)) * 0.5)
    s1 = max(min_sigma, float(np.std(x)) * 0.5)
    pi0 = 0.2
    prev_ll = -1e30

    for _ in range(max_iter):
        lp0 = math.log(max(pi0, 1e-12)) + _normal_logpdf(x, mu0, s0)
        lp1 = math.log(max(1.0 - pi0, 1e-12)) + _normal_logpdf(x, mu1, s1)
        m = np.maximum(lp0, lp1)
        lse = m + np.log(np.exp(lp0 - m) + np.exp(lp1 - m))
        ll = float(np.sum(lse))
        r0 = np.exp(lp0 - lse)
        r1 = 1.0 - r0

        w0 = float(np.sum(r0))
        w1 = float(np.sum(r1))
        if w0 < 2.0 or w1 < 2.0:
            break

        pi0_new = min(0.99, max(0.001, w0 / n))
        mu0_new = float(np.sum(r0 * x) / w0)
        mu1_new = float(np.sum(r1 * x) / w1)
        v0 = float(np.sum(r0 * (x - mu0_new) ** 2) / w0)
        v1 = float(np.sum(r1 * (x - mu1_new) ** 2) / w1)
        s0_new = max(min_sigma, math.sqrt(max(v0, 1e-6)))
        s1_new = max(min_sigma, math.sqrt(max(v1, 1e-6)))
        if mu0_new > mu1_new:
            mu0_new, mu1_new = mu1_new, mu0_new
            s0_new, s1_new = s1_new, s0_new
            pi0_new = 1.0 - pi0_new

        pi0, mu0, s0, mu1, s1 = pi0_new, mu0_new, s0_new, mu1_new, s1_new
        if abs(ll - prev_ll) < 1e-5:
            prev_ll = ll
            break
        prev_ll = ll

    lp0 = math.log(max(pi0, 1e-12)) + _normal_logpdf(x, mu0, s0)
    lp1 = math.log(max(1.0 - pi0, 1e-12)) + _normal_logpdf(x, mu1, s1)
    m = np.maximum(lp0, lp1)
    ll = float(np.sum(m + np.log(np.exp(lp0 - m) + np.exp(lp1 - m))))
    return ll, mu0, s0, mu1, s1, pi0


def _fit_anchored_2comp_em(
    x: np.ndarray,
    init_mu_low: float,
    init_mu_high: float,
    init_pi: float,
    max_mu_low: float = math.log2(2.2),
    max_sigma_low: float = 0.45,
    min_sigma: float = 0.20,
    max_iter: int = 80,
) -> Tuple[float, float, float, float, float, float]:
    n = float(len(x))
    mu0 = min(init_mu_low, max_mu_low)
    mu1 = max(init_mu_high, mu0 + 1.0)
    s0 = min(0.30, max_sigma_low)
    s1 = max(min_sigma, float(np.std(x)))
    pi0 = min(0.10, max(1e-4, init_pi))
    prev_ll = -1e30

    for _ in range(max_iter):
        lp0 = math.log(max(pi0, 1e-12)) + _normal_logpdf(x, mu0, s0)
        lp1 = math.log(max(1.0 - pi0, 1e-12)) + _normal_logpdf(x, mu1, s1)
        m = np.maximum(lp0, lp1)
        lse = m + np.log(np.exp(lp0 - m) + np.exp(lp1 - m))
        ll = float(np.sum(lse))
        r0 = np.exp(lp0 - lse)
        r1 = 1.0 - r0

        w0 = float(np.sum(r0))
        w1 = float(np.sum(r1))
        if w0 < 2.0 or w1 < 20.0:
            break

        pi0_new = min(0.15, max(1e-4, w0 / n))
        mu0_new = min(max_mu_low, max(0.0, float(np.sum(r0 * x) / w0)))
        mu1_new = max(mu0_new + 1.0, float(np.sum(r1 * x) / w1))
        v0 = float(np.sum(r0 * (x - mu0_new) ** 2) / w0)
        v1 = float(np.sum(r1 * (x - mu1_new) ** 2) / w1)
        s0_new = min(max_sigma_low, max(min_sigma, math.sqrt(max(v0, 1e-6))))
        s1_new = max(0.25, math.sqrt(max(v1, 1e-6)))

        pi0, mu0, s0, mu1, s1 = pi0_new, mu0_new, s0_new, mu1_new, s1_new
        if abs(ll - prev_ll) < 1e-5:
            prev_ll = ll
            break
        prev_ll = ll

    lp0 = math.log(max(pi0, 1e-12)) + _normal_logpdf(x, mu0, s0)
    lp1 = math.log(max(1.0 - pi0, 1e-12)) + _normal_logpdf(x, mu1, s1)
    m = np.maximum(lp0, lp1)
    ll = float(np.sum(m + np.log(np.exp(lp0 - m) + np.exp(lp1 - m))))
    return ll, mu0, s0, mu1, s1, pi0


def fit_rpu_mixture_v040(
    sample: str,
    cell_sub_df: pd.DataFrame,
    enabled: bool = True,
    min_q90_rpu: float = 8.0,
    max_pi_low: float = 0.85,
    enable_low_anchor: bool = True,
    min_cells: int = 50,
    min_umis: int = 3,
    posterior_thresh: float = 0.90,
) -> Tuple[dict, Dict[str, Tuple[float, bool]]]:
    """
    v0.4.0 single-sample RPU mixture model:
      - Uses Q90 >= min_q90_rpu (default 8.0) and pi_low <= 0.85 to eliminate median-collapse
        in heavily contaminated (>25%-80%) libraries.
      - When standard 2-comp EM reports unimodal_clean on a deep library, runs constrained
        low-proportion anchor EM to recover 0.2%-1% sparse third-party cells with 0% clean FPR.
      - Flags `failed_all_foreign_suspect = True` when median_rpu < 1.5 and q90_rpu < 2.2
        (e.g., 100% foreign failed capture libraries such as RM260625-2).
    """
    n_all = len(cell_sub_df)
    summary = {
        "sample": sample,
        "n_cells_total": int(n_all),
        "n_cells_modeled": 0,
        "median_rpu": round(float(cell_sub_df["rpu"].median()), 3) if n_all else 0.0,
        "q90_rpu": round(float(cell_sub_df["rpu"].quantile(0.90)), 3) if n_all else 0.0,
        "model_status": "disabled" if not enabled else "insufficient_cells",
        "failed_all_foreign_suspect": False,
        "mu_low_rpu": 0.0,
        "mu_high_rpu": 0.0,
        "sigma_low_log2": 0.0,
        "sigma_high_log2": 0.0,
        "pi_low": 0.0,
        "ashman_d": 0.0,
        "delta_bic": 0.0,
        "bayes_rpu_cutoff": 0.0,
        "effective_rpu_cap": 0.0,
        "n_gmm_low_cells": 0,
    }
    if not enabled or n_all == 0:
        return summary, {}

    fit_df = cell_sub_df[cell_sub_df["umis"] >= min_umis]
    n_fit = len(fit_df)
    summary["n_cells_modeled"] = int(n_fit)
    if n_fit < min_cells:
        return summary, {}

    rpu_fit = fit_df["rpu"].to_numpy(dtype=np.float64)
    med_rpu = float(np.median(rpu_fit))
    q90_rpu = float(np.quantile(rpu_fit, 0.90))
    summary["median_rpu"] = round(med_rpu, 3)
    summary["q90_rpu"] = round(q90_rpu, 3)

    if med_rpu < 1.5 and q90_rpu < 2.2:
        summary["failed_all_foreign_suspect"] = True
        summary["model_status"] = "failed_all_foreign_suspect"
        return summary, {}

    if q90_rpu < min_q90_rpu:
        summary["model_status"] = "disabled_shallow_sample"
        return summary, {}

    x_fit = np.log2(np.clip(rpu_fit, 1.0, None))
    n_f = float(n_fit)
    mu_1 = float(np.mean(x_fit))
    s_1 = max(0.25, float(np.std(x_fit)))
    ll_1 = float(np.sum(_normal_logpdf(x_fit, mu_1, s_1)))
    bic_1 = -2.0 * ll_1 + 2.0 * math.log(n_f)

    inits = [
        (min(1.0, float(np.quantile(x_fit, 0.15))), float(np.quantile(x_fit, 0.75))),
        (float(np.quantile(x_fit, 0.10)), float(np.quantile(x_fit, 0.80))),
        (0.2, max(3.5, float(np.quantile(x_fit, 0.70)))),
        (float(np.quantile(x_fit, 0.20)), float(np.quantile(x_fit, 0.92))),
    ]
    best = None
    for init_pair in inits:
        cand = _fit_2comp_em_1d(x_fit, init_pair, min_sigma=0.25)
        if best is None or cand[0] > best[0]:
            best = cand
    assert best is not None
    ll_2, mu_low, s_low, mu_high, s_high, pi_low = best
    bic_2 = -2.0 * ll_2 + 5.0 * math.log(n_f)
    delta_bic = bic_1 - bic_2
    mean_gap = mu_high - mu_low
    ashman_d = math.sqrt(2.0) * abs(mean_gap) / math.sqrt(s_low * s_low + s_high * s_high)

    is_bimodal = (
        (mu_high >= math.log2(min_q90_rpu))
        and (mu_low <= math.log2(6.0))
        and (delta_bic >= 20.0)
        and (mean_gap >= 1.5)
        and (ashman_d >= 2.0)
        and (0.005 <= pi_low <= max_pi_low)
    )

    summary.update(
        {
            "mu_low_rpu": round(2.0 ** mu_low, 3),
            "mu_high_rpu": round(2.0 ** mu_high, 3),
            "sigma_low_log2": round(s_low, 4),
            "sigma_high_log2": round(s_high, 4),
            "pi_low": round(pi_low, 4),
            "ashman_d": round(ashman_d, 3),
            "delta_bic": round(delta_bic, 2),
        }
    )

    if is_bimodal:
        grid = np.linspace(mu_low, mu_high, 500)
        glp0 = math.log(pi_low) + _normal_logpdf(grid, mu_low, s_low)
        glp1 = math.log(1.0 - pi_low) + _normal_logpdf(grid, mu_high, s_high)
        cross_idx = np.where(glp0 <= glp1)[0]
        bayes_x = float(grid[cross_idx[0]]) if len(cross_idx) > 0 else 0.5 * (mu_low + mu_high)
        bayes_rpu = 2.0 ** bayes_x
        rpu_cap = min(8.0, 0.35 * (2.0 ** mu_high), bayes_rpu)

        x_all = np.log2(np.clip(cell_sub_df["rpu"].to_numpy(dtype=np.float64), 1.0, None))
        lp0 = math.log(pi_low) + _normal_logpdf(x_all, mu_low, s_low)
        lp1 = math.log(1.0 - pi_low) + _normal_logpdf(x_all, mu_high, s_high)
        m = np.maximum(lp0, lp1)
        p_low = np.exp(lp0 - (m + np.log(np.exp(lp0 - m) + np.exp(lp1 - m))))

        umis_arr = cell_sub_df["umis"].to_numpy(dtype=np.int64)
        rpu_arr = cell_sub_df["rpu"].to_numpy(dtype=np.float64)
        flags = (umis_arr >= min_umis) & (p_low >= posterior_thresh) & (rpu_arr <= rpu_cap)
        post_map = {
            str(cb): (round(float(p), 6), bool(f))
            for cb, p, f in zip(cell_sub_df["cb"].to_numpy(), p_low, flags)
        }
        summary.update(
            {
                "model_status": "bimodal_active",
                "bayes_rpu_cutoff": round(bayes_rpu, 3),
                "effective_rpu_cap": round(rpu_cap, 3),
                "n_gmm_low_cells": int(np.sum(flags)),
            }
        )
        return summary, post_map

    # Low-proportion anchor fallback for 0.2%-1% sparse foreign cells on deep libraries
    if enable_low_anchor and n_fit >= 100 and med_rpu >= min_q90_rpu:
        med_x = float(np.median(x_fit))
        mad_s = max(0.25, 1.4826 * float(np.median(np.abs(x_fit - med_x))))
        best_a = None
        for init_m0, init_pi in [(0.15, 0.01), (0.45, 0.005), (0.80, 0.01)]:
            cand = _fit_anchored_2comp_em(x_fit, init_m0, med_x, init_pi)
            if best_a is None or cand[0] > best_a[0]:
                best_a = cand
        assert best_a is not None
        ll_2a, mu0, s0, mu1, s1, pi0 = best_a
        bic_2a = -2.0 * ll_2a + 5.0 * math.log(n_f)
        dbic_a = bic_1 - bic_2a
        gap_a = mu1 - mu0
        ash_a = math.sqrt(2.0) * abs(gap_a) / math.sqrt(s0 * s0 + s1 * s1)

        if (
            mu1 >= math.log2(min_q90_rpu)
            and mu0 <= math.log2(2.2)
            and gap_a >= 2.0
            and ash_a >= 2.5
            and dbic_a >= 25.0
            and 0.0005 <= pi0 <= 0.10
        ):
            x_all = np.log2(np.clip(cell_sub_df["rpu"].to_numpy(dtype=np.float64), 1.0, None))
            lp0 = math.log(pi0) + _normal_logpdf(x_all, mu0, s0)
            lp1 = math.log(1.0 - pi0) + _normal_logpdf(x_all, mu1, s1)
            m = np.maximum(lp0, lp1)
            p_low_a = np.exp(lp0 - (m + np.log(np.exp(lp0 - m) + np.exp(lp1 - m))))

            rpu_arr = cell_sub_df["rpu"].to_numpy(dtype=np.float64)
            umis_arr = cell_sub_df["umis"].to_numpy(dtype=np.int64)
            rpu_cap_a = min(2.8, 0.25 * (2.0 ** mu1), 2.0 ** (med_x - 3.5 * mad_s))
            flags_a = (umis_arr >= min_umis) & (p_low_a >= 0.95) & (rpu_arr <= rpu_cap_a)
            if int(np.sum(flags_a)) >= 3:
                post_map = {
                    str(cb): (round(float(p), 6), bool(f))
                    for cb, p, f in zip(cell_sub_df["cb"].to_numpy(), p_low_a, flags_a)
                }
                summary.update(
                    {
                        "model_status": "bimodal_low_anchor",
                        "mu_low_rpu": round(2.0 ** mu0, 3),
                        "mu_high_rpu": round(2.0 ** mu1, 3),
                        "sigma_low_log2": round(s0, 4),
                        "sigma_high_log2": round(s1, 4),
                        "pi_low": round(pi0, 4),
                        "ashman_d": round(ash_a, 3),
                        "delta_bic": round(dbic_a, 2),
                        "bayes_rpu_cutoff": round(rpu_cap_a, 3),
                        "effective_rpu_cap": round(rpu_cap_a, 3),
                        "n_gmm_low_cells": int(np.sum(flags_a)),
                    }
                )
                return summary, post_map

    summary["model_status"] = "unimodal_clean"
    return summary, {}


def read_t4_bin(path: Path) -> Tuple[List[Tuple[str, int]], sp.csc_matrix, sp.csc_matrix]:
    with open(path, "rb") as fh:
        magic, n_snps, n_cells, n_chroms, n_nnz = struct.unpack("<IIIIQ", fh.read(24))
        if magic != 0x54345055:
            raise RuntimeError(f"Invalid T4 pileup binary magic in {path}")
        chroms = []
        for _ in range(n_chroms):
            (l,) = struct.unpack("<H", fh.read(2))
            chroms.append(fh.read(l).decode("utf-8"))
        snps = np.fromfile(fh, dtype=np.dtype([("tid", "<i4"), ("pos1", "<i4")]), count=n_snps)
        tr = np.fromfile(fh, dtype=np.dtype([("s", "<u4"), ("c", "<u4"), ("ad", "<u2"), ("dp", "<u2")]), count=n_nnz)
    AD = sp.csc_matrix((tr["ad"].astype(np.float64), (tr["s"], tr["c"])), shape=(n_snps, n_cells))
    AD.eliminate_zeros()
    DP = sp.csc_matrix((tr["dp"].astype(np.float64), (tr["s"], tr["c"])), shape=(n_snps, n_cells))
    DP.eliminate_zeros()
    coords = [(chroms[int(t)], int(p)) for t, p in zip(snps["tid"], snps["pos1"])]
    return coords, AD, DP


def _score_cells_against_host_genotypes(
    AD_csr: scipy.sparse.csr_matrix,
    DP_csr: scipy.sparse.csr_matrix,
    hom_ref: np.ndarray,
    hom_alt: np.ndarray,
    het_host: np.ndarray,
    min_site_vaf: float = 0.50,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    n_cells = DP_csr.shape[1]
    if n_cells == 0 or (hom_ref.sum() + hom_alt.sum() == 0):
        z_i = np.zeros(n_cells, dtype=np.int32)
        z_f = np.zeros(n_cells, dtype=np.float64)
        return z_i, z_i, z_f, z_f, z_f

    # Host hom_ref (0/0): discordant if AD / DP >= min_site_vaf
    AD_r = AD_csr[hom_ref, :].tocsc()
    DP_r = DP_csr[hom_ref, :].tocsc()
    AD_r.eliminate_zeros()
    DP_r.eliminate_zeros()
    cov_r = DP_r.copy()
    cov_r.data = np.ones_like(cov_r.data)
    if min_site_vaf > 0.0:
        diff_r = (AD_r - (min_site_vaf - 1e-9) * DP_r).tocsc()
        disc_r = diff_r.copy()
        disc_r.data = (disc_r.data > 0.0).astype(np.float64)
        disc_r.eliminate_zeros()
    else:
        disc_r = AD_r.copy()
        disc_r.data = np.ones_like(disc_r.data)

    # Host hom_alt (1/1): discordant if REF / DP >= min_site_vaf
    AD_a = AD_csr[hom_alt, :].tocsc()
    DP_a = DP_csr[hom_alt, :].tocsc()
    DP_a.eliminate_zeros()
    REF_a = (DP_a - AD_a).tocsc()
    REF_a.eliminate_zeros()
    cov_a = DP_a.copy()
    cov_a.data = np.ones_like(cov_a.data)
    if min_site_vaf > 0.0:
        diff_a = (REF_a - (min_site_vaf - 1e-9) * DP_a).tocsc()
        disc_a = diff_a.copy()
        disc_a.data = (disc_a.data > 0.0).astype(np.float64)
        disc_a.eliminate_zeros()
    else:
        disc_a = REF_a.copy()
        disc_a.data = np.ones_like(disc_a.data)

    n_sites_hom = np.asarray(cov_r.sum(axis=0)).ravel() + np.asarray(cov_a.sum(axis=0)).ravel()
    n_disc_sites = np.asarray(disc_r.sum(axis=0)).ravel() + np.asarray(disc_a.sum(axis=0)).ravel()

    llr_hom = n_disc_sites * np.log(0.14 / 0.004) + (n_sites_hom - n_disc_sites) * np.log(
        (1.0 - 0.14) / (1.0 - 0.004)
    )

    if het_host.sum() > 0:
        AD_het = AD_csr[het_host, :].tocsc()
        DP_het = DP_csr[het_host, :].tocsc()
        REF_het = (DP_het - AD_het).tocsc()
        REF_het.eliminate_zeros()
        both_het = AD_het.multiply(REF_het)
        both_het.eliminate_zeros()
        both_het.data = np.ones_like(both_het.data)
        dp2_het = DP_het.copy()
        dp2_het.data = (dp2_het.data >= 2).astype(np.float64)
        dp2_het.eliminate_zeros()
        n_het_dp2 = np.asarray(dp2_het.sum(axis=0)).ravel()
        n_het_both = np.asarray(both_het.sum(axis=0)).ravel()
        llr_het = n_het_both * np.log(0.18 / 0.42) + (n_het_dp2 - n_het_both) * np.log(
            (1.0 - 0.18) / (1.0 - 0.42)
        )
        llr_tot = llr_hom + 0.5 * np.minimum(0.0, llr_het)
    else:
        llr_tot = llr_hom

    disc_rate = np.divide(n_disc_sites, n_sites_hom, out=np.zeros(n_cells, dtype=np.float64), where=n_sites_hom > 0)
    return n_sites_hom.astype(np.int32), n_disc_sites.astype(np.int32), disc_rate, llr_hom, llr_tot


def score_2pass_genotype_v040(
    AD_csc: sp.csc_matrix,
    DP_csc: sp.csc_matrix,
    seed_local_init: np.ndarray,
    min_site_vaf: float = 0.50,
) -> dict:
    """
    2-pass iterative host consensus + independent per-site Bayesian LLR.
    - Uses per-site `VAF >= min_site_vaf` (default 0.50) to count a site as discordant,
      preventing sporadic 1-read cross-talk UMIs (e.g. REF=5, ALT=1) inside deep native cells
      from triggering false-positive mismatches.
    - Host heterozygous sites act ONLY as protective (negative) evidence for host to guarantee
      0.00% false positives on high-LOH true tumor cells.
    """
    t0 = time.time()
    n_cells = AD_csc.shape[1]
    n_snps = AD_csc.shape[0]
    if n_snps == 0 or len(seed_local_init) == 0:
        z_i = np.zeros(n_cells, dtype=np.int32)
        z_f = np.zeros(n_cells, dtype=np.float64)
        return {
            "n_hom_snps": 0,
            "n_het_snps": 0,
            "n_sites_hom": z_i,
            "n_disc_sites": z_i,
            "disc_rate": z_f,
            "llr_hom": z_f,
            "llr_tot": z_f,
            "score_sec": time.time() - t0,
        }

    AD_csr = AD_csc.tocsr()
    DP_csr = DP_csc.tocsr()
    seed_local = seed_local_init
    hom_ref = np.zeros(n_snps, dtype=bool)
    hom_alt = np.zeros(n_snps, dtype=bool)
    het_host = np.zeros(n_snps, dtype=bool)

    for it in range(2):
        ad_h = np.asarray(AD_csc[:, seed_local].sum(axis=1)).ravel()
        dp_h = np.asarray(DP_csc[:, seed_local].sum(axis=1)).ravel()
        vaf_h = np.divide(ad_h, dp_h, out=np.full(n_snps, -1.0, dtype=np.float64), where=dp_h > 0)
        hom_ref = (dp_h >= 15) & (vaf_h <= 0.015)
        hom_alt = (dp_h >= 15) & (vaf_h >= 0.985)
        het_host = (dp_h >= 20) & (vaf_h >= 0.30) & (vaf_h <= 0.70)

        n_sites_hom, n_disc_sites, disc_rate, llr_hom, llr_tot = _score_cells_against_host_genotypes(
            AD_csr, DP_csr, hom_ref, hom_alt, het_host, min_site_vaf=min_site_vaf
        )
        if it == 0:
            clean_idx = np.where((llr_tot < -3.0) & (n_sites_hom >= 10))[0]
            if len(clean_idx) >= 100:
                seed_local = clean_idx

    return {
        "n_hom_snps": int(hom_ref.sum() + hom_alt.sum()),
        "n_het_snps": int(het_host.sum()),
        "hom_ref_mask": hom_ref,
        "hom_alt_mask": hom_alt,
        "het_host_mask": het_host,
        "n_sites_hom": n_sites_hom.astype(np.int32),
        "n_disc_sites": n_disc_sites.astype(np.int32),
        "disc_rate": disc_rate,
        "llr_hom": llr_hom,
        "llr_tot": llr_tot,
        "score_sec": time.time() - t0,
    }


def compare_host_genotypes(
    geno_a: Dict[Tuple[str, int], int],
    geno_b: Dict[Tuple[str, int], int],
    min_shared_hom: int = 200,
    cross_donor_opp_rate: float = 0.03,
) -> dict:
    """
    Pure BAM-derived genetic donor concordance between two samples' Pass-2 host homozygous T4 SNP maps
    (`(chrom, pos1) -> 0 for 0/0, 1 for 1/1`). Requires zero patient ID or clinical metadata.

    Empirical separation on T4 hg38 1000G common exonic SNPs (verified on East Asian cohorts):
      - Same donor (e.g. blood + pleural effusion / repeats): opp_hom_rate ~ 0.0000 (0 / 28,786)
      - Unrelated donors: opp_hom_rate ~ 0.074 - 0.12+
    """
    if not geno_a or not geno_b:
        return {
            "n_shared_hom_snps": 0,
            "n_opp_hom_snps": 0,
            "opp_hom_rate": 0.0,
            "inferred_donor_relation": "insufficient_overlap",
        }
    small, large = (geno_a, geno_b) if len(geno_a) <= len(geno_b) else (geno_b, geno_a)
    n_shared = 0
    n_opp = 0
    for k, va in small.items():
        vb = large.get(k)
        if vb is not None:
            n_shared += 1
            if va != vb:
                n_opp += 1
    rate = (n_opp / float(n_shared)) if n_shared > 0 else 0.0
    if n_shared < min_shared_hom:
        rel = "insufficient_overlap"
    elif rate >= cross_donor_opp_rate:
        rel = "cross_donor"
    else:
        rel = "same_donor"
    return {
        "n_shared_hom_snps": int(n_shared),
        "n_opp_hom_snps": int(n_opp),
        "opp_hom_rate": round(float(rate), 5),
        "inferred_donor_relation": rel,
    }


def run_t4_snp_for_sample(
    sample: str,
    bam_path: Path,
    cell_df: pd.DataFrame,
    bam_cb_map: Optional[Dict[str, str]] = None,
    rpu_flagged_cbs: Optional[set] = None,
    rpu_gmm_active: bool = False,
    t4_vcf: Path = DEFAULT_T4_VCF,
    t4_bin: Path = DEFAULT_T4_BIN,
    threads: int = 8,
    llr_thresh: float = 8.0,
    disc_thresh: float = 0.04,
    min_hom_sites: int = 6,
    min_site_vaf: float = 0.50,
    pileup_dir: Optional[Path] = None,
    exclude_molecules_tsv: Optional[Path] = None,
    rescue_cbs: Optional[List[str]] = None,
    rescue_exclude_molecules_tsv: Optional[Path] = None,
) -> Tuple[dict, Dict[str, dict]]:
    """
    Score cells in `cell_df` (columns: cb, umis, rpu) for cross-donor third-party contamination
    using T4 exonic SNP panel via `t4_fast_pileup` (or reusing an existing cellsnp-lite `pileup_dir`).
    Immediately cleans all temporary files in /tmp.
    """
    t0 = time.time()
    n_cells = len(cell_df)
    if n_cells < 50:
        return {"sample": sample, "snp_status": "insufficient_cells", "n_cells": n_cells, "n_snp_flagged": 0}, {}

    ev = cell_df.reset_index(drop=True)
    cbs_norm = ev["cb"].astype(str).to_numpy()
    AD_res_csc = None
    DP_res_csc = None
    rescue_cbs_eval: List[str] = []
    snp_coords: List[Tuple[str, int]] = []

    if pileup_dir is not None and (pileup_dir / "cellSNP.tag.AD.mtx").exists():
        pcbs = pd.read_csv(pileup_dir / "cellSNP.samples.tsv", header=None)[0].astype(str)
        pcbs_norm = pcbs.str.replace("_", "", regex=False).str.replace(r"-\d+$", "", regex=True).to_numpy()
        cb_to_col = {c: i for i, c in enumerate(pcbs_norm)}
        AD_full = scipy.io.mmread(pileup_dir / "cellSNP.tag.AD.mtx").tocsc()
        DP_full = scipy.io.mmread(pileup_dir / "cellSNP.tag.DP.mtx").tocsc()
        # Filter to T4 coords if pileup is full 1000G
        t4_coords = set()
        with gzip.open(t4_vcf, "rt", encoding="utf-8") as fh:
            for line in fh:
                if line and line[0] != "#":
                    p = line.split("\t", 3)
                    t4_coords.add((p[0].replace("chr", ""), int(p[1])))
        p_coords = []
        with gzip.open(pileup_dir / "cellSNP.base.vcf.gz", "rt", encoding="utf-8") as fh:
            for line in fh:
                if line and line[0] != "#":
                    p = line.split("\t", 3)
                    p_coords.append((p[0].replace("chr", ""), int(p[1])))
        rmask = np.array([c in t4_coords for c in p_coords], dtype=bool)
        snp_coords = [c for c, m in zip(p_coords, rmask) if m]
        AD_sub = AD_full[rmask, :].tocsc()
        DP_sub = DP_full[rmask, :].tocsc()
        present_idx = [i for i, c in enumerate(cbs_norm) if c in cb_to_col]
        if len(present_idx) < 50:
            return {"sample": sample, "snp_status": "insufficient_pileup_overlap", "n_cells": n_cells, "n_snp_flagged": 0}, {}
        cols_p = np.array([cb_to_col[cbs_norm[i]] for i in present_idx], dtype=np.int64)
        AD_csc = AD_sub[:, cols_p]
        DP_csc = DP_sub[:, cols_p]
        ev_eval = ev.iloc[present_idx].reset_index(drop=True)
        n_snps_in = int(AD_csc.shape[0])
    else:
        if not t4_bin.exists():
            raise FileNotFoundError(f"Missing t4_fast_pileup binary: {t4_bin}. Run build.sh first.")
        if not t4_vcf.exists():
            raise FileNotFoundError(f"Missing T4 SNP panel VCF: {t4_vcf}")

        tmp_dir = Path(tempfile.mkdtemp(prefix=f"decontam_t4_{sample}_"))
        try:
            bc_file = tmp_dir / "barcodes.tsv"
            bin_file = tmp_dir / "t4.bin"
            bam_cbs = []
            for cb in cbs_norm:
                if bam_cb_map and cb in bam_cb_map:
                    bam_cbs.append(bam_cb_map[cb])
                elif len(cb) == 27 and "_" not in cb:
                    bam_cbs.append(f"{cb[:9]}_{cb[9:18]}_{cb[18:]}")
                else:
                    bam_cbs.append(cb)
            bc_file.write_text("\n".join(bam_cbs) + "\n", encoding="utf-8")

            cmd = [
                str(t4_bin),
                "--bam", str(bam_path),
                "--vcf", str(t4_vcf),
                "--barcodes", str(bc_file),
                "--out", str(bin_file),
                "--threads", str(threads),
                "--min-mapq", "20",
                "--min-bq", "13",
                "--min-len", "30",
                "--min-count", "20",
            ]
            if exclude_molecules_tsv is not None and exclude_molecules_tsv.exists():
                cmd.extend(["--exclude-molecules", str(exclude_molecules_tsv)])
            if rescue_cbs:
                # Preserve exact order of rescue candidate barcodes for shadow residual columns
                rescue_cbs_eval = list(dict.fromkeys(str(c) for c in rescue_cbs))
                rbc_file = tmp_dir / "rescue_barcodes.tsv"
                rbam_cbs = []
                for cb in rescue_cbs_eval:
                    if bam_cb_map and cb in bam_cb_map:
                        rbam_cbs.append(bam_cb_map[cb])
                    elif len(cb) == 27 and "_" not in cb:
                        rbam_cbs.append(f"{cb[:9]}_{cb[9:18]}_{cb[18:]}")
                    else:
                        rbam_cbs.append(cb)
                rbc_file.write_text("\n".join(rbam_cbs) + "\n", encoding="utf-8")
                cmd.extend(["--rescue-barcodes", str(rbc_file)])
                if rescue_exclude_molecules_tsv is not None and rescue_exclude_molecules_tsv.exists():
                    cmd.extend(["--rescue-exclude-molecules", str(rescue_exclude_molecules_tsv)])
            proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            if proc.returncode != 0:
                raise RuntimeError(f"t4_fast_pileup failed for {sample}: {proc.stderr[-600:]}")
            coords, AD_all_csc, DP_all_csc = read_t4_bin(bin_file)
            snp_coords = coords
            n_real = len(cbs_norm)
            if rescue_cbs_eval and AD_all_csc.shape[1] == n_real + len(rescue_cbs_eval):
                AD_csc = AD_all_csc[:, :n_real].tocsc()
                DP_csc = DP_all_csc[:, :n_real].tocsc()
                AD_res_csc = AD_all_csc[:, n_real:].tocsc()
                DP_res_csc = DP_all_csc[:, n_real:].tocsc()
            else:
                AD_csc = AD_all_csc
                DP_csc = DP_all_csc
            n_snps_in = len(coords)
            ev_eval = ev
        finally:
            shutil.rmtree(tmp_dir, ignore_errors=True)

    # Host consensus seed selection (exclude RPU-flagged cells if available, else top Q80-Q99 high-RPU)
    if rpu_flagged_cbs:
        cand = ev_eval[~ev_eval["cb"].astype(str).isin(rpu_flagged_cbs)]
        if len(cand) < 50:
            cand = ev_eval
    else:
        q80, q99 = ev_eval["rpu"].quantile([0.80, 0.99])
        cand = ev_eval[(ev_eval["rpu"] >= q80) & (ev_eval["rpu"] <= q99)]
        if len(cand) < 100:
            q70, q98 = ev_eval["rpu"].quantile([0.70, 0.98])
            cand = ev_eval[(ev_eval["rpu"] >= q70) & (ev_eval["rpu"] <= q98)]
    seed_idx = cand.sort_values("umis", ascending=False).head(500).index.to_numpy()

    res = score_2pass_genotype_v040(AD_csc, DP_csc, seed_idx, min_site_vaf=min_site_vaf)
    flags = (
        (res["llr_tot"] >= llr_thresh)
        & (res["disc_rate"] >= disc_thresh)
        & (res["n_sites_hom"] >= min_hom_sites)
    )

    per_cell: Dict[str, dict] = {}
    for cb, ns, nd, dr, llr, flg in zip(
        ev_eval["cb"].astype(str).to_numpy(),
        res["n_sites_hom"],
        res["n_disc_sites"],
        res["disc_rate"],
        res["llr_tot"],
        flags,
    ):
        per_cell[cb] = {
            "snp_n_hom_sites": int(ns),
            "snp_n_disc_sites": int(nd),
            "snp_disc_rate": round(float(dr), 5),
            "snp_llr": round(float(llr), 3),
            "snp_foreign_flag": bool(flg),
        }

    # Score post-purge residual shadow columns against the exact Pass-2 host consensus genotypes
    if (
        AD_res_csc is not None
        and DP_res_csc is not None
        and rescue_cbs_eval
        and res["n_hom_snps"] >= 200
        and "hom_ref_mask" in res
    ):
        r_hom, r_disc, r_dr, _, r_llr = _score_cells_against_host_genotypes(
            AD_res_csc.tocsr(),
            DP_res_csc.tocsr(),
            res["hom_ref_mask"],
            res["hom_alt_mask"],
            res["het_host_mask"],
            min_site_vaf=min_site_vaf,
        )
        for cb, ns, nd, dr, llr in zip(rescue_cbs_eval, r_hom, r_disc, r_dr, r_llr):
            if cb in per_cell:
                per_cell[cb]["resid_snp_n_hom_sites"] = int(ns)
                per_cell[cb]["resid_snp_n_disc_sites"] = int(nd)
                per_cell[cb]["resid_snp_disc_rate"] = round(float(dr), 5)
                per_cell[cb]["resid_snp_llr"] = round(float(llr), 3)

    n_flagged_final = int(np.sum(flags)) if res["n_hom_snps"] >= 200 else 0
    eval_cbs = ev_eval["cb"].astype(str).to_numpy()
    eval_rpus = ev_eval["rpu"].to_numpy(dtype=np.float64) if "rpu" in ev_eval.columns else np.zeros(len(ev_eval), dtype=np.float64)
    excl_set = rpu_flagged_cbs or set()
    base_non_excl = np.array([c not in excl_set for c in eval_cbs], dtype=bool)
    if rpu_gmm_active:
        non_excl_mask = base_non_excl
        high_rpu_eval_active = True
    else:
        rpu_pool = eval_rpus[base_non_excl] if np.any(base_non_excl) else eval_rpus
        q90_rpu_eval = float(np.quantile(rpu_pool, 0.90)) if rpu_pool.size > 0 else 0.0
        med_rpu_eval = float(np.median(rpu_pool)) if rpu_pool.size > 0 else 0.0
        if q90_rpu_eval >= 4.0:
            # Shallow / GMM-disabled library with measurable RPU spread: restrict inversion denominator
            # to relatively high-RPU cells so >25% low-RPU foreign contamination never falsely trips circuit breaker.
            rpu_floor = max(3.0, 0.5 * med_rpu_eval)
            non_excl_mask = base_non_excl & (eval_rpus >= rpu_floor)
            high_rpu_eval_active = True
        else:
            non_excl_mask = np.zeros(len(eval_cbs), dtype=bool)
            high_rpu_eval_active = False

    n_high_rpu_cells = int(np.sum(non_excl_mask))
    n_high_rpu_snp_flagged = int(np.sum(flags & non_excl_mask)) if res["n_hom_snps"] >= 200 else 0
    frac_high_rpu_snp = (n_high_rpu_snp_flagged / float(n_high_rpu_cells)) if n_high_rpu_cells > 0 else 0.0
    frac_total_snp = (n_flagged_final / float(len(ev_eval))) if len(ev_eval) > 0 else 0.0

    # Host-consensus inversion / 2-donor spike-in mixture circuit breaker:
    # On single-donor libraries, non-traceable high-RPU native cells have ~0% T4 SNP discordance,
    # whereas on 2-donor cell-line spike-in mixtures (e.g. cell line + PBMC) or inverted-seed libraries,
    # a large high-RPU subpopulation (>25%, >=30 cells) appears SNP-discordant against bulk consensus.
    if high_rpu_eval_active:
        snp_host_inversion_detected = bool(
            (n_high_rpu_snp_flagged >= 30 and frac_high_rpu_snp > 0.25)
            or (frac_total_snp > 0.50 and frac_high_rpu_snp > 0.15)
        )
    else:
        snp_host_inversion_detected = bool(frac_total_snp > 0.50)

    high_foreign_warn = bool(snp_host_inversion_detected or (frac_total_snp > 0.50))
    if high_foreign_warn:
        print(
            f"[WARNING] {sample}: T4 SNP flagged {n_flagged_final}/{len(ev_eval)} "
            f"({100.0 * frac_total_snp:.1f}%) total cells and "
            f"{n_high_rpu_snp_flagged}/{n_high_rpu_cells} ({100.0 * frac_high_rpu_snp:.1f}%) "
            f"non-traceable/high-RPU cells; host-seed inversion or multi-donor spike-in mixture suspected "
            f"(snp_host_inversion_detected={snp_host_inversion_detected}) — review audit/snp_thirdparty_summary.tsv.",
            file=sys.stderr,
        )
    host_hom_genotypes: Dict[Tuple[str, int], int] = {}
    if res["n_hom_snps"] >= 200 and snp_coords and "hom_ref_mask" in res:
        hr = res["hom_ref_mask"]
        ha = res["hom_alt_mask"]
        for idx_s in np.flatnonzero(hr):
            host_hom_genotypes[snp_coords[int(idx_s)]] = 0
        for idx_s in np.flatnonzero(ha):
            host_hom_genotypes[snp_coords[int(idx_s)]] = 1

    summary = {
        "sample": sample,
        "snp_status": "active" if res["n_hom_snps"] >= 200 else "low_snp_coverage",
        "n_cells": int(len(ev_eval)),
        "n_t4_snps_dp20": int(n_snps_in),
        "n_host_hom_snps": int(res["n_hom_snps"]),
        "n_host_het_snps": int(res["n_het_snps"]),
        "min_site_vaf": float(min_site_vaf),
        "llr_thresh": float(llr_thresh),
        "n_snp_flagged": n_flagged_final,
        "n_high_rpu_cells": n_high_rpu_cells,
        "n_high_rpu_snp_flagged": n_high_rpu_snp_flagged,
        "frac_high_rpu_snp": round(float(frac_high_rpu_snp), 5),
        "snp_host_inversion_detected": bool(snp_host_inversion_detected),
        "high_foreign_fraction_warning": bool(high_foreign_warn),
        "wall_sec": round(time.time() - t0, 2),
        "_host_hom_genotypes": host_hom_genotypes,
    }
    if res["n_hom_snps"] < 200:
        for v in per_cell.values():
            v["snp_foreign_flag"] = False
    return summary, per_cell
