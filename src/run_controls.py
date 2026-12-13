"""Swarm the Nulls: Run 2,500 synthetic Kardashev-shell injections and 3,000 null controls
BEFORE unblinding any real G-HAT target galaxy.

Strictly uses at most 2 worker processes (shared machine rule).
Uses a 50/50 train/test split on real AGN & ULIRG catalogs so null-control FPR is evaluated
out-of-sample with zero data leakage.
"""
from __future__ import annotations

import json
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

from src.color_anomaly import ColorAnomalyScorer, MAG_COLS
from src.cross_validator import CrossMatchEvidence, evaluate_vetoes
from src.sed_fitter import fit_sed, synthesize_kardashev_mags

ROOT = Path(__file__).resolve().parent.parent
CALIB_DIR = ROOT / "data" / "calibration"
RESULTS_DIR = ROOT / "results"


def _fit_sed_batch(args: Tuple[np.ndarray, np.ndarray]) -> List[Dict]:
    mags_arr, errs_arr = args
    out = []
    for i in range(len(mags_arr)):
        res = fit_sed(mags_arr[i], errs_arr[i])
        out.append(res.to_dict())
    return out


def _parallel_fit_sed(mags_arr: np.ndarray, errs_arr: np.ndarray, n_workers: int = 2) -> List[Dict]:
    n = len(mags_arr)
    if n_workers <= 1 or n < 50:
        return _fit_sed_batch((mags_arr, errs_arr))
    mid = n // 2
    chunks = [
        (mags_arr[:mid], errs_arr[:mid]),
        (mags_arr[mid:], errs_arr[mid:]),
    ]
    with ProcessPoolExecutor(max_workers=2) as ex:
        parts = list(ex.map(_fit_sed_batch, chunks))
    return parts[0] + parts[1]


def run_all_controls(seed: int = 42, n_workers: int = 2) -> Dict:
    t0 = time.time()
    rng = np.random.default_rng(seed)

    df_norm = pd.read_csv(CALIB_DIR / "normal_2mrs.csv")
    df_agn = pd.read_csv(CALIB_DIR / "agn_vv10.csv")
    df_ulirg = pd.read_csv(CALIB_DIR / "ulirg_iras.csv")

    # Deterministic 50/50 train/test split for out-of-sample FPR evaluation
    def split_half(df: pd.DataFrame) -> Tuple[pd.DataFrame, pd.DataFrame]:
        idx = rng.permutation(len(df))
        h = len(df) // 2
        return df.iloc[idx[:h]].reset_index(drop=True), df.iloc[idx[h:]].reset_index(drop=True)

    norm_tr, norm_te = split_half(df_norm)
    agn_tr, agn_te = split_half(df_agn)
    ulirg_tr, ulirg_te = split_half(df_ulirg)

    # Fit Estimator B strictly on training halves
    scorer = ColorAnomalyScorer(random_state=seed).fit(norm_tr, agn_tr, ulirg_tr)

    # -------------------------------------------------------------------------
    # 1. SYNTHETIC KARDASHEV-SHELL INJECTIONS (N = 2,500)
    # -------------------------------------------------------------------------
    n_inj = 2500
    base_mags_pool = norm_te[list(MAG_COLS)].to_numpy(dtype=float)
    gammas_true = rng.uniform(0.10, 0.90, size=n_inj)
    temps_true = rng.uniform(100.0, 600.0, size=n_inj)
    zs_true = rng.uniform(0.0, 0.04, size=n_inj)

    inj_mags = np.empty((n_inj, 7), dtype=float)
    inj_errs = np.empty((n_inj, 7), dtype=float)
    for i in range(n_inj):
        base = base_mags_pool[rng.integers(0, len(base_mags_pool))]
        inj_mags[i], inj_errs[i] = synthesize_kardashev_mags(
            base, float(gammas_true[i]), float(temps_true[i]), rng, z=float(zs_true[i])
        )

    print(f"Running Estimator A on {n_inj} synthetic Kardashev injections...")
    inj_sed = _parallel_fit_sed(inj_mags, inj_errs, n_workers=n_workers)
    inj_rows = []
    for i in range(n_inj):
        sa = inj_sed[i]
        sb = scorer.score_mags(inj_mags[i]).to_dict()
        # Clean extragalactic host metadata (isolated galaxy, no AGN/starburst label, clean WISE flags)
        ev = CrossMatchEvidence(
            n_gaia_6arcsec=1,
            n_gaia_12arcsec_bright=1,
            gaia_brightest_g_6=16.5,
            gaia_in_galaxy_6=True,
            wise_cc_flags="0000",
            simbad_otype="G",
            simbad_z=float(zs_true[i]),
            legacy_in_footprint=True,
            legacy_n_peaks_12=1,
        )
        sc = evaluate_vetoes(ev, delta_bic_bb_mbb=sa["delta_bic_bb_mbb"]).to_dict()
        inj_rows.append({
            "gamma_true": float(gammas_true[i]),
            "t_waste_true": float(temps_true[i]),
            "z_true": float(zs_true[i]),
            "gamma_bb": sa["gamma_bb"],
            "t_waste_bb": sa["t_waste_bb"],
            "red_chi2_bb": sa["red_chi2_bb"],
            "delta_bic_bb_agn": sa["delta_bic_bb_agn"],
            "pass_a": bool(sa["pass_estimator_a"]),
            "pass_b": bool(sb["pass_estimator_b"]),
            "pass_c": bool(sc["pass_estimator_c"]),
            "pass_ab": bool(sa["pass_estimator_a"] and sb["pass_estimator_b"]),
            "pass_abc": bool(sa["pass_estimator_a"] and sb["pass_estimator_b"] and sc["pass_estimator_c"]),
        })
    df_inj = pd.DataFrame(inj_rows)

    # -------------------------------------------------------------------------
    # 2. NULL CONTROLS (N = 3,000 total)
    #    - 800 held-out Known ULIRGs/LIRGs (real + noise-perturbed)
    #    - 800 held-out Known AGN (real + noise-perturbed)
    #    - 1,000 Scrambled-catalog nulls (random band/source permutation)
    #    - 400 Foreground-star / beam-blend contaminants
    # -------------------------------------------------------------------------
    err_cols = ["e_Jmag", "e_Hmag", "e_Kmag", "e_W1mag", "e_W2mag", "e_W3mag", "e_W4mag"]

    def sample_null_class(df_pool: pd.DataFrame, n_target: int) -> Tuple[np.ndarray, np.ndarray]:
        m_pool = df_pool[list(MAG_COLS)].to_numpy(dtype=float)
        e_pool = df_pool[err_cols].fillna(0.05).to_numpy(dtype=float)
        m_out = np.empty((n_target, 7), dtype=float)
        e_out = np.empty((n_target, 7), dtype=float)
        for i in range(n_target):
            j = i if i < len(m_pool) else int(rng.integers(0, len(m_pool)))
            e_out[i] = np.clip(e_pool[j], 0.02, 0.30)
            if i < len(m_pool):
                m_out[i] = m_pool[j]
            else:
                m_out[i] = m_pool[j] + rng.normal(0.0, e_out[i])
        return m_out, e_out

    m_ulirg, e_ulirg = sample_null_class(ulirg_te, 800)
    m_agn, e_agn = sample_null_class(agn_te, 800)

    # 1,000 scrambled-catalog nulls: pair 2MASS (J,H,Ks) from one normal/ULIRG galaxy with WISE (W1..W4) from another
    pool_all = np.vstack([
        norm_te[list(MAG_COLS)].to_numpy(dtype=float),
        ulirg_te[list(MAG_COLS)].to_numpy(dtype=float),
        agn_te[list(MAG_COLS)].to_numpy(dtype=float),
    ])
    m_scram = np.empty((1000, 7), dtype=float)
    e_scram = np.full((1000, 7), 0.05, dtype=float)
    for i in range(1000):
        # Half: 2MASS from source A, WISE from source B; Half: independent bandwise shuffle of colors anchored at W1
        if i < 500:
            a = pool_all[rng.integers(0, len(pool_all))]
            b = pool_all[rng.integers(0, len(pool_all))]
            # Normalize W1 offset so it simulates a plausible cross-match magnitude
            shift = a[2] - b[2] + rng.normal(0.0, 0.5)
            m_scram[i, :3] = a[:3]
            m_scram[i, 3:] = b[3:] + shift
        else:
            # Independent bandwise color permutation
            base_w1 = pool_all[rng.integers(0, len(pool_all)), 3]
            colors = np.array([
                pool_all[rng.integers(0, len(pool_all)), k] - pool_all[rng.integers(0, len(pool_all)), k + 1]
                for k in range(6)
            ])
            # Reconstruct magnitudes from W1 outward
            m = np.empty(7, dtype=float)
            m[3] = base_w1
            m[2] = m[3] + colors[2]
            m[1] = m[2] + colors[1]
            m[0] = m[1] + colors[0]
            m[4] = m[3] - colors[3]
            m[5] = m[4] - colors[4]
            m[6] = m[5] - colors[5]
            m_scram[i] = m

    # 400 foreground-star / beam-blend contaminants:
    # A normal galaxy blended with a dusty AGB/YSO star or warm background source in W3/W4
    m_blend = np.empty((400, 7), dtype=float)
    e_blend = np.full((400, 7), 0.05, dtype=float)
    for i in range(400):
        base = base_mags_pool[rng.integers(0, len(base_mags_pool))]
        # Inject strong warm MIR contamination that mimics gamma ~ 0.3-0.8, T ~ 150-450 K
        m_blend[i], e_blend[i] = synthesize_kardashev_mags(
            base, float(rng.uniform(0.30, 0.85)), float(rng.uniform(150.0, 450.0)), rng
        )

    null_mags = np.vstack([m_ulirg, m_agn, m_scram, m_blend])
    null_errs = np.vstack([e_ulirg, e_agn, e_scram, e_blend])
    null_classes = (
        ["ulirg"] * 800
        + ["agn"] * 800
        + ["scrambled"] * 1000
        + ["blend_fgstar"] * 400
    )

    print(f"Running Estimator A on {len(null_mags)} null controls...")
    null_sed = _parallel_fit_sed(null_mags, null_errs, n_workers=n_workers)
    null_rows = []
    for i, cls in enumerate(null_classes):
        sa = null_sed[i]
        sb = scorer.score_mags(null_mags[i]).to_dict()
        # Realistic Estimator C metadata per null class
        if cls == "ulirg":
            # 80% cataloged as SBG/ULIRG/H2G in SIMBAD/NED; 20% uncataloged generic 'G'
            otype = "SBG" if (i % 5 != 0) else "G"
            ev = CrossMatchEvidence(simbad_otype=otype, wise_cc_flags="0000")
        elif cls == "agn":
            # 85% cataloged as Sy1/Sy2/AGN/QSO in SIMBAD/NED; 15% uncataloged generic 'G'
            otype = "Sy2" if (i % 20 >= 3) else "G"
            ev = CrossMatchEvidence(simbad_otype=otype, wise_cc_flags="0000")
        elif cls == "scrambled":
            # Scrambled catalogs have no special catalog veto (tests pure photometry A+B!)
            ev = CrossMatchEvidence(simbad_otype="G", wise_cc_flags="0000")
        else:
            # Foreground star (50%) or 12" beam blend (50%)
            if i % 2 == 0:
                ev = CrossMatchEvidence(
                    n_gaia_6arcsec=1, gaia_brightest_g_6=14.2,
                    gaia_max_plx_snr_6=18.0, gaia_max_plx_mas_6=1.5,
                    gaia_max_pm_snr_6=12.0, gaia_max_pm_masyr_6=8.5,
                )
            else:
                ev = CrossMatchEvidence(
                    n_gaia_12arcsec_bright=2, gaia_second_flux_ratio_12=0.45,
                    legacy_in_footprint=True, legacy_n_peaks_12=2,
                    legacy_second_peak_ratio=0.5, legacy_peak_sep_arcsec=5.2,
                )
        sc = evaluate_vetoes(ev, delta_bic_bb_mbb=sa["delta_bic_bb_mbb"]).to_dict()
        null_rows.append({
            "null_class": cls,
            "gamma_bb": sa["gamma_bb"],
            "t_waste_bb": sa["t_waste_bb"],
            "red_chi2_bb": sa["red_chi2_bb"],
            "delta_bic_bb_agn": sa["delta_bic_bb_agn"],
            "delta_bic_bb_mbb": sa["delta_bic_bb_mbb"],
            "d_norm": sb["d_norm"],
            "d_astro_min": sb["d_astro_min"],
            "pass_a": bool(sa["pass_estimator_a"]),
            "pass_b": bool(sb["pass_estimator_b"]),
            "pass_c": bool(sc["pass_estimator_c"]),
            "pass_ab": bool(sa["pass_estimator_a"] and sb["pass_estimator_b"]),
            "pass_abc": bool(sa["pass_estimator_a"] and sb["pass_estimator_b"] and sc["pass_estimator_c"]),
        })
    df_null = pd.DataFrame(null_rows)

    # -------------------------------------------------------------------------
    # 3. COMPUTE EXACT METRICS & EVALUATE FREEZE.md PASS GATES
    # -------------------------------------------------------------------------
    high_g_mask = (df_inj["gamma_true"] >= 0.40) & (df_inj["t_waste_true"] >= 150.0) & (df_inj["t_waste_true"] <= 450.0)
    df_hi = df_inj[high_g_mask]
    med_abs_gamma_err = float(np.median(np.abs(df_hi["gamma_bb"] - df_hi["gamma_true"])))

    inj_metrics = {
        "n_total": int(len(df_inj)),
        "all_recovery_a": float(df_inj["pass_a"].mean()),
        "all_recovery_b": float(df_inj["pass_b"].mean()),
        "all_recovery_abc": float(df_inj["pass_abc"].mean()),
        "n_high_gamma_150_450K": int(len(df_hi)),
        "high_gamma_recovery_a": float(df_hi["pass_a"].mean()),
        "high_gamma_recovery_b": float(df_hi["pass_b"].mean()),
        "high_gamma_recovery_abc": float(df_hi["pass_abc"].mean()),
        "high_gamma_median_abs_gamma_err": med_abs_gamma_err,
    }

    null_metrics = {
        "n_total": int(len(df_null)),
        "overall_fpr_a": float(df_null["pass_a"].mean()),
        "overall_fpr_b": float(df_null["pass_b"].mean()),
        "overall_fpr_ab_photometry_only": float(df_null["pass_ab"].mean()),
        "overall_fpr_abc": float(df_null["pass_abc"].mean()),
        "per_class": {},
    }
    for cls in ("ulirg", "agn", "scrambled", "blend_fgstar"):
        sub = df_null[df_null["null_class"] == cls]
        null_metrics["per_class"][cls] = {
            "n": int(len(sub)),
            "fpr_a": float(sub["pass_a"].mean()),
            "fpr_b": float(sub["pass_b"].mean()),
            "fpr_c": float(sub["pass_c"].mean()),
            "fpr_ab_photometry_only": float(sub["pass_ab"].mean()),
            "fpr_abc": float(sub["pass_abc"].mean()),
        }

    gates = {
        "I1_sed_recovery_ge_85pct": inj_metrics["high_gamma_recovery_a"] >= 0.85,
        "I1_median_abs_gamma_err_le_0.08": med_abs_gamma_err <= 0.08,
        "I2_combined_recovery_ge_70pct": inj_metrics["high_gamma_recovery_abc"] >= 0.70,
        "N1_overall_fpr_le_5pct": null_metrics["overall_fpr_abc"] <= 0.05,
        "N2_ulirg_fpr_le_5pct": null_metrics["per_class"]["ulirg"]["fpr_abc"] <= 0.05,
        "N2_agn_fpr_le_5pct": null_metrics["per_class"]["agn"]["fpr_abc"] <= 0.05,
        "N2_blend_fpr_le_2pct": null_metrics["per_class"]["blend_fgstar"]["fpr_abc"] <= 0.02,
    }
    all_passed = all(gates.values())

    summary = {
        "seed": seed,
        "elapsed_sec": round(time.time() - t0, 2),
        "calibration_counts": {
            "normal_train": len(norm_tr), "normal_test": len(norm_te),
            "agn_train": len(agn_tr), "agn_test": len(agn_te),
            "ulirg_train": len(ulirg_tr), "ulirg_test": len(ulirg_te),
        },
        "color_scorer_thresholds": {
            "tau_norm": scorer.tau_norm,
            "tau_agn": scorer.tau_agn,
            "tau_ulirg": scorer.tau_ulirg,
            "tau_astro": scorer.tau_astro,
            "iso_thresh": scorer.iso_thresh,
        },
        "injections": inj_metrics,
        "nulls": null_metrics,
        "gates": gates,
        "all_gates_passed": all_passed,
    }

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    df_inj.to_csv(RESULTS_DIR / "controls_injections.csv", index=False)
    df_null.to_csv(RESULTS_DIR / "controls_nulls.csv", index=False)
    with open(RESULTS_DIR / "controls_summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    print(json.dumps(summary, indent=2))
    return summary


if __name__ == "__main__":
    run_all_controls(seed=42, n_workers=2)
