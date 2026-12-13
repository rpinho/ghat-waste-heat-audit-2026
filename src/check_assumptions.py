"""Quantitative proofs and concrete counterexamples for every implicit assumption in ASSUMPTIONS.md."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

from src.color_anomaly import ColorAnomalyScorer, MAG_COLS, _mahalanobis_dist, mags_to_colors
from src.sed_fitter import (
    C_CGS,
    LAM_UM,
    NU_HZ,
    fit_sed,
    mags_to_nu_fnu,
    mbb_nu_fnu_unit_bol,
    nu_fnu_to_mags,
    planck_nu_fnu_unit_bol,
)

ROOT = Path(__file__).resolve().parent.parent
CALIB_DIR = ROOT / "data" / "calibration"
RESULTS_DIR = ROOT / "results"


def run_assumption_checks() -> dict:
    out = {}

    # A1: PAH/Silicate degeneracy counterexample
    # Cool dust MBB (T=50 K, beta=1.8, L_dust/L_star = 0.6) + 11.3um PAH boosting W3 by 1.8 mag
    l_tot = 1e-10
    nu_fnu = (
        0.5 * l_tot * planck_nu_fnu_unit_bol(NU_HZ, 3800.0)
        + 0.5 * l_tot * mbb_nu_fnu_unit_bol(NU_HZ, 55.0, beta=1.8)
    )
    mags_cool = nu_fnu_to_mags(nu_fnu)
    mags_pah = mags_cool.copy()
    mags_pah[5] -= 1.8  # 11.3 um PAH feature pumps W3 by 1.8 mag (factor ~5.2x)
    fit_pah = fit_sed(mags_pah, errs=np.full(7, 0.04))
    out["A1_pah_counterexample"] = {
        "true_model": "55K MBB (beta=1.8) + 1.8 mag W3 PAH excess (no 200K blackbody)",
        "spurious_gamma_bb": round(fit_pah.gamma_bb, 4),
        "spurious_t_waste_bb": round(fit_pah.t_waste_bb, 1),
        "red_chi2_bb": round(fit_pah.red_chi2_bb, 3),
        "chi2_mbb_pah": round(fit_pah.chi2_mbb_pah, 3),
        "pass_estimator_a_falsely": fit_pah.pass_estimator_a,
    }

    # A2: Aperture mismatch & 12" W4 beam confusion counterexamples
    # (i) Normal galaxy with 2MASS PSC 2.0 mag fainter than XSC (e.g., extended galaxy M87-like)
    nu_norm = 0.98 * l_tot * planck_nu_fnu_unit_bol(NU_HZ, 3800.0) + 0.02 * l_tot * planck_nu_fnu_unit_bol(NU_HZ, 150.0)
    m_true = nu_fnu_to_mags(nu_norm)
    m_mismatch = m_true.copy()
    m_mismatch[:3] += 2.0  # 2MASS PSC misses extended outer light by 2.0 mag relative to WISE
    fit_true = fit_sed(m_true, errs=np.full(7, 0.03))
    fit_mm = fit_sed(m_mismatch, errs=np.full(7, 0.03))
    # (ii) Normal galaxy blended in W3/W4 with a 220K dusty background/foreground contaminant
    nu_blend = nu_norm + 0.45 * l_tot * planck_nu_fnu_unit_bol(NU_HZ, 220.0)
    fit_blend = fit_sed(nu_fnu_to_mags(nu_blend), errs=np.full(7, 0.03))
    out["A2_aperture_and_beam_counterexamples"] = {
        "true_normal_gamma_bb": round(fit_true.gamma_bb, 4),
        "aperture_mismatch_2mag_gamma_bb": round(fit_mm.gamma_bb, 4),
        "aperture_mismatch_red_chi2": round(fit_mm.red_chi2_bb, 2),
        "beam_blend_220K_gamma_bb": round(fit_blend.gamma_bb, 4),
        "beam_blend_pass_a_falsely": fit_blend.pass_estimator_a,
    }

    # A3: Redshift K-correction proof (pure BB invariance) & counterexample (PAH shift at z=0.5)
    g_z0_list, g_z02_list, t_ratio_list = [], [], []
    for tw in (180.0, 300.0, 450.0):
        z_val = 0.20
        nf0 = 0.5 * l_tot * planck_nu_fnu_unit_bol(NU_HZ, 3800.0) + 0.5 * l_tot * planck_nu_fnu_unit_bol(NU_HZ, tw)
        nfz = 0.5 * l_tot * planck_nu_fnu_unit_bol(NU_HZ, 3800.0 / (1.0 + z_val)) + 0.5 * l_tot * planck_nu_fnu_unit_bol(NU_HZ, tw / (1.0 + z_val))
        f0 = fit_sed(nu_fnu_to_mags(nf0), errs=np.full(7, 0.02))
        fz = fit_sed(nu_fnu_to_mags(nfz), errs=np.full(7, 0.02))
        g_z0_list.append(round(f0.gamma_bb, 4))
        g_z02_list.append(round(fz.gamma_bb, 4))
        t_ratio_list.append(round(fz.t_waste_bb / f0.t_waste_bb, 4))
    out["A3_redshift_kcorr"] = {
        "pure_bb_gamma_at_z0": g_z0_list,
        "pure_bb_gamma_at_z020": g_z02_list,
        "t_obs_over_t_rest_expected_0.8333": t_ratio_list,
    }

    # A4: Multi-temperature Dyson swarm (log-uniform T in [120, 450] K, true total gamma = 0.60)
    temps = np.geomspace(120.0, 450.0, 20)
    nf_multi_w = np.mean([planck_nu_fnu_unit_bol(NU_HZ, float(t)) for t in temps], axis=0)
    nf_multi = 0.40 * l_tot * planck_nu_fnu_unit_bol(NU_HZ, 3800.0) + 0.60 * l_tot * nf_multi_w
    fit_multi = fit_sed(nu_fnu_to_mags(nf_multi), errs=np.full(7, 0.03))
    out["A4_multi_temp_shell"] = {
        "true_gamma": 0.60,
        "recovered_gamma_bb": round(fit_multi.gamma_bb, 4),
        "recovered_t_waste_bb": round(fit_multi.t_waste_bb, 1),
        "red_chi2_bb": round(fit_multi.red_chi2_bb, 3),
        "delta_bic_bb_agn": round(fit_multi.delta_bic_bb_agn, 3),
        "pass_estimator_a": fit_multi.pass_estimator_a,
    }

    # A5: Wide-bandpass W3 color-correction bias for steep T=150K BB
    # Boxcar W3 passband [7.5, 16.5] um vs monochromatic 11.561 um (sort nu ascending!)
    lam_grid = np.linspace(16.5, 7.5, 1000)
    nu_grid = C_CGS / (lam_grid * 1e-4)  # strictly increasing
    for tw in (150.0, 300.0):
        b_grid = planck_nu_fnu_unit_bol(nu_grid, tw) / nu_grid
        b_mono = float(planck_nu_fnu_unit_bol(np.array([NU_HZ[5]]), tw)[0] / NU_HZ[5])
        b_mean = float(np.trapezoid(b_grid, nu_grid) / (nu_grid[-1] - nu_grid[0]))
        ratio = b_mean / b_mono
        mag_bias = -2.5 * np.log10(max(ratio, 1e-12))
        out[f"A5_w3_bandpass_bias_{int(tw)}K"] = {
            "flux_ratio_band_over_mono": round(ratio, 4),
            "mag_bias": round(mag_bias, 4),
        }

    # A6 & A8: Empirical checks on real calibration catalogs
    df_norm = pd.read_csv(CALIB_DIR / "normal_2mrs.csv")
    df_agn = pd.read_csv(CALIB_DIR / "agn_vv10.csv")
    df_ulirg = pd.read_csv(CALIB_DIR / "ulirg_iras.csv")
    scorer = ColorAnomalyScorer(random_state=42).fit(df_norm, df_agn, df_ulirg)
    X_norm = mags_to_colors(df_norm[list(MAG_COLS)].to_numpy(dtype=float))
    d_norm = _mahalanobis_dist(X_norm, scorer.mu_norm, scorer.prec_norm)
    chi2_95 = float(np.sqrt(chi2.ppf(0.95, df=6)))
    chi2_99 = float(np.sqrt(chi2.ppf(0.99, df=6)))
    out["A6_mahalanobis_non_gaussianity"] = {
        "chi2_6_p95_theoretical": round(chi2_95, 3),
        "empirical_normal_p95": round(float(np.percentile(d_norm, 95)), 3),
        "empirical_normal_frac_gt_chi2_95": round(float(np.mean(d_norm > chi2_95)), 4),
        "chi2_6_p99_theoretical": round(chi2_99, 3),
        "empirical_normal_p99": round(float(np.percentile(d_norm, 99)), 3),
        "empirical_normal_frac_gt_chi2_99": round(float(np.mean(d_norm > chi2_99)), 4),
    }

    # A8: Single-blackbody stellar fit residual on 200 real normal 2MRS galaxies
    sample_norm = df_norm.iloc[:200]
    m_arr = sample_norm[list(MAG_COLS)].to_numpy(dtype=float)
    e_arr = sample_norm[["e_Jmag", "e_Hmag", "e_Kmag", "e_W1mag", "e_W2mag", "e_W3mag", "e_W4mag"]].fillna(0.05).to_numpy(dtype=float)
    red_chi2s = []
    gammas = []
    for i in range(len(m_arr)):
        r = fit_sed(m_arr[i], e_arr[i])
        red_chi2s.append(r.red_chi2_bb)
        gammas.append(r.gamma_bb)
    out["A8_stellar_bb_approx_on_real_2mrs"] = {
        "n_galaxies": len(m_arr),
        "median_red_chi2_bb": round(float(np.median(red_chi2s)), 3),
        "p90_red_chi2_bb": round(float(np.percentile(red_chi2s, 90)), 3),
        "median_gamma_bb": round(float(np.median(gammas)), 4),
        "p95_gamma_bb": round(float(np.percentile(gammas, 95)), 4),
    }

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    with open(RESULTS_DIR / "assumption_checks.json", "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))
    return out


if __name__ == "__main__":
    run_assumption_checks()
