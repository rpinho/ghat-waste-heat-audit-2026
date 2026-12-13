"""Estimator A: Modified-Blackbody + Stellar-Population + AGN Power-Law SED Fitter.

Fits 7-band NIR+MIR photometry (2MASS J, H, Ks + AllWISE W1, W2, W3, W4)
to estimate waste-heat fraction gamma = L_MIR / (L_star + L_MIR) and distinguish
pure blackbody Kardashev waste heat (beta=0) from modified-blackbody dust (beta=1.8)
and power-law AGN tori.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict
from typing import Dict, Optional, Tuple

import numpy as np
from scipy.optimize import least_squares
from scipy.special import gamma as gamma_func, zeta as zeta_func

# Physical constants (CGS)
C_CGS = 2.99792458e10       # cm / s
H_CGS = 6.62607015e-27      # erg * s
KB_CGS = 1.380649e-16       # erg / K
SIGMA_SB = 5.670374419e-5   # erg / cm^2 / s / K^4

# Band definitions: 2MASS J, H, Ks; WISE W1, W2, W3, W4
BAND_NAMES = ("J", "H", "Ks", "W1", "W2", "W3", "W4")
LAM_UM = np.array([1.235, 1.662, 2.159, 3.353, 4.603, 11.561, 22.088], dtype=float)
NU_HZ = C_CGS / (LAM_UM * 1e-4)  # Hz
# Vega zero-point flux densities in Jy (Cohen et al. 2003; Jarrett et al. 2011)
F0_JY = np.array([1594.0, 1024.0, 666.7, 309.540, 171.787, 31.674, 8.363], dtype=float)

SIGMA_FLOOR = 0.08  # 8% fractional flux error floor (covers H- bump, CO bandheads & 2MASS-WISE systematics)


def mags_to_nu_fnu(
    mags: np.ndarray,
    errs: Optional[np.ndarray] = None,
    sigma_floor: float = SIGMA_FLOOR,
) -> Tuple[np.ndarray, np.ndarray]:
    """Convert Vega magnitudes to nu*F_nu (erg s^-1 cm^-2) and fractional 1-sigma errors."""
    mags = np.asarray(mags, dtype=float)
    f_jy = F0_JY * np.power(10.0, -0.4 * mags)
    f_cgs = f_jy * 1e-23  # erg s^-1 cm^-2 Hz^-1
    nu_fnu = NU_HZ * f_cgs

    if errs is None:
        frac_err = np.full_like(mags, sigma_floor, dtype=float)
    else:
        errs = np.asarray(errs, dtype=float)
        # Replace NaN or non-positive errors with conservative 0.10 mag
        errs_clean = np.where(np.isfinite(errs) & (errs > 0), errs, 0.10)
        frac_cat = (np.log(10.0) / 2.5) * errs_clean
        frac_err = np.sqrt(frac_cat**2 + sigma_floor**2)
    return nu_fnu, frac_err


def nu_fnu_to_mags(nu_fnu: np.ndarray) -> np.ndarray:
    """Inverse of mags_to_nu_fnu: convert nu*F_nu (erg s^-1 cm^-2) to Vega magnitudes."""
    f_jy = (np.asarray(nu_fnu, dtype=float) / NU_HZ) * 1e23
    return -2.5 * np.log10(np.maximum(f_jy, 1e-30) / F0_JY)


def planck_nu_fnu_unit_bol(nu_hz: np.ndarray, temp_k: float) -> np.ndarray:
    """Return nu * B_nu(T) / (int_0^inf B_nu(T) dnu) = nu * pi * B_nu(T) / (sigma_SB * T^4).

    Multiplying this by a bolometric flux L_bol (erg s^-1 cm^-2) gives exact nu * F_nu.
    """
    x = np.clip((H_CGS * nu_hz) / (KB_CGS * temp_k), 1e-6, 700.0)
    b_nu = (2.0 * H_CGS * nu_hz**3 / C_CGS**2) / np.expm1(x)
    bol = (SIGMA_SB / np.pi) * (temp_k**4)
    return nu_hz * (b_nu / bol)


def mbb_nu_fnu_unit_bol(nu_hz: np.ndarray, temp_k: float, beta: float = 1.8) -> np.ndarray:
    """Return nu * (nu/nu0)^beta * B_nu(T) normalized to unit bolometric integral."""
    nu0 = C_CGS / (100.0e-4)  # 100 um reference
    x = np.clip((H_CGS * nu_hz) / (KB_CGS * temp_k), 1e-6, 700.0)
    b_nu = (2.0 * H_CGS * nu_hz**3 / C_CGS**2) / np.expm1(x)
    raw = ((nu_hz / nu0) ** beta) * b_nu
    # Exact analytical integral of (nu/nu0)^beta * B_nu(T) dnu from 0 to inf:
    bol = (
        (2.0 * H_CGS / (C_CGS**2 * (nu0**beta)))
        * ((KB_CGS * temp_k / H_CGS) ** (4.0 + beta))
        * float(gamma_func(4.0 + beta))
        * float(zeta_func(4.0 + beta))
    )
    return nu_hz * (raw / bol)


def agn_nu_fnu(nu_hz: np.ndarray, log10_c: float, alpha: float) -> np.ndarray:
    """Power-law AGN hot-dust torus with dust-sublimation cutoff at lambda_c = 1.5 um."""
    lam_um = (C_CGS / nu_hz) * 1e4
    nu_ref = NU_HZ[5]  # W3 reference frequency
    cutoff = np.exp(-((1.5 / lam_um) ** 2))
    f_nu = (10.0**log10_c) * ((nu_hz / nu_ref) ** (-alpha)) * cutoff
    return nu_hz * f_nu


def synthesize_kardashev_mags(
    base_mags: np.ndarray,
    gamma_true: float,
    t_waste_k: float,
    rng: np.random.Generator,
    noise_mags: Optional[np.ndarray] = None,
    z: float = 0.0,
) -> Tuple[np.ndarray, np.ndarray]:
    """Inject a Kardashev waste-heat shell (gamma_true, t_waste_k) onto a normal-galaxy SED.

    Energy conservation (AGENT formalism):
      - Total bolometric starlight of the unattenuated galaxy is L_tot.
      - Fraction (1 - gamma_true) escapes as starlight.
      - Fraction gamma_true is reprocessed into a pure blackbody at rest-frame T_waste.
      - Observed wavelength shifted by (1 + z) -> apparent temperature T_obs = T_waste / (1 + z).
    """
    base_nu_fnu, _ = mags_to_nu_fnu(base_mags)
    # Estimate host bolometric stellar flux from J, H, Ks, W1 via a quick 3800K stellar fit
    star_shape = planck_nu_fnu_unit_bol(NU_HZ[:4], 3800.0)
    l_tot = float(np.median(base_nu_fnu[:4] / star_shape))

    t_obs = t_waste_k / (1.0 + z)
    bb_nu_fnu = (gamma_true * l_tot) * planck_nu_fnu_unit_bol(NU_HZ, t_obs)
    total_nu_fnu = (1.0 - gamma_true) * base_nu_fnu + bb_nu_fnu
    clean_mags = nu_fnu_to_mags(total_nu_fnu)

    if noise_mags is None:
        # Typical AllWISE + 2MASS errors: J,H,Ks ~ 0.03, W1,W2 ~ 0.025, W3 ~ 0.04, W4 ~ 0.08
        noise_mags = np.array([0.03, 0.03, 0.03, 0.025, 0.025, 0.04, 0.08])
    obs_mags = clean_mags + rng.normal(0.0, noise_mags)
    return obs_mags, noise_mags


@dataclass
class SEDFitResult:
    gamma_bb: float
    t_waste_bb: float
    t_star_bb: float
    chi2_bb: float
    red_chi2_bb: float
    bic_bb: float
    gamma_mbb: float
    t_dust_mbb: float
    chi2_mbb: float
    bic_mbb: float
    chi2_mbb_pah: float
    bic_mbb_pah: float
    chi2_agn: float
    alpha_agn: float
    bic_agn: float
    delta_bic_bb_agn: float
    delta_bic_bb_mbb: float
    n_bands: int
    pass_estimator_a: bool

    def to_dict(self) -> Dict[str, float | int | bool]:
        return asdict(self)


def fit_sed(
    mags: np.ndarray,
    errs: Optional[np.ndarray] = None,
    sigma_floor: float = SIGMA_FLOOR,
) -> SEDFitResult:
    """Fit BB (beta=0), MBB (beta=1.8), MBB+PAH, and AGN power-law models to 7-band photometry."""
    mags = np.asarray(mags, dtype=float)
    valid = np.isfinite(mags)
    n_bands = int(np.sum(valid))
    if n_bands < 5:
        return SEDFitResult(
            gamma_bb=np.nan, t_waste_bb=np.nan, t_star_bb=np.nan,
            chi2_bb=np.inf, red_chi2_bb=np.inf, bic_bb=np.inf,
            gamma_mbb=np.nan, t_dust_mbb=np.nan, chi2_mbb=np.inf, bic_mbb=np.inf,
            chi2_mbb_pah=np.inf, bic_mbb_pah=np.inf,
            chi2_agn=np.inf, alpha_agn=np.nan, bic_agn=np.inf,
            delta_bic_bb_agn=np.inf, delta_bic_bb_mbb=np.inf,
            n_bands=n_bands, pass_estimator_a=False,
        )

    nu_fnu_all, frac_err_all = mags_to_nu_fnu(mags, errs, sigma_floor=sigma_floor)
    nu = NU_HZ[valid]
    y_log = np.log10(np.maximum(nu_fnu_all[valid], 1e-30))
    sig_log = frac_err_all[valid] / np.log(10.0)
    log_l_est = float(np.max(y_log)) + 0.3

    # --- Model 1: Stellar + Pure Blackbody (beta = 0), k = 4 ---
    def res_bb(p: np.ndarray) -> np.ndarray:
        log_ls, ts, log_lw, tw = p
        mod = (10.0**log_ls) * planck_nu_fnu_unit_bol(nu, ts) + (10.0**log_lw) * planck_nu_fnu_unit_bol(nu, tw)
        return (np.log10(np.maximum(mod, 1e-30)) - y_log) / sig_log

    best_bb = None
    for tw0 in (130.0, 220.0, 350.0, 520.0):
        p0 = np.array([log_l_est, 3800.0, log_l_est - 0.5, tw0])
        lb = np.array([log_l_est - 6.0, 2500.0, log_l_est - 8.0, 80.0])
        ub = np.array([log_l_est + 3.0, 6000.0, log_l_est + 3.0, 700.0])
        r = least_squares(res_bb, p0, bounds=(lb, ub), max_nfev=300)
        chi2 = float(np.sum(r.fun**2))
        if best_bb is None or chi2 < best_bb[0]:
            best_bb = (chi2, r.x)
    chi2_bb, p_bb = best_bb
    l_star_bb = 10.0 ** p_bb[0]
    t_star_bb = float(p_bb[1])
    l_w_bb = 10.0 ** p_bb[2]
    t_waste_bb = float(p_bb[3])
    gamma_bb = float(l_w_bb / (l_star_bb + l_w_bb))
    dof_bb = max(1, n_bands - 4)
    red_chi2_bb = chi2_bb / dof_bb
    bic_bb = chi2_bb + 4.0 * np.log(n_bands)

    # --- Model 2a: Stellar + Modified Blackbody (beta = 1.8), k = 4 ---
    def res_mbb(p: np.ndarray) -> np.ndarray:
        log_ls, ts, log_ld, td = p
        mod = (10.0**log_ls) * planck_nu_fnu_unit_bol(nu, ts) + (10.0**log_ld) * mbb_nu_fnu_unit_bol(nu, td, beta=1.8)
        return (np.log10(np.maximum(mod, 1e-30)) - y_log) / sig_log

    best_mbb = None
    for td0 in (70.0, 140.0, 260.0):
        p0 = np.array([log_l_est, 3800.0, log_l_est - 0.5, td0])
        lb = np.array([log_l_est - 6.0, 2500.0, log_l_est - 8.0, 40.0])
        ub = np.array([log_l_est + 3.0, 6000.0, log_l_est + 3.0, 500.0])
        r = least_squares(res_mbb, p0, bounds=(lb, ub), max_nfev=300)
        chi2 = float(np.sum(r.fun**2))
        if best_mbb is None or chi2 < best_mbb[0]:
            best_mbb = (chi2, r.x)
    chi2_mbb, p_mbb = best_mbb
    gamma_mbb = float((10.0 ** p_mbb[2]) / (10.0 ** p_mbb[0] + 10.0 ** p_mbb[2]))
    t_dust_mbb = float(p_mbb[3])
    bic_mbb = chi2_mbb + 4.0 * np.log(n_bands)

    # --- Model 2b: Stellar + MBB (beta=1.8) + W3 PAH excess, k = 5 ---
    w3_mask = (np.abs(nu - NU_HZ[5]) / NU_HZ[5]) < 0.05

    def res_mbb_pah(p: np.ndarray) -> np.ndarray:
        log_ls, ts, log_ld, td, log_pah = p
        mod = (10.0**log_ls) * planck_nu_fnu_unit_bol(nu, ts) + (10.0**log_ld) * mbb_nu_fnu_unit_bol(nu, td, beta=1.8)
        mod = mod + np.where(w3_mask, 10.0**log_pah, 0.0)
        return (np.log10(np.maximum(mod, 1e-30)) - y_log) / sig_log

    p0_pah = np.array([p_mbb[0], p_mbb[1], p_mbb[2], p_mbb[3], log_l_est - 1.5])
    lb_pah = np.array([log_l_est - 6.0, 2500.0, log_l_est - 8.0, 40.0, log_l_est - 10.0])
    ub_pah = np.array([log_l_est + 3.0, 6000.0, log_l_est + 3.0, 500.0, log_l_est + 2.0])
    r_pah = least_squares(res_mbb_pah, p0_pah, bounds=(lb_pah, ub_pah), max_nfev=300)
    chi2_mbb_pah = float(np.sum(r_pah.fun**2))
    bic_mbb_pah = chi2_mbb_pah + 5.0 * np.log(n_bands)

    # --- Model 3: Stellar + AGN Power-Law Torus, k = 4 ---
    # log10_c is log10(F_nu at W3 in erg s^-1 cm^-2 Hz^-1), so nu*F_nu ~ 10^(log_l_est) => log10_c ~ log_l_est - log10(NU_HZ[5])
    log_c_est = log_l_est - np.log10(NU_HZ[5]) - 0.5

    def res_agn(p: np.ndarray) -> np.ndarray:
        log_ls, ts, log_c, alpha = p
        mod = (10.0**log_ls) * planck_nu_fnu_unit_bol(nu, ts) + agn_nu_fnu(nu, log_c, alpha)
        return (np.log10(np.maximum(mod, 1e-30)) - y_log) / sig_log

    best_agn = None
    for a0 in (1.0, 2.0, 3.0):
        p0 = np.array([log_l_est, 3800.0, log_c_est, a0])
        lb = np.array([log_l_est - 6.0, 2500.0, log_c_est - 8.0, 0.5])
        ub = np.array([log_l_est + 3.0, 6000.0, log_c_est + 4.0, 3.5])
        r = least_squares(res_agn, p0, bounds=(lb, ub), max_nfev=300)
        chi2 = float(np.sum(r.fun**2))
        if best_agn is None or chi2 < best_agn[0]:
            best_agn = (chi2, r.x)
    chi2_agn, p_agn = best_agn
    alpha_agn = float(p_agn[3])
    bic_agn = chi2_agn + 4.0 * np.log(n_bands)

    delta_bic_bb_agn = bic_bb - bic_agn
    delta_bic_bb_mbb = bic_bb - bic_mbb

    # Pre-registered Pass Criterion (FREEZE.md v2, Estimator A):
    pass_a = bool(
        (gamma_bb >= 0.25)
        and (100.0 <= t_waste_bb <= 600.0)
        and (red_chi2_bb <= 8.0)
        and (delta_bic_bb_agn <= 6.0)
    )

    return SEDFitResult(
        gamma_bb=gamma_bb,
        t_waste_bb=t_waste_bb,
        t_star_bb=t_star_bb,
        chi2_bb=chi2_bb,
        red_chi2_bb=red_chi2_bb,
        bic_bb=bic_bb,
        gamma_mbb=gamma_mbb,
        t_dust_mbb=t_dust_mbb,
        chi2_mbb=chi2_mbb,
        bic_mbb=bic_mbb,
        chi2_mbb_pah=chi2_mbb_pah,
        bic_mbb_pah=bic_mbb_pah,
        chi2_agn=chi2_agn,
        alpha_agn=alpha_agn,
        bic_agn=bic_agn,
        delta_bic_bb_agn=delta_bic_bb_agn,
        delta_bic_bb_mbb=delta_bic_bb_mbb,
        n_bands=n_bands,
        pass_estimator_a=pass_a,
    )
