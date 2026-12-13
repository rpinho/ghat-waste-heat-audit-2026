"""Estimator B: 6D WISE+2MASS Color-Space Mahalanobis + IsolationForest Anomaly Scorer.

Calibrated on three independent public astrophysical reference catalogs:
  1. Normal galaxies (2MRS + AllWISE)
  2. Known AGN / Seyferts / QSOs (VV10 + AllWISE)
  3. Known ULIRGs / LIRGs / dusty starbursts (IRAS RBGS + 1Jy + AllWISE)
"""
from __future__ import annotations

from dataclasses import dataclass, asdict
from typing import Dict, Tuple

import numpy as np
import pandas as pd
from scipy.stats import chi2
from sklearn.covariance import LedoitWolf
from sklearn.ensemble import IsolationForest

from src.sed_fitter import NU_HZ, nu_fnu_to_mags, planck_nu_fnu_unit_bol

COLOR_NAMES = ("J-H", "H-Ks", "Ks-W1", "W1-W2", "W2-W3", "W3-W4")
MAG_COLS = ("Jmag", "Hmag", "Kmag", "W1mag", "W2mag", "W3mag", "W4mag")


def mags_to_colors(mags: np.ndarray) -> np.ndarray:
    """Convert (..., 7) array of [J, H, Ks, W1, W2, W3, W4] to (..., 6) adjacent colors."""
    m = np.asarray(mags, dtype=float)
    return np.stack([
        m[..., 0] - m[..., 1],  # J - H
        m[..., 1] - m[..., 2],  # H - Ks
        m[..., 2] - m[..., 3],  # Ks - W1
        m[..., 3] - m[..., 4],  # W1 - W2
        m[..., 4] - m[..., 5],  # W2 - W3
        m[..., 5] - m[..., 6],  # W3 - W4
    ], axis=-1)


def _winsorize(X: np.ndarray, low_q: float = 2.0, high_q: float = 98.0) -> np.ndarray:
    lo = np.percentile(X, low_q, axis=0)
    hi = np.percentile(X, high_q, axis=0)
    return np.clip(X, lo, hi)


def _fit_mahalanobis(X: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    Xw = _winsorize(X)
    lw = LedoitWolf().fit(Xw)
    mu = lw.location_
    prec = lw.precision_
    return mu, prec


def _mahalanobis_dist(X: np.ndarray, mu: np.ndarray, prec: np.ndarray) -> np.ndarray:
    diff = np.atleast_2d(X) - mu
    d2 = np.einsum("ij,jk,ik->i", diff, prec, diff)
    return np.sqrt(np.maximum(d2, 0.0))


def _hot_bb_w2w3_from_w1w2(w1_w2: float) -> float:
    """Return expected W2-W3 color of a pure hot blackbody (T in [350, 700] K) matching W1-W2."""
    temps = np.linspace(350.0, 750.0, 401)
    bb_w1w2 = np.empty_like(temps)
    bb_w2w3 = np.empty_like(temps)
    for i, t in enumerate(temps):
        m = nu_fnu_to_mags(planck_nu_fnu_unit_bol(NU_HZ, float(t)))
        bb_w1w2[i] = m[3] - m[4]
        bb_w2w3[i] = m[4] - m[5]
    # Note: bb_w1w2 decreases with increasing T; reverse for np.interp
    return float(np.interp(w1_w2, bb_w1w2[::-1], bb_w2w3[::-1]))


@dataclass
class ColorAnomalyResult:
    d_norm: float
    d_agn: float
    d_ulirg: float
    d_astro_min: float
    iso_score: float
    in_stern_agn_wedge: bool
    stern_hot_bb_exception: bool
    pass_estimator_b: bool

    def to_dict(self) -> Dict[str, float | bool]:
        return asdict(self)


class ColorAnomalyScorer:
    """6D WISE+2MASS color-space anomaly detector."""

    def __init__(self, random_state: int = 42):
        self.random_state = random_state
        self.fitted = False

    def fit(
        self,
        df_normal: pd.DataFrame,
        df_agn: pd.DataFrame,
        df_ulirg: pd.DataFrame,
    ) -> "ColorAnomalyScorer":
        X_norm = mags_to_colors(df_normal[list(MAG_COLS)].to_numpy(dtype=float))
        X_agn = mags_to_colors(df_agn[list(MAG_COLS)].to_numpy(dtype=float))
        X_ulirg = mags_to_colors(df_ulirg[list(MAG_COLS)].to_numpy(dtype=float))

        # Drop any non-finite rows
        X_norm = X_norm[np.all(np.isfinite(X_norm), axis=1)]
        X_agn = X_agn[np.all(np.isfinite(X_agn), axis=1)]
        X_ulirg = X_ulirg[np.all(np.isfinite(X_ulirg), axis=1)]

        self.mu_norm, self.prec_norm = _fit_mahalanobis(X_norm)
        self.mu_agn, self.prec_agn = _fit_mahalanobis(X_agn)
        self.mu_ulirg, self.prec_ulirg = _fit_mahalanobis(X_ulirg)

        d_norm_cal = _mahalanobis_dist(X_norm, self.mu_norm, self.prec_norm)
        d_agn_cal = _mahalanobis_dist(X_agn, self.mu_agn, self.prec_agn)
        d_ulirg_cal = _mahalanobis_dist(X_ulirg, self.mu_ulirg, self.prec_ulirg)

        chi2_95_cap = float(np.sqrt(chi2.ppf(0.95, df=6)))  # 3.5485
        chi2_99_cap = float(np.sqrt(chi2.ppf(0.99, df=6)))  # 4.1003
        self.tau_norm = float(min(np.percentile(d_norm_cal, 99.0), chi2_99_cap))
        self.tau_agn = float(min(np.percentile(d_agn_cal, 95.0), chi2_95_cap))
        self.tau_ulirg = float(min(np.percentile(d_ulirg_cal, 95.0), chi2_95_cap))
        self.tau_astro = float(min(max(self.tau_agn, self.tau_ulirg), chi2_95_cap))

        X_all = np.vstack([X_norm, X_agn, X_ulirg])
        self.iso = IsolationForest(
            n_estimators=200,
            contamination="auto",
            random_state=self.random_state,
        ).fit(X_all)
        iso_cal = self.iso.decision_function(X_all)
        self.iso_thresh = float(np.percentile(iso_cal, 10.0))
        self.fitted = True
        return self

    def score_mags(self, mags: np.ndarray) -> ColorAnomalyResult:
        if not self.fitted:
            raise RuntimeError("ColorAnomalyScorer must be fitted before scoring.")
        c = mags_to_colors(np.asarray(mags, dtype=float))
        if not np.all(np.isfinite(c)):
            return ColorAnomalyResult(
                d_norm=np.nan, d_agn=np.nan, d_ulirg=np.nan, d_astro_min=np.nan,
                iso_score=np.nan, in_stern_agn_wedge=False,
                stern_hot_bb_exception=False, pass_estimator_b=False,
            )

        c2d = c.reshape(1, 6)
        d_norm = float(_mahalanobis_dist(c2d, self.mu_norm, self.prec_norm)[0])
        d_agn = float(_mahalanobis_dist(c2d, self.mu_agn, self.prec_agn)[0])
        d_ulirg = float(_mahalanobis_dist(c2d, self.mu_ulirg, self.prec_ulirg)[0])
        d_astro_min = min(d_agn, d_ulirg)
        iso_score = float(self.iso.decision_function(c2d)[0])

        w1_w2 = float(c[3])
        w2_w3 = float(c[4])
        in_stern = bool(w1_w2 >= 0.8)
        hot_bb_exc = False
        if in_stern:
            # Mixed starlight + warm/hot BB Kardashev shell can have W1-W2 >= 0.8 while lying
            # far outside the 6D AGN color cloud (d_agn > 5.0) with strong red W2-W3 (> 1.5).
            hot_bb_exc = bool(d_agn > 5.0 and w2_w3 > 1.5)

        pass_b = bool(
            (d_norm > self.tau_norm)
            and (d_astro_min > self.tau_astro)
            and (iso_score < self.iso_thresh)
            and ((not in_stern) or hot_bb_exc)
        )

        return ColorAnomalyResult(
            d_norm=d_norm,
            d_agn=d_agn,
            d_ulirg=d_ulirg,
            d_astro_min=d_astro_min,
            iso_score=iso_score,
            in_stern_agn_wedge=in_stern,
            stern_hot_bb_exception=hot_bb_exc,
            pass_estimator_b=pass_b,
        )
