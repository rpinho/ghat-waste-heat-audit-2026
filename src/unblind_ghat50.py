"""Unblinding pipeline for the 50 highest-gamma G-HAT galaxies (Griffith et al. 2015, Table 6).

Two-stage design for exact fresh-clone reproducibility:
  1. fetch_ghat50_catalog(): parses table6.txt from arXiv:1504.03418 and queries AllWISE (IRSA TAP),
     2MASS XSC (VizieR CfA), Gaia DR3 (ESA TAP), SIMBAD (CfA TAP), NED, and Legacy Surveys DR10.
     Saves frozen snapshot to results/ghat50_fetched_catalog.csv.
  2. score_ghat50(catalog_csv): deterministically runs frozen Estimators A, B, and C (using full
     data/calibration/ catalogs) and writes results/ghat50_unblinded_results.csv and
     results/ghat50_summary.json.
"""
from __future__ import annotations

import json
import re
import time
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
import astropy.units as u

from src.color_anomaly import ColorAnomalyScorer, MAG_COLS
from src.cross_validator import (
    CrossMatchEvidence,
    evaluate_vetoes,
    query_gaia_dr3,
    query_legacy_cutout,
    query_ned_by_name,
    query_simbad,
)
from src.fetch_calibration import (
    VIZIER_URL,
    _parse_vizier_tsv,
    _standardize_photometry,
    xmatch_irsa_allwise,
)
from src.sed_fitter import fit_sed

ROOT = Path(__file__).resolve().parent.parent
CALIB_DIR = ROOT / "data" / "calibration"
TARGET_DIR = ROOT / "data" / "target"
RESULTS_DIR = ROOT / "results"


def parse_griffith_table6(path: Path) -> pd.DataFrame:
    """Parse the exact 50 highest-gamma galaxies from Griffith et al. (2015) Table 6."""
    rows = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if "&" not in s or s.startswith(r"\colhead") or s.startswith("%"):
                continue
            s = s.replace(r"\\", "").strip()
            parts = [p.strip() for p in s.split("&")]
            if len(parts) < 12:
                continue
            ra_str, dec_str = parts[0], parts[1]
            # Parse hhmmss.ss and +/-ddmmss.s
            m_ra = re.match(r"^(\d{2})(\d{2})(\d{2}\.?\d*)$", ra_str)
            m_dec = re.match(r"^([+-]?)(\d{2})(\d{2})(\d{2}\.?\d*)$", dec_str)
            if not (m_ra and m_dec):
                continue
            ra_hms = f"{m_ra.group(1)}h{m_ra.group(2)}m{m_ra.group(3)}s"
            sign = m_dec.group(1) or "+"
            dec_dms = f"{sign}{m_dec.group(2)}d{m_dec.group(3)}m{m_dec.group(4)}s"
            sc = SkyCoord(ra_hms, dec_dms, frame="icrs")
            gal = sc.galactic
            rows.append({
                "ghat_rank": len(rows) + 1,
                "ra_str": ra_str,
                "dec_str": dec_str,
                "ra_deg": float(sc.ra.deg),
                "dec_deg": float(sc.dec.deg),
                "gal_l": float(gal.l.deg),
                "gal_b": float(gal.b.deg),
                "ghat_simbad_2015": parts[2],
                "ghat_grade": parts[3],
                "ghat_w1": float(parts[4]),
                "ghat_w2": float(parts[5]),
                "ghat_w3": float(parts[6]),
                "ghat_w4": float(parts[7]),
                "ghat_gamma_2015": float(parts[8]),
                "ghat_twaste_2015": float(parts[9]),
                "ghat_phot_code": parts[10],
                "ghat_note": parts[11],
            })
    df = pd.DataFrame(rows)
    assert len(df) == 50, f"Expected 50 targets in Table 6, got {len(df)}"
    return df


def _query_2mass_xsc_single(ra_deg: float, dec_deg: float, radius_arcsec: float = 10.0) -> Dict[str, float]:
    """Query 2MASS XSC (VII/233/xsc) via VizieR CfA for a single galaxy."""
    try:
        r = requests.get(
            VIZIER_URL,
            params={
                "-source": "VII/233/xsc",
                "-c": f"{ra_deg:.6f} {dec_deg:+.6f}",
                "-c.rs": str(radius_arcsec),
                "-out": "_r,2MASX,J.ext,H.ext,K.ext",
                "-out.max": "1",
                "-sort": "_r",
            },
            timeout=20,
        )
        r.raise_for_status()
        df = _parse_vizier_tsv(r.text)
        if df.empty:
            return {"Jtmag": np.nan, "Htmag": np.nan, "Ktmag": np.nan, "xsc_id": ""}
        row = df.iloc[0]
        return {
            "Jtmag": float(pd.to_numeric(row.get("J.ext"), errors="coerce")),
            "Htmag": float(pd.to_numeric(row.get("H.ext"), errors="coerce")),
            "Ktmag": float(pd.to_numeric(row.get("K.ext"), errors="coerce")),
            "xsc_id": str(row.get("2MASX") or ""),
        }
    except Exception:
        return {"Jtmag": np.nan, "Htmag": np.nan, "Ktmag": np.nan, "xsc_id": ""}


def fetch_ghat50_catalog(force: bool = False) -> Path:
    out_csv = RESULTS_DIR / "ghat50_fetched_catalog.csv"
    if out_csv.exists() and not force:
        return out_csv

    df_t6 = parse_griffith_table6(TARGET_DIR / "arxiv_src" / "table6.txt")
    coords = list(zip(df_t6["ra_deg"].tolist(), df_t6["dec_deg"].tolist()))

    print("1/5 Querying IRSA AllWISE for 50 G-HAT targets...")
    df_aw = xmatch_irsa_allwise(coords, radius_arcsec=10.0, batch_size=50)
    print(f"    AllWISE matched: {len(df_aw)} / 50")

    print("2/5 Querying 2MASS XSC (VizieR CfA) for 50 G-HAT targets...")
    xsc_rows = []
    for i, (ra, dec) in enumerate(coords):
        rec = _query_2mass_xsc_single(ra, dec, radius_arcsec=10.0)
        rec["idx"] = i
        xsc_rows.append(rec)
    df_xsc = pd.DataFrame(xsc_rows)
    print(f"    2MASS XSC matched: {df_xsc['Ktmag'].notna().sum()} / 50")

    # Standardize photometry using matched extended apertures when available
    df_phot = _standardize_photometry(df_aw, xsc_df=df_xsc)
    df_t6["idx"] = np.arange(len(df_t6))
    df = df_t6.merge(df_phot, on="idx", how="left")

    print("3/5 Querying Gaia DR3 + SIMBAD + NED + Legacy Surveys DR10 for 50 G-HAT targets...")
    extra_rows = []
    for i, row in df.iterrows():
        ra, dec = float(row["ra_deg"]), float(row["dec_deg"])
        try:
            g = query_gaia_dr3(ra, dec, radius_arcsec=15.0)
        except Exception as e:
            print(f"    [WARN] Gaia failed rank {i+1}: {e}")
            g = CrossMatchEvidence().to_dict()
        try:
            s = query_simbad(ra, dec, radius_arcsec=15.0)
        except Exception as e:
            print(f"    [WARN] SIMBAD failed rank {i+1}: {e}")
            s = {"simbad_main_id": "", "simbad_otype": "", "simbad_otypes": "", "simbad_z": np.nan, "simbad_sep_arcsec": np.nan}
        # Query NED using SIMBAD main_id or 2MASX or Griffith note
        ned_query_name = s.get("simbad_main_id") or (f"2MASX J{row['xsc_id']}" if pd.notna(row.get("xsc_id")) and row.get("xsc_id") else str(row["ghat_note"]))
        n = query_ned_by_name(ned_query_name)
        if not n["ned_name"] and str(row["ghat_note"]):
            n = query_ned_by_name(str(row["ghat_note"]))
        leg = query_legacy_cutout(ra, dec)
        merged = {**g, **s, **n, **leg}
        merged["idx"] = int(row["idx"])
        extra_rows.append(merged)
        if (i + 1) % 10 == 0:
            print(f"    Completed {i+1}/50 cross-matches...")
        time.sleep(0.15)

    df_extra = pd.DataFrame(extra_rows)
    df_full = df.merge(df_extra, on="idx", how="left")
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    df_full.to_csv(out_csv, index=False)
    print(f"Saved frozen target catalog to {out_csv} ({len(df_full)} rows)")
    return out_csv


def score_ghat50(catalog_csv: Path | None = None) -> Dict:
    """Deterministic scoring of the 50 G-HAT targets using frozen Estimators A, B, C."""
    if catalog_csv is None:
        catalog_csv = RESULTS_DIR / "ghat50_fetched_catalog.csv"
    df = pd.read_csv(catalog_csv)

    # Fit Estimator B on full frozen calibration sets (seed=42)
    df_norm = pd.read_csv(CALIB_DIR / "normal_2mrs.csv")
    df_agn = pd.read_csv(CALIB_DIR / "agn_vv10.csv")
    df_ulirg = pd.read_csv(CALIB_DIR / "ulirg_iras.csv")
    scorer = ColorAnomalyScorer(random_state=42).fit(df_norm, df_agn, df_ulirg)

    out_rows = []
    for _, row in df.iterrows():
        mags = np.array([row.get(c, np.nan) for c in MAG_COLS], dtype=float)
        errs = np.array([row.get(f"e_{c}", 0.05) for c in MAG_COLS], dtype=float)

        # Estimator A
        res_a = fit_sed(mags, errs)
        # Estimator B
        res_b = scorer.score_mags(mags)
        # Estimator C
        ev = CrossMatchEvidence(
            n_gaia_6arcsec=int(row.get("n_gaia_6arcsec", 0) or 0),
            n_gaia_12arcsec_bright=int(row.get("n_gaia_12arcsec_bright", 0) or 0),
            gaia_max_plx_snr_6=float(row.get("gaia_max_plx_snr_6", 0.0) or 0.0),
            gaia_max_plx_mas_6=float(row.get("gaia_max_plx_mas_6", 0.0) or 0.0),
            gaia_max_pm_snr_6=float(row.get("gaia_max_pm_snr_6", 0.0) or 0.0),
            gaia_max_pm_masyr_6=float(row.get("gaia_max_pm_masyr_6", 0.0) or 0.0),
            gaia_brightest_g_6=float(row.get("gaia_brightest_g_6", 99.0) if pd.notna(row.get("gaia_brightest_g_6")) else 99.0),
            gaia_second_flux_ratio_12=float(row.get("gaia_second_flux_ratio_12", 0.0) or 0.0),
            gaia_in_qso_6=bool(row.get("gaia_in_qso_6", False)) if pd.notna(row.get("gaia_in_qso_6")) else False,
            gaia_in_galaxy_6=bool(row.get("gaia_in_galaxy_6", False)) if pd.notna(row.get("gaia_in_galaxy_6")) else False,
            wise_cc_flags=str(row.get("cc_flags") or "0000"),
            wise_ext_flg=int(row.get("ext_flg", 0) or 0) if pd.notna(row.get("ext_flg")) else 0,
            wise_ph_qual=str(row.get("ph_qual") or "AAAA"),
            simbad_main_id=str(row.get("simbad_main_id") or "") if pd.notna(row.get("simbad_main_id")) else "",
            simbad_otype=str(row.get("simbad_otype") or "") if pd.notna(row.get("simbad_otype")) else "",
            simbad_otypes=str(row.get("simbad_otypes") or "") if pd.notna(row.get("simbad_otypes")) else "",
            simbad_z=float(row.get("simbad_z")) if pd.notna(row.get("simbad_z")) else np.nan,
            simbad_sep_arcsec=float(row.get("simbad_sep_arcsec")) if pd.notna(row.get("simbad_sep_arcsec")) else np.nan,
            ned_name=str(row.get("ned_name") or "") if pd.notna(row.get("ned_name")) else "",
            ned_type=str(row.get("ned_type") or "") if pd.notna(row.get("ned_type")) else "",
            ned_z=float(row.get("ned_z")) if pd.notna(row.get("ned_z")) else np.nan,
            legacy_in_footprint=bool(row.get("legacy_in_footprint", False)) if pd.notna(row.get("legacy_in_footprint")) else False,
            legacy_n_peaks_12=int(row.get("legacy_n_peaks_12", 0) or 0),
            legacy_second_peak_ratio=float(row.get("legacy_second_peak_ratio", 0.0) or 0.0),
            legacy_peak_sep_arcsec=float(row.get("legacy_peak_sep_arcsec", 0.0) or 0.0),
        )
        res_c = evaluate_vetoes(ev, delta_bic_bb_mbb=res_a.delta_bic_bb_mbb)

        pass_abc = bool(res_a.pass_estimator_a and res_b.pass_estimator_b and res_c.pass_estimator_c)
        rec = {
            "ghat_rank": int(row["ghat_rank"]),
            "ghat_note": str(row["ghat_note"]),
            "designation": str(row.get("designation") or ""),
            "ra_deg": float(row["ra_deg"]),
            "dec_deg": float(row["dec_deg"]),
            "abs_gal_b": abs(float(row["gal_b"])),
            "phot_mode": str(row.get("phot_mode") or "missing"),
            "ghat_gamma_2015": float(row["ghat_gamma_2015"]),
            "ghat_twaste_2015": float(row["ghat_twaste_2015"]),
            "ghat_simbad_2015": str(row["ghat_simbad_2015"]),
            "simbad_main_id": ev.simbad_main_id,
            "simbad_otype_2026": ev.simbad_otype,
            "ned_name": ev.ned_name,
            "ned_type": ev.ned_type,
            "cc_flags": ev.wise_cc_flags,
            **res_a.to_dict(),
            **res_b.to_dict(),
            **res_c.to_dict(),
            "pass_ab": bool(res_a.pass_estimator_a and res_b.pass_estimator_b),
            "pass_all_abc": pass_abc,
        }
        out_rows.append(rec)

    df_out = pd.DataFrame(out_rows)
    df_out.to_csv(RESULTS_DIR / "ghat50_unblinded_results.csv", index=False)

    summary = {
        "n_targets": int(len(df_out)),
        "n_with_7band_photometry": int((df_out["n_bands"] == 7).sum()),
        "n_extended_matched_photometry": int((df_out["phot_mode"] == "extended_matched").sum()),
        "median_ghat_gamma_2015": round(float(df_out["ghat_gamma_2015"].median()), 4),
        "median_our_gamma_bb": round(float(df_out["gamma_bb"].median()), 4),
        "median_our_t_waste_bb": round(float(df_out["t_waste_bb"].median()), 1),
        "pass_estimator_a_count": int(df_out["pass_estimator_a"].sum()),
        "pass_estimator_b_count": int(df_out["pass_estimator_b"].sum()),
        "pass_estimator_c_count": int(df_out["pass_estimator_c"].sum()),
        "pass_ab_photometry_only_count": int(df_out["pass_ab"].sum()),
        "pass_all_abc_count": int(df_out["pass_all_abc"].sum()),
        "veto_breakdown": {
            "veto_known_agn": int(df_out["veto_known_agn"].sum()),
            "veto_known_starburst_ulirg": int(df_out["veto_known_starburst_ulirg"].sum()),
            "veto_beam_blend_or_artifact": int(df_out["veto_beam_blend_or_artifact"].sum()),
            "veto_galactic_star_or_ism": int(df_out["veto_galactic_star_or_ism"].sum()),
            "flag_high_z_kcorr": int(df_out["flag_high_z_kcorr"].sum()),
            "low_gal_lat_lt_10deg": int((df_out["abs_gal_b"] < 10.0).sum()),
        },
        "survivors_all_abc": df_out[df_out["pass_all_abc"]][
            ["ghat_rank", "ghat_note", "simbad_main_id", "simbad_otype_2026", "gamma_bb", "t_waste_bb", "d_astro_min"]
        ].to_dict(orient="records"),
        "survivors_photometry_ab_only": df_out[df_out["pass_ab"]][
            ["ghat_rank", "ghat_note", "simbad_main_id", "simbad_otype_2026", "gamma_bb", "t_waste_bb", "veto_reasons"]
        ].to_dict(orient="records"),
    }
    with open(RESULTS_DIR / "ghat50_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2))
    return summary


if __name__ == "__main__":
    csv_path = fetch_ghat50_catalog(force=False)
    score_ghat50(csv_path)
