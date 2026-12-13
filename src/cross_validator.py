"""Estimator C: Gaia DR3 + SIMBAD + NED + Legacy Surveys DR10 Cross-Validator.

Detects and vetoes astrophysical and instrumental contaminants:
  1. VETO_GALACTIC_STAR_OR_ISM: Foreground star (Gaia parallax/PM) or Galactic nebula/YSO/HII/PN
  2. VETO_BEAM_BLEND_OR_ARTIFACT: AllWISE cc_flags artifact, multiple bright Gaia sources in 12" W4 beam,
     or multiple bright optical peaks in Legacy Survey DR10 cutout
  3. VETO_KNOWN_AGN: Confirmed AGN/Seyfert/QSO/Blazar/LINER in SIMBAD/NED or Gaia QSO candidate
  4. VETO_KNOWN_STARBURST_ULIRG: Confirmed starburst/ULIRG/LIRG/HII/interacting galaxy in SIMBAD/NED
     whose SED is fit as well or better by dust MBB (beta=1.8) than by pure BB (beta=0)
  5. FLAG_HIGH_Z_KCORR: Diagnostic flag for spectroscopic redshift z > 0.05
"""
from __future__ import annotations

import io
import math
from dataclasses import dataclass, field, asdict
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import requests
from scipy.ndimage import maximum_filter

GAIA_TAP_URL = "https://gea.esac.esa.int/tap-server/tap/sync"
SIMBAD_TAP_URL = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
NED_LOOKUP_URL = "https://ned.ipac.caltech.edu/srs/ObjectLookup"
LEGACY_CUTOUT_URL = "https://www.legacysurvey.org/viewer/jpeg-cutout"

GALACTIC_OTYPES = {
    "*", "Star", "Y*O", "Y*?", "HII", "PN", "PN?", "SNR", "MolCld", "ISM", "Neb",
    "C*", "M*", "V*", "AGB*", "pA*", "Cl*", "OH*", "WR*", "Be*", "Em*", "PM*",
    "LP*", "Mi*", "S*", "RG*", "sg*", "s*r", "s*y", "s*b", "Or*", "TT*", "Ae*",
    "BD*", "WD*", "EB*", "SB*", "RS*", "BY*", "CV*", "No*", "Pl", "GlC", "OpC",
    "RNe", "DNe", "Cld", "cor", "bub", "mas", "Mas", "out", "HH",
}

AGN_OTYPES = {
    "Sy1", "Sy2", "SyG", "AGN", "AG?", "QSO", "Q?", "BLL", "Bla", "Bz?", "LIN",
    "rG", "RG", "BZG", "BZQ", "Seyfert_1", "Seyfert_2", "Seyfert", "QSO_Candidate",
}

STARBURST_OTYPES = {
    "SBG", "H2G", "IG", "PaG", "GrG", "EmG", "bCG", "ULIRG", "LIRG", "IRG",
    "StarburstG", "HIIG", "InteractingG",
}

PARENT_GALAXY_OTYPES = (
    AGN_OTYPES
    | STARBURST_OTYPES
    | {"G", "GiG", "GiP", "GiC", "BiC", "LSB", "ClG", "rG", "RG", "SyG", "G?"}
)


@dataclass
class CrossMatchEvidence:
    # Gaia DR3
    n_gaia_6arcsec: int = 0
    n_gaia_12arcsec_bright: int = 0
    gaia_max_plx_snr_6: float = 0.0
    gaia_max_plx_mas_6: float = 0.0
    gaia_max_pm_snr_6: float = 0.0
    gaia_max_pm_masyr_6: float = 0.0
    gaia_brightest_g_6: float = 99.0
    gaia_second_flux_ratio_12: float = 0.0
    gaia_in_qso_6: bool = False
    gaia_in_galaxy_6: bool = False
    # AllWISE flags
    wise_cc_flags: str = "0000"
    wise_ext_flg: int = 0
    wise_ph_qual: str = "AAAA"
    # SIMBAD
    simbad_main_id: str = ""
    simbad_otype: str = ""
    simbad_otypes: str = ""
    simbad_z: float = np.nan
    simbad_sep_arcsec: float = np.nan
    # NED
    ned_name: str = ""
    ned_type: str = ""
    ned_z: float = np.nan
    # Legacy Survey DR10 cutout
    legacy_in_footprint: bool = False
    legacy_n_peaks_12: int = 0
    legacy_second_peak_ratio: float = 0.0
    legacy_peak_sep_arcsec: float = 0.0

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


@dataclass
class CrossValidationResult:
    veto_galactic_star_or_ism: bool
    veto_beam_blend_or_artifact: bool
    veto_known_agn: bool
    veto_known_starburst_ulirg: bool
    flag_high_z_kcorr: bool
    best_z: float
    veto_reasons: List[str] = field(default_factory=list)
    pass_estimator_c: bool = False

    def to_dict(self) -> Dict[str, Any]:
        d = asdict(self)
        d["veto_reasons"] = ";".join(self.veto_reasons)
        return d


def _tokenize_otypes(otype: str, otypes: str) -> set[str]:
    tokens = set()
    for s in (otype, otypes):
        if not s:
            continue
        for part in str(s).replace("|", ",").replace(";", ",").replace(" ", ",").split(","):
            t = part.strip()
            if t:
                tokens.add(t)
    return tokens


def evaluate_vetoes(
    ev: CrossMatchEvidence,
    delta_bic_bb_mbb: float = 0.0,
) -> CrossValidationResult:
    """Pure deterministic veto evaluation matching FREEZE.md Section 2, Estimator C."""
    reasons: List[str] = []

    # 1. VETO_GALACTIC_STAR_OR_ISM
    gaia_fg_star = (
        ev.gaia_brightest_g_6 < 18.0
        and (
            (ev.gaia_max_plx_snr_6 > 5.0 and ev.gaia_max_plx_mas_6 > 0.2)
            or (ev.gaia_max_pm_snr_6 > 5.0 and ev.gaia_max_pm_masyr_6 > 2.0)
        )
    )
    simbad_tokens = _tokenize_otypes(ev.simbad_otype, ev.simbad_otypes)
    ned_tokens = _tokenize_otypes(ev.ned_type, "")
    all_tokens = simbad_tokens | ned_tokens
    # Only count Galactic SIMBAD type if primary otype is Galactic (within 10")
    primary_gal = (
        (ev.simbad_otype.strip() in GALACTIC_OTYPES and (not np.isfinite(ev.simbad_sep_arcsec) or ev.simbad_sep_arcsec <= 10.0))
        or (ev.ned_type.strip() in {"*", "HII", "PN", "SNR", "MCld", "Neb", "RfN", "PofG"})
    )
    veto_gal = bool(gaia_fg_star or primary_gal)
    if veto_gal:
        reasons.append("VETO_GALACTIC_STAR_OR_ISM")

    # 2. VETO_BEAM_BLEND_OR_ARTIFACT
    cc = str(ev.wise_cc_flags or "0000").ljust(4, "0")
    wise_artifact = any(ch in {"D", "H", "O", "P", "d", "h", "o", "p"} for ch in cc[2:4])
    gaia_blend = bool(ev.n_gaia_12arcsec_bright >= 2 and ev.gaia_second_flux_ratio_12 > 0.1)
    legacy_blend = bool(
        ev.legacy_in_footprint
        and ev.legacy_n_peaks_12 >= 2
        and ev.legacy_peak_sep_arcsec > 2.5
        and ev.legacy_second_peak_ratio > 0.25
    )
    veto_blend = bool(wise_artifact or gaia_blend or legacy_blend)
    if veto_blend:
        reasons.append("VETO_BEAM_BLEND_OR_ARTIFACT")

    # 3. VETO_KNOWN_AGN
    simbad_agn = bool(all_tokens & AGN_OTYPES)
    veto_agn = bool(simbad_agn or ev.gaia_in_qso_6)
    if veto_agn:
        reasons.append("VETO_KNOWN_AGN")

    # 4. VETO_KNOWN_STARBURST_ULIRG
    known_sb = bool(all_tokens & STARBURST_OTYPES)
    # Triggered when known starburst/ULIRG/HII/interacting galaxy AND MBB fits at least as well as BB.
    # Guard np.isfinite() so missing-photometry targets (delta_bic_bb_mbb == np.inf) do not falsely trigger.
    veto_sb = bool(known_sb and np.isfinite(delta_bic_bb_mbb) and (delta_bic_bb_mbb > -2.0))
    if veto_sb:
        reasons.append("VETO_KNOWN_STARBURST_ULIRG")

    # 5. FLAG_HIGH_Z_KCORR
    best_z = ev.simbad_z if np.isfinite(ev.simbad_z) else ev.ned_z
    flag_high_z = bool(np.isfinite(best_z) and best_z > 0.05)

    pass_c = not (veto_gal or veto_blend or veto_agn or veto_sb)
    return CrossValidationResult(
        veto_galactic_star_or_ism=veto_gal,
        veto_beam_blend_or_artifact=veto_blend,
        veto_known_agn=veto_agn,
        veto_known_starburst_ulirg=veto_sb,
        flag_high_z_kcorr=flag_high_z,
        best_z=float(best_z) if np.isfinite(best_z) else np.nan,
        veto_reasons=reasons,
        pass_estimator_c=pass_c,
    )


def query_gaia_dr3(ra_deg: float, dec_deg: float, radius_arcsec: float = 15.0) -> Dict[str, Any]:
    """Query ESA Gaia DR3 TAP within radius_arcsec."""
    r_deg = radius_arcsec / 3600.0
    q = (
        "SELECT source_id, ra, dec, phot_g_mean_mag, parallax, parallax_error, "
        "pmra, pmra_error, pmdec, pmdec_error, ruwe, in_qso_candidates, in_galaxy_candidates, "
        f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra_deg:.7f}, {dec_deg:.7f}))*3600.0 AS sep "
        "FROM gaiadr3.gaia_source "
        f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra_deg:.7f}, {dec_deg:.7f}, {r_deg:.7f})) "
        "ORDER BY sep ASC"
    )
    r = requests.post(
        GAIA_TAP_URL,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": q},
        timeout=30,
    )
    r.raise_for_status()
    payload = r.json()
    cols = [m["name"] for m in payload.get("metadata", [])]
    rows = [dict(zip(cols, row)) for row in payload.get("data", [])]

    out = {
        "n_gaia_6arcsec": 0,
        "n_gaia_12arcsec_bright": 0,
        "gaia_max_plx_snr_6": 0.0,
        "gaia_max_plx_mas_6": 0.0,
        "gaia_max_pm_snr_6": 0.0,
        "gaia_max_pm_masyr_6": 0.0,
        "gaia_brightest_g_6": 99.0,
        "gaia_second_flux_ratio_12": 0.0,
        "gaia_in_qso_6": False,
        "gaia_in_galaxy_6": False,
    }
    bright_g_12: List[float] = []
    for row in rows:
        sep = float(row.get("sep", 99.0))
        gmag = row.get("phot_g_mean_mag")
        gmag = float(gmag) if gmag is not None else 99.0
        if sep <= 12.0 and gmag < 18.5:
            out["n_gaia_12arcsec_bright"] += 1
            bright_g_12.append(gmag)
        if sep <= 6.0:
            out["n_gaia_6arcsec"] += 1
            if gmag < out["gaia_brightest_g_6"]:
                out["gaia_brightest_g_6"] = gmag
            plx = row.get("parallax")
            plx_e = row.get("parallax_error")
            if plx is not None and plx_e is not None and plx_e > 0:
                snr = float(plx) / float(plx_e)
                if snr > out["gaia_max_plx_snr_6"]:
                    out["gaia_max_plx_snr_6"] = snr
                    out["gaia_max_plx_mas_6"] = float(plx)
            pmra, pmra_e = row.get("pmra"), row.get("pmra_error")
            pmdec, pmdec_e = row.get("pmdec"), row.get("pmdec_error")
            if None not in (pmra, pmra_e, pmdec, pmdec_e):
                pm = math.hypot(float(pmra), float(pmdec))
                pm_e = math.hypot(float(pmra_e), float(pmdec_e))
                if pm_e > 0:
                    pm_snr = pm / pm_e
                    if pm_snr > out["gaia_max_pm_snr_6"]:
                        out["gaia_max_pm_snr_6"] = pm_snr
                        out["gaia_max_pm_masyr_6"] = pm
            if row.get("in_qso_candidates"):
                out["gaia_in_qso_6"] = True
            if row.get("in_galaxy_candidates"):
                out["gaia_in_galaxy_6"] = True

    if len(bright_g_12) >= 2:
        bright_g_12.sort()
        out["gaia_second_flux_ratio_12"] = float(10.0 ** (-0.4 * (bright_g_12[1] - bright_g_12[0])))
    return out


def _select_best_simbad_row(rows: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Select the parent galaxy SIMBAD entry when present, preventing closer embedded sub-sources
    (e.g., X-ray binaries '[CMS2002] X-4' inside Arp 220, supernovae, radio knots) from shadowing
    the host galaxy classification.
    """
    for rw in rows:
        ot = str(rw.get("otype") or "").strip()
        if ot in PARENT_GALAXY_OTYPES:
            return rw
    return rows[0]


def query_simbad(ra_deg: float, dec_deg: float, radius_arcsec: float = 15.0) -> Dict[str, Any]:
    """Query SIMBAD CfA TAP within radius_arcsec (TOP 25 to avoid dense-core sub-source shadowing)."""
    r_deg = radius_arcsec / 3600.0
    q = (
        "SELECT TOP 25 b.main_id, b.otype, b.rvz_redshift, "
        f"DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', {ra_deg:.7f}, {dec_deg:.7f}))*3600.0 AS sep "
        "FROM basic AS b "
        f"WHERE 1=CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {ra_deg:.7f}, {dec_deg:.7f}, {r_deg:.7f})) "
        "ORDER BY sep ASC"
    )
    r = requests.post(
        SIMBAD_TAP_URL,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": q},
        timeout=30,
    )
    r.raise_for_status()
    payload = r.json()
    cols = [m["name"] for m in payload.get("metadata", [])]
    rows = [dict(zip(cols, row)) for row in payload.get("data", [])]
    if not rows:
        return {
            "simbad_main_id": "",
            "simbad_otype": "",
            "simbad_otypes": "",
            "simbad_z": np.nan,
            "simbad_sep_arcsec": np.nan,
        }
    best = _select_best_simbad_row(rows)
    all_otypes = "|".join(sorted({str(rw.get("otype") or "") for rw in rows if rw.get("otype")}))
    z = best.get("rvz_redshift")
    return {
        "simbad_main_id": str(best.get("main_id") or ""),
        "simbad_otype": str(best.get("otype") or ""),
        "simbad_otypes": all_otypes,
        "simbad_z": float(z) if z is not None else np.nan,
        "simbad_sep_arcsec": float(best.get("sep", np.nan)),
    }


def query_ned_by_name(name: str) -> Dict[str, Any]:
    """Query NED ObjectLookup API for a given object name (e.g., 2MASX or WISE designation)."""
    if not name:
        return {"ned_name": "", "ned_type": "", "ned_z": np.nan}
    try:
        r = requests.get(NED_LOOKUP_URL, params={"name": name}, timeout=15)
        if r.status_code != 200:
            return {"ned_name": "", "ned_type": "", "ned_z": np.nan}
        js = r.json()
        if js.get("ResultCode") != 3:
            return {"ned_name": "", "ned_type": "", "ned_z": np.nan}
        pref = js.get("Preferred", {})
        z = pref.get("Redshift", {}).get("Value")
        return {
            "ned_name": str(pref.get("Name") or ""),
            "ned_type": str(pref.get("ObjType", {}).get("Value") or ""),
            "ned_z": float(z) if z is not None else np.nan,
        }
    except Exception:
        return {"ned_name": "", "ned_type": "", "ned_z": np.nan}


def analyze_optical_cutout_array(img_rgb: np.ndarray, pixscale_arcsec: float = 0.262) -> Dict[str, Any]:
    """Quantitatively detect distinct optical peaks within 12" diameter (6" radius) on an RGB cutout."""
    if img_rgb.ndim == 3:
        lum = 0.299 * img_rgb[..., 0] + 0.587 * img_rgb[..., 1] + 0.114 * img_rgb[..., 2]
    else:
        lum = img_rgb.astype(float)
    # Empty/out-of-footprint Legacy cutouts are uniform black or near-zero variance
    if float(np.std(lum)) < 2.0 or float(np.max(lum)) < 15.0:
        return {
            "legacy_in_footprint": False,
            "legacy_n_peaks_12": 0,
            "legacy_second_peak_ratio": 0.0,
            "legacy_peak_sep_arcsec": 0.0,
        }

    h, w = lum.shape
    cy, cx = h / 2.0, w / 2.0
    yy, xx = np.mgrid[0:h, 0:w]
    rad_arcsec = np.hypot(xx - cx, yy - cy) * pixscale_arcsec
    bg = float(np.median(lum[rad_arcsec > 6.5])) if np.any(rad_arcsec > 6.5) else float(np.median(lum))
    sub = np.maximum(lum - bg, 0.0)

    # Local maxima with 7x7 footprint (~1.8" separation)
    loc_max = (sub == maximum_filter(sub, size=7)) & (sub > 15.0) & (rad_arcsec <= 6.0)
    ys, xs = np.where(loc_max)
    if len(ys) == 0:
        return {
            "legacy_in_footprint": True,
            "legacy_n_peaks_12": 0,
            "legacy_second_peak_ratio": 0.0,
            "legacy_peak_sep_arcsec": 0.0,
        }
    vals = sub[ys, xs]
    order = np.argsort(vals)[::-1]
    ys, xs, vals = ys[order], xs[order], vals[order]
    n_peaks = len(vals)
    if n_peaks >= 2:
        ratio = float(vals[1] / max(vals[0], 1e-6))
        sep = float(math.hypot(xs[1] - xs[0], ys[1] - ys[0]) * pixscale_arcsec)
    else:
        ratio = 0.0
        sep = 0.0
    return {
        "legacy_in_footprint": True,
        "legacy_n_peaks_12": int(n_peaks),
        "legacy_second_peak_ratio": ratio,
        "legacy_peak_sep_arcsec": sep,
    }


def query_legacy_cutout(ra_deg: float, dec_deg: float) -> Dict[str, Any]:
    """Fetch Legacy Survey DR10 64x64 optical cutout and run quantitative peak analysis."""
    try:
        from PIL import Image
        r = requests.get(
            LEGACY_CUTOUT_URL,
            params={"ra": f"{ra_deg:.6f}", "dec": f"{dec_deg:.6f}", "size": "64", "layer": "ls-dr10"},
            timeout=15,
        )
        if r.status_code != 200 or len(r.content) < 500:
            return {
                "legacy_in_footprint": False,
                "legacy_n_peaks_12": 0,
                "legacy_second_peak_ratio": 0.0,
                "legacy_peak_sep_arcsec": 0.0,
            }
        img = np.asarray(Image.open(io.BytesIO(r.content)).convert("RGB"), dtype=float)
        return analyze_optical_cutout_array(img)
    except Exception:
        return {
            "legacy_in_footprint": False,
            "legacy_n_peaks_12": 0,
            "legacy_second_peak_ratio": 0.0,
            "legacy_peak_sep_arcsec": 0.0,
        }
