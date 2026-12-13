"""Fetch independent public calibration catalogs (Normal galaxies, Known AGN, Known ULIRGs/LIRGs)
from VizieR CfA mirror and cross-match against official IRSA AllWISE (allwise_p3as_psd) via TAP UPLOAD.
Fetched independently from all-sky VizieR reference catalogs prior to unblinding (note: 16/50 bright
local G-HAT Table 6 galaxies naturally appear in these all-sky catalogs; see GRIEF.md).
"""
from __future__ import annotations

import io
import time
from pathlib import Path
from typing import List, Tuple

import numpy as np
import pandas as pd
import requests

VIZIER_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
IRSA_TAP_URL = "https://irsa.ipac.caltech.edu/TAP/sync"
CALIB_DIR = Path(__file__).resolve().parent.parent / "data" / "calibration"


def _parse_vizier_tsv(text: str) -> pd.DataFrame:
    lines = [l for l in text.splitlines() if l.strip() and not l.startswith("#")]
    if len(lines) < 4:
        return pd.DataFrame()
    buf = io.StringIO("\n".join([lines[0]] + lines[3:]))
    df = pd.read_csv(buf, sep="\t", dtype=str, na_values=["", " ", "---"])
    df.columns = [c.strip() for c in df.columns]
    return df


def _fetch_catalog_coords(source: str, max_rows: int, extra_params: dict | None = None) -> pd.DataFrame:
    params = {
        "-source": source,
        "-out.max": str(max_rows),
        "-out.add": "_RAJ2000,_DEJ2000",
    }
    if extra_params:
        params.update(extra_params)
    r = requests.get(VIZIER_URL, params=params, timeout=60)
    r.raise_for_status()
    return _parse_vizier_tsv(r.text)


def xmatch_irsa_allwise(
    coords: List[Tuple[float, float]],
    radius_arcsec: float = 6.0,
    batch_size: int = 500,
) -> pd.DataFrame:
    """Batch cross-match (ra, dec) coordinates against IRSA allwise_p3as_psd using TAP UPLOAD."""
    r_deg = radius_arcsec / 3600.0
    all_dfs = []
    for start in range(0, len(coords), batch_size):
        chunk = coords[start : start + batch_size]
        rows_xml = "\n".join(
            f"<TR><TD>{start + i}</TD><TD>{ra:.6f}</TD><TD>{dec:.6f}</TD></TR>"
            for i, (ra, dec) in enumerate(chunk)
        )
        vot = (
            '<?xml version="1.0"?>\n'
            '<VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">\n'
            "<RESOURCE><TABLE>\n"
            '<FIELD name="idx" datatype="int"/>\n'
            '<FIELD name="ra" datatype="double"/>\n'
            '<FIELD name="dec" datatype="double"/>\n'
            f"<DATA><TABLEDATA>\n{rows_xml}\n</TABLEDATA></DATA>\n"
            "</TABLE></RESOURCE></VOTABLE>"
        )
        q = (
            "SELECT u.idx, a.designation, a.ra, a.dec, "
            "a.w1mpro, a.w1sigmpro, a.w2mpro, a.w2sigmpro, "
            "a.w3mpro, a.w3sigmpro, a.w4mpro, a.w4sigmpro, "
            "a.w1gmag, a.w1gerr, a.w2gmag, a.w2gerr, "
            "a.w3gmag, a.w3gerr, a.w4gmag, a.w4gerr, "
            "a.j_m_2mass, a.j_msig_2mass, a.h_m_2mass, a.h_msig_2mass, "
            "a.k_m_2mass, a.k_msig_2mass, "
            "a.cc_flags, a.ext_flg, a.ph_qual, a.nb "
            "FROM allwise_p3as_psd AS a, TAP_UPLOAD.mytab AS u "
            f"WHERE CONTAINS(POINT('J2000', a.ra, a.dec), CIRCLE('J2000', u.ra, u.dec, {r_deg:.7f}))=1"
        )
        r = requests.post(
            IRSA_TAP_URL,
            data={
                "REQUEST": "doQuery",
                "LANG": "ADQL",
                "FORMAT": "csv",
                "QUERY": q,
                "UPLOAD": "mytab,param:tbl",
            },
            files={"tbl": ("tbl.xml", vot, "application/xml")},
            timeout=90,
        )
        r.raise_for_status()
        if r.text.lstrip().startswith("<") or "QUERY_STATUS" in r.text[:1000]:
            raise RuntimeError(f"IRSA TAP error: {r.text[:600]}")
        df = pd.read_csv(io.StringIO(r.text))
        if not df.empty:
            # Compute separation and keep closest match per input idx
            in_ra = np.array([coords[int(i)][0] for i in df["idx"]])
            in_dec = np.array([coords[int(i)][1] for i in df["idx"]])
            dra = (df["ra"].to_numpy() - in_ra) * np.cos(np.deg2rad(in_dec))
            ddec = df["dec"].to_numpy() - in_dec
            df["sep_arcsec"] = np.hypot(dra, ddec) * 3600.0
            df = df.sort_values("sep_arcsec").drop_duplicates(subset=["idx"], keep="first")
            all_dfs.append(df)
        time.sleep(0.3)

    if not all_dfs:
        return pd.DataFrame()
    return pd.concat(all_dfs, ignore_index=True)


def _standardize_photometry(df: pd.DataFrame, xsc_df: pd.DataFrame | None = None) -> pd.DataFrame:
    """Produce unified Jmag, Hmag, Kmag, W1mag, W2mag, W3mag, W4mag (and errors).

    Uses matched elliptical-aperture (2MASS XSC + AllWISE gmag) when available for extended
    galaxies, avoiding the 2MASS-PSC vs WISE-PSF aperture mismatch; otherwise uses profile-fit
    AllWISE + 2MASS PSC photometry for compact/point-like sources.
    """
    out = df.copy()
    if xsc_df is not None:
        out = out.merge(xsc_df, on="idx", how="left")

    has_gmag = (
        out["w1gmag"].notna() & out["w2gmag"].notna()
        & out["w3gmag"].notna() & out["w4gmag"].notna()
    )
    has_xsc = (
        ("Jtmag" in out.columns)
        and out["Jtmag"].notna() & out["Htmag"].notna() & out["Ktmag"].notna()
    )
    use_ext = has_gmag & has_xsc

    out["phot_mode"] = np.where(use_ext, "extended_matched", "profile")
    out["Jmag"] = np.where(use_ext, out.get("Jtmag", np.nan), out["j_m_2mass"])
    out["Hmag"] = np.where(use_ext, out.get("Htmag", np.nan), out["h_m_2mass"])
    out["Kmag"] = np.where(use_ext, out.get("Ktmag", np.nan), out["k_m_2mass"])
    out["e_Jmag"] = out["j_msig_2mass"].fillna(0.05)
    out["e_Hmag"] = out["h_msig_2mass"].fillna(0.05)
    out["e_Kmag"] = out["k_msig_2mass"].fillna(0.05)

    for b in ("1", "2", "3", "4"):
        out[f"W{b}mag"] = np.where(use_ext, out[f"w{b}gmag"], out[f"w{b}mpro"])
        out[f"e_W{b}mag"] = np.where(use_ext, out[f"w{b}gerr"], out[f"w{b}sigmpro"])

    req = ["Jmag", "Hmag", "Kmag", "W1mag", "W2mag", "W3mag", "W4mag"]
    for c in req + ["e_Jmag", "e_Hmag", "e_Kmag", "e_W1mag", "e_W2mag", "e_W3mag", "e_W4mag"]:
        out[c] = pd.to_numeric(out[c], errors="coerce")
    out = out.dropna(subset=req).drop_duplicates(subset=["designation"]).reset_index(drop=True)
    return out


def fetch_all_calibration(force: bool = False) -> dict[str, pd.DataFrame]:
    CALIB_DIR.mkdir(parents=True, exist_ok=True)
    results = {}

    # 1. Normal galaxies: 2MRS (J/ApJS/199/26/table3)
    p_norm = CALIB_DIR / "normal_2mrs.csv"
    if p_norm.exists() and not force:
        results["normal"] = pd.read_csv(p_norm)
    else:
        print("Fetching 2MRS normal galaxies...")
        df_2mrs = _fetch_catalog_coords(
            "J/ApJS/199/26/table3",
            max_rows=1200,
            extra_params={"-out": "ID,RAJ2000,DEJ2000,Jtmag,Htmag,Ktmag,cz,type", "cz": "500..25000"},
        )
        ra = pd.to_numeric(df_2mrs["_RAJ2000"], errors="coerce")
        dec = pd.to_numeric(df_2mrs["_DEJ2000"], errors="coerce")
        valid = ra.notna() & dec.notna()
        df_2mrs = df_2mrs[valid].reset_index(drop=True)
        coords = list(zip(ra[valid].tolist(), dec[valid].tolist()))
        xsc_df = pd.DataFrame({
            "idx": np.arange(len(df_2mrs)),
            "ref_name": df_2mrs["ID"].astype(str),
            "Jtmag": pd.to_numeric(df_2mrs["Jtmag"], errors="coerce"),
            "Htmag": pd.to_numeric(df_2mrs["Htmag"], errors="coerce"),
            "Ktmag": pd.to_numeric(df_2mrs["Ktmag"], errors="coerce"),
        })
        raw = xmatch_irsa_allwise(coords, radius_arcsec=6.0)
        df_norm = _standardize_photometry(raw, xsc_df=xsc_df)
        df_norm["cal_class"] = "normal"
        # Clean detections, exclude obvious AGN
        df_norm = df_norm[df_norm["ph_qual"].astype(str).str[:3].str.match(r"^[AB]{3}$")].copy()
        df_norm = df_norm[(df_norm["W1mag"] - df_norm["W2mag"]) < 0.5].reset_index(drop=True)
        df_norm.to_csv(p_norm, index=False)
        results["normal"] = df_norm
        print(f"  Normal galaxies matched: {len(df_norm)} (extended_matched: {(df_norm['phot_mode']=='extended_matched').sum()})")

    # 2. Known AGN: Veron-Cetty & Veron 13th Ed (VII/258/vv10)
    p_agn = CALIB_DIR / "agn_vv10.csv"
    if p_agn.exists() and not force:
        results["agn"] = pd.read_csv(p_agn)
    else:
        print("Fetching VV10 known AGN...")
        df_vv = _fetch_catalog_coords(
            "VII/258/vv10",
            max_rows=1000,
            extra_params={"-out": "Name,RAJ2000,DEJ2000,z,Sp", "z": "0.005..0.25"},
        )
        ra = pd.to_numeric(df_vv["_RAJ2000"], errors="coerce")
        dec = pd.to_numeric(df_vv["_DEJ2000"], errors="coerce")
        valid = ra.notna() & dec.notna()
        df_vv = df_vv[valid].reset_index(drop=True)
        coords = list(zip(ra[valid].tolist(), dec[valid].tolist()))
        raw = xmatch_irsa_allwise(coords, radius_arcsec=5.0)
        raw["ref_name"] = raw["idx"].map(lambda i: str(df_vv.iloc[int(i)]["Name"]))
        df_agn = _standardize_photometry(raw)
        df_agn["cal_class"] = "agn"
        df_agn = df_agn[df_agn["ph_qual"].astype(str).str[:3].str.match(r"^[AB]{3}$")].reset_index(drop=True)
        df_agn.to_csv(p_agn, index=False)
        results["agn"] = df_agn
        print(f"  Known AGN matched: {len(df_agn)}")

    # 3. Known ULIRGs / LIRGs: IRAS RBGS (J/AJ/126/1607/table1) + IRAS 1Jy ULIRGs (J/ApJS/143/315/table1)
    p_ulirg = CALIB_DIR / "ulirg_iras.csv"
    if p_ulirg.exists() and not force:
        results["ulirg"] = pd.read_csv(p_ulirg)
    else:
        print("Fetching IRAS RBGS + 1Jy ULIRGs...")
        df_rbgs = _fetch_catalog_coords(
            "J/AJ/126/1607/table1",
            max_rows=700,
            extra_params={"-out": "Name,RAJ2000,DEJ2000,cz,logLIR"},
        )
        df_1jy = _fetch_catalog_coords(
            "J/ApJS/143/315/table1",
            max_rows=200,
            extra_params={"-out": "IRAS,MType"},
        )
        coords, names = [], []
        for df_src, ncol in ((df_rbgs, "Name"), (df_1jy, "IRAS")):
            if df_src.empty or "_RAJ2000" not in df_src.columns or "_DEJ2000" not in df_src.columns:
                continue
            ra = pd.to_numeric(df_src["_RAJ2000"], errors="coerce")
            dec = pd.to_numeric(df_src["_DEJ2000"], errors="coerce")
            valid = ra.notna() & dec.notna()
            coords.extend(zip(ra[valid].tolist(), dec[valid].tolist()))
            names.extend(df_src.loc[valid, ncol].astype(str).tolist())
        raw = xmatch_irsa_allwise(coords, radius_arcsec=10.0)
        raw["ref_name"] = raw["idx"].map(lambda i: names[int(i)])
        df_ulirg = _standardize_photometry(raw)
        df_ulirg["cal_class"] = "ulirg"
        df_ulirg = df_ulirg[df_ulirg["ph_qual"].astype(str).str[:3].str.match(r"^[AB]{3}$")].reset_index(drop=True)
        df_ulirg.to_csv(p_ulirg, index=False)
        results["ulirg"] = df_ulirg
        print(f"  Known ULIRG/LIRG matched: {len(df_ulirg)}")

    return results


if __name__ == "__main__":
    res = fetch_all_calibration(force=True)
    for k, v in res.items():
        print(f"{k}: {len(v)} rows")
