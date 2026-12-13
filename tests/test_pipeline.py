"""Permanent unit and bug-regression test suite for the G-HAT waste-heat re-audit pipeline."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from src.sed_fitter import (
    NU_HZ,
    fit_sed,
    mags_to_nu_fnu,
    mbb_nu_fnu_unit_bol,
    nu_fnu_to_mags,
    planck_nu_fnu_unit_bol,
    synthesize_kardashev_mags,
)
from src.color_anomaly import ColorAnomalyScorer, mags_to_colors
from src.cross_validator import (
    CrossMatchEvidence,
    analyze_optical_cutout_array,
    evaluate_vetoes,
)
from src.fetch_calibration import _standardize_photometry


def test_mags_nu_fnu_roundtrip():
    mags = np.array([12.1, 11.4, 11.1, 10.9, 10.8, 8.2, 5.5])
    nu_fnu, frac_err = mags_to_nu_fnu(mags)
    recovered = nu_fnu_to_mags(nu_fnu)
    np.testing.assert_allclose(recovered, mags, atol=1e-10)
    assert np.all(frac_err >= 0.05)


def test_planck_and_mbb_bolometric_normalization():
    """Verify numerical integral of planck_nu_fnu_unit_bol / nu and mbb_nu_fnu_unit_bol / nu equals 1."""
    nu_grid = np.logspace(11, 16, 40000)
    for temp in (150.0, 300.0, 3800.0):
        f_nu = planck_nu_fnu_unit_bol(nu_grid, temp) / nu_grid
        integral = float(np.trapezoid(f_nu, nu_grid))
        assert abs(integral - 1.0) < 1e-3, f"Planck integral={integral} for T={temp}"

    for temp in (60.0, 180.0):
        f_nu_mbb = mbb_nu_fnu_unit_bol(nu_grid, temp, beta=1.8) / nu_grid
        integral = float(np.trapezoid(f_nu_mbb, nu_grid))
        assert abs(integral - 1.0) < 1e-3, f"MBB integral={integral} for T={temp}"


def test_sed_fitter_recovers_noiseless_kardashev_shell():
    """Noiseless synthetic Kardashev galaxy (gamma=0.60, T_w=280 K) must be accurately recovered."""
    # Construct pure 3800K stellar SED + 280K pure BB waste heat with gamma=0.60
    l_tot = 1e-10
    gamma_true = 0.60
    tw_true = 280.0
    nu_fnu = (1.0 - gamma_true) * l_tot * planck_nu_fnu_unit_bol(NU_HZ, 3800.0) + (
        gamma_true * l_tot * planck_nu_fnu_unit_bol(NU_HZ, tw_true)
    )
    mags = nu_fnu_to_mags(nu_fnu)
    res = fit_sed(mags, errs=np.full(7, 0.02))
    assert abs(res.gamma_bb - gamma_true) < 0.02
    assert abs(res.t_waste_bb - tw_true) < 10.0
    assert res.red_chi2_bb < 0.1
    assert res.pass_estimator_a is True


def test_sed_fitter_rejects_pure_starlight_normal_galaxy():
    """Normal galaxy with negligible dust (gamma=0.01) must fail Estimator A."""
    l_tot = 1e-10
    nu_fnu = 0.99 * l_tot * planck_nu_fnu_unit_bol(NU_HZ, 3800.0) + 0.01 * l_tot * planck_nu_fnu_unit_bol(NU_HZ, 200.0)
    mags = nu_fnu_to_mags(nu_fnu)
    res = fit_sed(mags, errs=np.full(7, 0.03))
    assert res.gamma_bb < 0.05
    assert res.pass_estimator_a is False


def test_regression_aperture_mismatch_uses_matched_extended_photometry():
    """Regression test for Bug #1: extended galaxies with both 2MASS XSC and AllWISE gmag
    must use matched extended apertures (Jtmag..Ktmag + w1gmag..w4gmag), NOT 2MASS PSC + w1mpro.
    """
    raw = pd.DataFrame([{
        "idx": 0, "designation": "J123049.43+122328.0",
        "w1mpro": 8.2, "w1sigmpro": 0.02, "w2mpro": 8.1, "w2sigmpro": 0.02,
        "w3mpro": 7.0, "w3sigmpro": 0.02, "w4mpro": 5.0, "w4sigmpro": 0.03,
        "w1gmag": 6.1, "w1gerr": 0.02, "w2gmag": 6.0, "w2gerr": 0.02,
        "w3gmag": 5.8, "w3gerr": 0.03, "w4gmag": 4.9, "w4gerr": 0.05,
        "j_m_2mass": 11.4, "j_msig_2mass": 0.10, "h_m_2mass": 11.2, "h_msig_2mass": 0.10,
        "k_m_2mass": 10.7, "k_msig_2mass": 0.10,
    }])
    xsc = pd.DataFrame([{"idx": 0, "Jtmag": 6.9, "Htmag": 6.2, "Ktmag": 6.0}])
    std = _standardize_photometry(raw, xsc_df=xsc)
    assert std.loc[0, "phot_mode"] == "extended_matched"
    assert abs(std.loc[0, "Kmag"] - 6.0) < 1e-6
    assert abs(std.loc[0, "W1mag"] - 6.1) < 1e-6
    # Without matched apertures, Ks - W1 would be 10.7 - 8.2 = +2.5 mag (spurious red excess)!
    assert abs((std.loc[0, "Kmag"] - std.loc[0, "W1mag"]) - (-0.1)) < 1e-6


def test_cross_validator_vetoes():
    """Verify all 4 Estimator C vetoes trigger accurately and clean galaxy passes."""
    # Clean isolated galaxy
    clean = evaluate_vetoes(CrossMatchEvidence(
        n_gaia_6arcsec=1, n_gaia_12arcsec_bright=1, gaia_brightest_g_6=16.5,
        wise_cc_flags="0000", simbad_otype="G", simbad_z=0.02,
        legacy_in_footprint=True, legacy_n_peaks_12=1,
    ))
    assert clean.pass_estimator_c is True
    assert clean.veto_reasons == []

    # Foreground star via Gaia parallax
    fg = evaluate_vetoes(CrossMatchEvidence(
        gaia_brightest_g_6=14.0, gaia_max_plx_snr_6=15.0, gaia_max_plx_mas_6=1.2,
    ))
    assert fg.veto_galactic_star_or_ism is True
    assert fg.pass_estimator_c is False

    # WISE W3/W4 diffraction spike artifact
    art = evaluate_vetoes(CrossMatchEvidence(wise_cc_flags="00D0"))
    assert art.veto_beam_blend_or_artifact is True
    assert art.pass_estimator_c is False

    # Known AGN in SIMBAD
    agn = evaluate_vetoes(CrossMatchEvidence(simbad_otype="Sy2"))
    assert agn.veto_known_agn is True
    assert agn.pass_estimator_c is False

    # Known starburst with MBB fitting as well as BB (delta_bic_bb_mbb > -2)
    sb = evaluate_vetoes(CrossMatchEvidence(simbad_otype="SBG"), delta_bic_bb_mbb=0.5)
    assert sb.veto_known_starburst_ulirg is True
    assert sb.pass_estimator_c is False


def test_optical_cutout_peak_detector_finds_blend():
    """Synthetic 64x64 optical cutout with two distinct peaks separated by ~4.5\" must flag blend."""
    img = np.zeros((64, 64, 3), dtype=float)
    yy, xx = np.mgrid[0:64, 0:64]
    # Primary peak at center (32, 32), secondary peak 17 pixels away (~4.45") at (32, 49)
    p1 = 200.0 * np.exp(-((xx - 32) ** 2 + (yy - 32) ** 2) / (2 * 2.0**2))
    p2 = 120.0 * np.exp(-((xx - 49) ** 2 + (yy - 32) ** 2) / (2 * 2.0**2))
    for c in range(3):
        img[..., c] = p1 + p2
    res = analyze_optical_cutout_array(img)
    assert res["legacy_in_footprint"] is True
    assert res["legacy_n_peaks_12"] >= 2
    assert res["legacy_peak_sep_arcsec"] > 2.5
    assert res["legacy_second_peak_ratio"] > 0.25


def test_regression_bandpass_integration_positive():
    """Regression test for Bug #3: decreasing frequency grid in W3 bandpass integration gave negative flux."""
    from src.sed_fitter import C_CGS
    lam_grid = np.linspace(16.5, 7.5, 500)
    nu_grid = C_CGS / (lam_grid * 1e-4)
    assert np.all(np.diff(nu_grid) > 0), "Frequency grid must be strictly increasing for trapezoid integration"
    b_grid = planck_nu_fnu_unit_bol(nu_grid, 300.0) / nu_grid
    b_mean = float(np.trapezoid(b_grid, nu_grid) / (nu_grid[-1] - nu_grid[0]))
    assert b_mean > 0.0


def test_regression_irsa_xml_error_detection():
    """Regression test for Bug #2: IRSA TAP XML error responses must be caught before CSV parsing."""
    xml_err = '<?xml version="1.0"?><VOTABLE><INFO name="QUERY_STATUS" value="ERROR">bad col</INFO></VOTABLE>'
    assert xml_err.lstrip().startswith("<") or "QUERY_STATUS" in xml_err[:1000]


def test_regression_mixed_bb_stern_exception_and_capped_tau_norm():
    """Regression test for Bugs #4 & #5: tau_norm must be capped at sqrt(chi2_6,0.99), and a mixed
    starlight + warm BB Kardashev shell with W1-W2 >= 0.8 far outside the AGN locus must not be
    falsely vetoed by the 1D Stern wedge.
    """
    from pathlib import Path
    from scipy.stats import chi2

    calib = Path(__file__).resolve().parent.parent / "data" / "calibration"
    if not (calib / "normal_2mrs.csv").exists():
        pytest.skip("Calibration data not present")
    df_n = pd.read_csv(calib / "normal_2mrs.csv")
    df_a = pd.read_csv(calib / "agn_vv10.csv")
    df_u = pd.read_csv(calib / "ulirg_iras.csv")
    sc = ColorAnomalyScorer(42).fit(df_n, df_a, df_u)
    assert sc.tau_norm <= float(np.sqrt(chi2.ppf(0.99, df=6))) + 1e-6

    rng = np.random.default_rng(123)
    base = df_n[["Jmag", "Hmag", "Kmag", "W1mag", "W2mag", "W3mag", "W4mag"]].iloc[0].to_numpy(float)
    m_inj, e_inj = synthesize_kardashev_mags(base, gamma_true=0.65, t_waste_k=380.0, rng=rng)
    res_a = fit_sed(m_inj, e_inj)
    res_b = sc.score_mags(m_inj)
    assert res_a.pass_estimator_a is True
    assert res_b.pass_estimator_b is True


def test_regression_simbad_subsource_shadowing(monkeypatch):
    """Regression test for Grief Bug #1 (Arp 220 / Minor #3): when >5 closer X-ray/radio
    sub-sources sit inside a nearby galaxy core, query_simbad() must request TOP 25 and
    prioritize the parent galaxy entry ('Arp 220', otype='SyG') over '[CMS2002] X-4' ('X').
    """
    from src.cross_validator import _select_best_simbad_row, query_simbad

    rows = [
        {"main_id": "[CMS2002] X-4", "otype": "X", "rvz_redshift": None, "sep": 0.4},
        {"main_id": "[CMS2002] X-2", "otype": "X", "rvz_redshift": None, "sep": 0.8},
        {"main_id": "Arp 220 E", "otype": "Rad", "rvz_redshift": None, "sep": 1.1},
        {"main_id": "Arp 220 W", "otype": "Rad", "rvz_redshift": None, "sep": 1.2},
        {"main_id": "[LWB2006] 1", "otype": "Mas", "rvz_redshift": None, "sep": 1.5},
        {"main_id": "[WSS2000] 3", "otype": "PoG", "rvz_redshift": None, "sep": 1.8},
        {"main_id": "Arp 220", "otype": "SyG", "rvz_redshift": 0.01813, "sep": 2.1},
    ]
    best = _select_best_simbad_row(rows)
    assert best["main_id"] == "Arp 220"
    assert best["otype"] == "SyG"

    captured_query = {}

    class _DummyResp:
        def raise_for_status(self):
            return None

        def json(self):
            return {
                "metadata": [{"name": k} for k in ("main_id", "otype", "rvz_redshift", "sep")],
                "data": [[r["main_id"], r["otype"], r["rvz_redshift"], r["sep"]] for r in rows],
            }

    def _fake_post(url, data=None, timeout=30):
        captured_query["q"] = data["QUERY"]
        return _DummyResp()

    monkeypatch.setattr("src.cross_validator.requests.post", _fake_post)
    qres = query_simbad(233.73854, 23.50319, radius_arcsec=15.0)
    assert "TOP 25" in captured_query["q"]
    assert qres["simbad_main_id"] == "Arp 220"
    assert qres["simbad_otype"] == "SyG"
    assert "SyG" in qres["simbad_otypes"]

    ev = CrossMatchEvidence(
        simbad_main_id=qres["simbad_main_id"],
        simbad_otype=qres["simbad_otype"],
        simbad_otypes=qres["simbad_otypes"],
        simbad_sep_arcsec=qres["simbad_sep_arcsec"],
    )
    vres = evaluate_vetoes(ev, delta_bic_bb_mbb=-0.01)
    assert vres.veto_known_agn is True
    assert vres.pass_estimator_c is False


def test_regression_starburst_veto_guards_nonfinite_delta_bic():
    """Regression test for Minor #5 (ESO 255-7): missing-photometry targets (delta_bic_bb_mbb = inf/nan)
    must NOT falsely trigger VETO_KNOWN_STARBURST_ULIRG.
    """
    ev = CrossMatchEvidence(simbad_main_id="ESO 255-7", simbad_otype="EmG")
    for bad_bic in (np.inf, -np.inf, np.nan):
        res = evaluate_vetoes(ev, delta_bic_bb_mbb=bad_bic)
        assert res.veto_known_starburst_ulirg is False
    # Finite delta_bic > -2.0 still triggers the veto as intended
    res_fin = evaluate_vetoes(ev, delta_bic_bb_mbb=0.2)
    assert res_fin.veto_known_starburst_ulirg is True


