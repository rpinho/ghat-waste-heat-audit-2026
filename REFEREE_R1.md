# REFEREE_R1.md — Independent CLEAN_ROOM Referee Audit

**Target Workspace:** `ghat-waste-heat-audit-2026`  
**Audit Date (UTC):** 2026-12-13T15:02:00Z  
**Audited Commit:** `cc5a4cd3107b2cb85d56f0180a1389480d43f0ff`  
**VERDICT: MINOR REVISION**

---

## Executive Summary

This independent `CLEAN_ROOM` audit verified the pre-unblinding git freeze, all three estimators (`src/sed_fitter.py`, `src/color_anomaly.py`, `src/cross_validator.py`), the 5,500-trial control suite (`results/controls_*.csv`, `results/controls_summary.json`), the 50-galaxy unblinding outputs (`results/ghat50_*.csv`, `results/ghat50_summary.json`), live VizieR CfA far-IR/radio refutation of Rank 41 (`2MASX J05432362+5400439` / `IRAS F05393+5359`), and a fresh-clone bit-for-bit SHA-256 reproduction.

- **Core scientific conclusion stands (0 FATAL flaws):** Across the 50 highest-$\gamma$ G-HAT galaxies (Griffith et al. 2015, ApJS 217, 25, Table 6), **2/50** survive the frozen `(A + B + C)` pipeline (`Arp 220`, `2MASX J05432362+5400439`) and **0/50** survive astrophysical verification. Blinding discipline is confirmed by git history (`dcd11d4` and `aa72323` precede target archive download; zero post-unblinding changes to any estimator or `FREEZE.md`).
- **Why `MINOR REVISION` rather than `ACCEPT`:** The audit uncovered a concrete, undisclosed photometry-mode mismatch between Estimator B's ULIRG/AGN calibration sets (`100% profile`) and the G-HAT targets (`38/45 extended_matched`), a factual inaccuracy in the "strictly disjoint" calibration claim (`16/50` G-HAT targets appear in the reference catalogs), and several minor control-design and code-hygiene defects. None of these can conceal a genuine Type-III anomaly (the photometry-mode mismatch actually *inflated* Estimator B pass rates), so the 0/50 null conclusion is robust, but the defects must be documented or fixed before external release.

---

## Independent Verification Receipts

| Check | Reported | Independently Verified | Status |
|---|---|---|---|
| `pytest` suite (`python -m pytest -v`) | 11/11 passed | 11/11 passed in 2.64s | PASS (see Minor #7 for `PYTHONPATH`) |
| Synthetic injections ($N=2,500$; $N_{\rm hi}=988$) | A=93.62%, B=84.21%, ABC=79.15%, med $\|\Delta\gamma\|=0.0255$ | A=93.6235%, B=84.2105%, ABC=79.1498%, med $\|\Delta\gamma\|=0.025522$ | EXACT MATCH |
| Null controls ($N=3,000$) | ABC FPR=0.067% (ULIRG 0%, AGN 0%, Scram 0.20%, Blend 0%) | ABC FPR=0.000667 (ULIRG 0.00000, AGN 0.00000, Scram 0.00200, Blend 0.00000) | EXACT MATCH |
| G-HAT Table 6 unblinding ($N=50$) | 45/50 7-band, 38 ext-matched; A=16, B=28, C=6, AB=9, ABC=2 | 50 targets, 45 7-band, 38 ext-matched; A=16, B=28, C=6, AB=9, ABC=2 | EXACT MATCH |
| Rank 41 (`IRAS F05393+5359`) live VizieR CfA check | IRAS $F_{60}=2.01, F_{100}=2.90\,{\rm Jy}$; AKARI $S_{90}=1.94, S_{140}=2.57\,{\rm Jy}$; NVSS $6.9\pm0.5\,{\rm mJy}$ | `II/156A/main` ($1.7''$): $F_{12}<0.166, F_{25}=0.467, F_{60}=2.01, F_{100}=2.90\,{\rm Jy}$; `II/298/fis` ($4.1''$): $S_{65}=1.710, S_{90}=1.936\pm0.089, S_{140}=2.569\pm0.291\,{\rm Jy}$; `II/297/irc` ($1.66''$): $S_9=0.0881, S_{18}=0.2881\,{\rm Jy}$; `VIII/65/nvss` ($0.71''$): $6.9\pm0.5\,{\rm mJy}$ | EXACT MATCH |
| Fresh-clone rerun (`<fresh-clone-dir>`) | Bit-for-bit SHA-256 match | `ghat50_unblinded_results.csv` (`447ef8fc886e`), `ghat50_summary.json` (`e7fd96129671`), `assumption_checks.json` (`14cb72ffe221`): all `YES` | EXACT MATCH |

---

## FATAL Issues

None.

---

## MINOR Issues (with Exact Line/Number Receipts)

### Minor #1 — Undisclosed Photometry-Mode Mismatch in Estimator B (`profile` Calibration vs `extended_matched` Targets)
- **Receipt:**
  - `src/fetch_calibration.py:207` (`agn_vv10.csv`) and `src/fetch_calibration.py:241` (`ulirg_iras.csv`) call `_standardize_photometry(raw)` **without** `xsc_df`, forcing **100% `profile`** photometry (2MASS PSC + AllWISE `mpro`) on all 883 AGN and all 394 IRAS ULIRGs/LIRGs, whereas `normal_2mrs.csv` (`src/fetch_calibration.py:180`) uses `extended_matched` for 1,120/1,154 rows and `src/unblind_ghat50.py:147` uses `extended_matched` for 38/45 G-HAT targets.
  - Because nearby extended IRAS RBGS galaxies suffer the exact 2MASS-PSC vs WISE-PSF aperture offset documented in `ASSUMPTIONS.md` (A2), `ulirg_iras.csv` has median $K_s - W1 = +1.476\,{\rm mag}$ (and `agn_vv10.csv` has $+1.234\,{\rm mag}$), compared to $+0.345\,{\rm mag}$ for `extended_matched` G-HAT targets (and $+1.474\,{\rm mag}$ for the 7 `profile` G-HAT targets).
  - **Concrete proof on `Arp 220`:** `Arp 220` (`UGC 09913`) is literally inside `data/calibration/ulirg_iras.csv` (`profile`: $K_s - W1 = +1.405\,{\rm mag}$), where `ColorAnomalyScorer.score_mags` gives `d_ulirg = 3.277 < 3.548` (`pass_estimator_b = False`). When scored in `results/ghat50_fetched_catalog.csv` (`extended_matched`: $K_s - W1 = +0.136\,{\rm mag}$, $1.269\,{\rm mag}$ bluer), its distance jumps to `d_ulirg = 4.042 > 3.548` (`pass_estimator_b = True`).
- **Impact:** Does not invalidate the 0/50 null result (it biases Estimator B toward *more* false positives, not missed anomalies, and explains why `Arp 220` and `2MASX J05432362+5400439` passed Estimator B). However, `GRIEF.md` Section 1 misattributes `Arp 220`'s `d_ulirg = 4.04` to being "an extreme ULIRG" rather than to this `profile`-vs-`extended_matched` mismatch, and `run_controls.py` did not detect it because both ULIRG train and test halves were `profile`.
- **Required fix:** Disclose this in `GRIEF.md` (and fetch 2MASS XSC for `ulirg_iras.csv` / `agn_vv10.csv` in any v3 pipeline).

### Minor #2 — Calibration–Target Overlap Contradicts "Strictly Disjoint" Wording
- **Receipt:** `FREEZE.md:41` and `src/fetch_calibration.py:3` state that the calibration sets are *"strictly disjoint from G-HAT target scoring."* Cross-matching `results/ghat50_fetched_catalog.csv` against `data/calibration/*.csv` within $15''$ finds **16/50** physical overlaps:
  - `ulirg_iras.csv` (14): Ranks 1 (`NGC 4355`), 3 (`Arp 220`, $0.05''$), 4 (`UGCA 116`), 7 (`ESO 350-38`), 10 (`ESO 286-19`), 11 (`NGC 1614`), 16 (`IRAS F15163+4255-NW`), 21 (`ESO 148-2`), 22 (`Mrk 273`), 24 (`ESO 255-7`, $13.6''$), 31 (`MCG+12-02-001`), 35 (`MCG-02-01-051`), 48 (`IC 342`), 50 (`NGC 7714`).
  - `agn_vv10.csv` (1): Rank 29 (`2MASX J00082041+4037560`, $0.85''$).
  - `normal_2mrs.csv` (1): Rank 13 (`IC 630`, $0.10''$).
- **Impact:** Not a blinding violation (the calibration catalogs were fetched from standard all-sky VizieR tables before unblinding), and due to Minor #1 the overlap did not artificially suppress `Arp 220` or the 9 A+B survivors. Still, the "strictly disjoint" phrasing must be corrected to note the natural overlap of bright local IRAS/2MRS/VV10 galaxies with G-HAT Table 6 (or deduplicated in a future revision).

### Minor #3 — SIMBAD Sub-Source Shadowing Regression Test Does Not Fix `query_simbad()`
- **Receipt:** `GRIEF.md:10,14` documents that `query_simbad()` (`src/cross_validator.py:257-293`) missed `Arp 220` because `SELECT TOP 5 ... ORDER BY sep ASC` returned closer sub-sources (`[CMS2002] X-4`), and states it is *"covered by a permanent `pytest` regression test (`test_regression_simbad_subsource_shadowing`)."* However, `tests/test_pipeline.py:190-204` only calls `evaluate_vetoes()` with manually constructed `simbad_otypes="X|SyG|IG"`; `query_simbad()` itself remains unfixed (`TOP 5`, `rows[0]` as primary). On dense cores with $>5$ X-ray/radio/cluster entries within $15''$, `Arp 220`'s parent galaxy otype will still not appear in `simbad_otypes`.
- **Required fix:** Clarify in `GRIEF.md` that the frozen `query_simbad()` was intentionally left untouched to preserve SHA-256 reproducibility and that fixing it requires querying `TOP 25` / prioritizing extragalactic parent otypes.

### Minor #4 — Tautological Estimator C Metadata in `run_controls.py`
- **Receipt:**
  - `src/run_controls.py:225-236`: All 400 `blend_fgstar` nulls receive hardcoded, guaranteed-to-veto Gaia/Legacy flags (`gaia_max_plx_snr_6=18.0` or `legacy_n_peaks_12=2, legacy_second_peak_ratio=0.5, legacy_peak_sep_arcsec=5.2`), guaranteeing `fpr_c = 0.000` by construction (while photometry-only `fpr_ab = 0.775`).
  - `src/run_controls.py:96-106`: All 2,500 synthetic Kardashev injections receive identical hardcoded clean metadata (`n_gaia_6arcsec=1`, `simbad_otype="G"`, `legacy_n_peaks_12=1`), so Estimator C's false-veto rate on resolved spiral galaxies with HII regions or chance foreground stars is never tested in the injection suite (even though `VETO_BEAM_BLEND_OR_ARTIFACT` fired on 24/50 real G-HAT targets).
- **Impact:** The 0/9 photometry-only `(A+B)` check in `GRIEF.md` Section 3 adequately guards against Estimator C over-vetoing on the G-HAT 50 sample, but the control suite's Estimator C recovery (100%) and blend FPR (0%) should be explicitly qualified as deterministic-flag checks rather than end-to-end imaging/astrometry simulations.

### Minor #5 — Unchecked `np.inf` in `VETO_KNOWN_STARBURST_ULIRG` for Missing-Photometry Targets
- **Receipt:** When `n_bands < 5`, `fit_sed()` returns `delta_bic_bb_mbb = np.inf` (`src/sed_fitter.py:172`). `evaluate_vetoes()` (`src/cross_validator.py:163`) checks `known_sb and (delta_bic_bb_mbb > -2.0)` without `np.isfinite(delta_bic_bb_mbb)`. As a result, Rank 24 (`ESO 255-7`, `n_bands = 0`, `simbad_otype = EmG`) triggered `VETO_KNOWN_STARBURST_ULIRG` despite having zero fitted bands.

### Minor #6 — Minor Prose-vs-Code and Documentation Drift
- **Receipts:**
  1. `FREEZE.md:58-59` omits `AG?`, `Bz?`, `RG`, `BZG`, `BZQ`, `Seyfert*`, `QSO_Candidate` from `AGN_OTYPES` and `GrG`, `EmG`, `bCG`, `IRG` from `STARBURST_OTYPES`, whereas `src/cross_validator.py:36-44` includes them (frozen before unblinding in `aa72323`, so no blinding breach, just prose drift). Notably, `AG?` vetoed Ranks 14 (`IC 4686`), 30 (`NGC 814`), and 34 (`LEDA 90183`).
  2. `ASSUMPTIONS.md:19` cites `red_chi2 = 213.62 (at 5% floor)`, whereas `results/assumption_checks.json:13` reports `97.32` (at the v2 8% floor).
  3. `STATUS.md:8` states `10 passing pytest tests` for commit `aa72323`, while the git commit message for `aa72323` says `11 pytest tests` (actual count in `aa72323` was 10; 11th test added in `b4c740c`).

### Minor #7 — Reproducibility Ergonomics & Untracked Control CSVs
- **Receipts:**
  1. Running `.venv/bin/pytest` directly fails with `ModuleNotFoundError: No module named 'src'` (requires `.venv/bin/python -m pytest` or `PYTHONPATH=.`) because there is no `pyproject.toml` or `pytest.ini` setting `pythonpath = .`.
  2. `git status -s` shows two untracked files (`?? results/controls_injections.csv`, `?? results/controls_nulls.csv`) that are neither committed nor listed in `.gitignore`.
