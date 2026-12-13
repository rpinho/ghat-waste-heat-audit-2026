# GRIEF.md — Harsh Referee Audit of Our Own G-HAT 50-Galaxy Re-Audit

**Audit Timestamp (UTC):** 2026-12-13T14:42:00Z  
**Bottom-Line Verdict:** Across the 50 highest-$\gamma$ G-HAT galaxies (Griffith et al. 2015, ApJS 217, 25, Table 6), **2 / 50** survive our frozen 3-estimator `(A + B + C)` pipeline (`Arp 220` and `2MASX J05432362+5400439`), and **0 / 50** survive independent far-IR + literature verification. Both frozen survivors are **confirmed astrophysical false positives** (prototypical local ULIRG/LIRG starbursts) that expose concrete, instructive failure modes in our own pipeline.

---

## 1. Failure Mode #1 (Confirmed Bug): SIMBAD Nearest-Neighbor Sub-Source Shadowing Let `Arp 220` Slip Past Estimator C
- **What happened:** Rank 3 (`Arp 220`, the prototypical local ULIRG starburst merger, $L_{\rm IR} \approx 1.4 \times 10^{12}\,L_\odot$) passed all three frozen estimators (`gamma_bb = 0.7954`, `T_w = 139.7 K`, `d_ulirg = 4.04`, `pass_all_abc = True`).
- **Root cause:** `query_simbad()` sorted all SIMBAD objects within $15''$ by angular separation and took `rows[0]` as the primary identification. Because `Arp 220` is heavily studied at high angular resolution, a Chandra X-ray point source inside its core (`[CMS2002] X-4`, `otype = "X"`) lay closer to the WISE centroid than `Arp 220`'s cataloged galaxy center! The same sub-source shadowing occurred for `NGC 3239` (`SN 2012A`), `UGCA 116` (`[KRJ2014] C`), and `NGC 92` (`[TSM2014] TF36`).
- **Why Estimator A & B also passed `Arp 220`:**
  - In 2MASS+WISE (stopping at $22\,\mu{\rm m}$), `chi2_bb = 9.72` vs `chi2_mbb = 9.73` (`delta_bic_bb_mbb = -0.01`, completely indistinguishable from dust!) and `chi2_agn = 6.49` (`delta_bic_bb_agn = +3.23`, still below the `+6.0` cutoff).
  - In Estimator B, `Arp 220` passed (`d_ulirg = 4.042 > 3.548`) primarily because of an **undisclosed photometry-mode mismatch** (see Section 7 below): `Arp 220` inside `ulirg_iras.csv` (`profile` mode, $K_s - W1 = +1.405\,{\rm mag}$) scores `d_ulirg = 3.277 < 3.548` (fail), whereas in `extended_matched` mode ($K_s - W1 = +0.136\,{\rm mag}$, $1.269\,{\rm mag}$ bluer) it jumps to `d_ulirg = 4.042` (pass).
- **Disposition (updated in R1):** `query_simbad()` has now been fixed (`SELECT TOP 25` + `_select_best_simbad_row()` prioritizing extragalactic parent galaxy otypes over embedded X-ray/radio/SN sub-sources), verified by a direct regression test (`test_regression_simbad_subsource_shadowing`). The frozen fetched snapshot `results/ghat50_fetched_catalog.csv` is retained untouched so the original unblinding record remains fully auditable.

---

## 2. Failure Mode #2 (Confirmed Physical Limitation — Assumption A1 in the Wild): $22\,\mu{\rm m}$ Truncation Let LIRG `2MASX J05432362+5400439` Survive
- **What happened:** Rank 41 (`2MASX J05432362+5400439`, RA $= 85.8485^\circ$, Dec $= +54.0123^\circ$, $z = 0.027019$, $|b| = 12.47^\circ$) was the only other frozen `(A + B + C)` survivor (`gamma_bb = 0.5557`, `T_w = 173.6 K`, `d_ulirg = 3.60` vs `tau_astro = 3.55`, `iso_score = -0.0033` vs `iso_thresh = +0.0008`, SIMBAD/NED type = generic `G`, outside Legacy DR10 footprint).
- **Refutation via public far-IR + radio catalogs (VizieR CfA):**
  - **IRAS (`II/156A/main`, `IRAS F05393+5359`):** $F_{12} < 0.166\,{\rm Jy}$, $F_{25} = 0.467\,{\rm Jy}$, **$F_{60} = 2.01\,{\rm Jy}$**, **$F_{100} = 2.90\,{\rm Jy}$**.
  - **AKARI-FIS (`II/298/fis`, `0543241+540042`):** $S_{65} = 1.71\,{\rm Jy}$, **$S_{90} = 1.94 \pm 0.09\,{\rm Jy}$**, **$S_{140} = 2.57 \pm 0.29\,{\rm Jy}$**.
  - **AKARI-IRC (`II/297/irc`):** $S_{9} = 0.088\,{\rm Jy}$, $S_{18} = 0.288\,{\rm Jy}$.
  - **NVSS (`VIII/65/nvss`, `054323+540044`):** $S_{1.4\,{\rm GHz}} = 6.9 \pm 0.5\,{\rm mJy}$.
  - **Physical verdict:** A $173.6\,{\rm K}$ Kardashev blackbody peaks at $\lambda \approx 17\,\mu{\rm m}$ and falls by $>100\times$ by $140\,\mu{\rm m}$. Instead, `2MASX J05432362+5400439` **rises monotonically from $18\,\mu{\rm m}$ ($0.29\,{\rm Jy}$) to $100\text{--}140\,\mu{\rm m}$ ($2.6\text{--}2.9\,{\rm Jy}$)** — textbook $T_{\rm dust} \approx 35\,{\rm K}$ star-forming dust in a Luminous Infrared Galaxy ($L_{\rm IR} \approx 1.0 \times 10^{11}\,L_\odot$) sitting dead-center on the Helou et al. (1985) starburst radio–IR correlation ($q_{\rm IR} \approx 2.48$). Even in 2MASS+WISE alone, `chi2_bb = 9.47` vs `chi2_mbb = 9.62` (`delta_bic_bb_mbb = -0.15`) offered zero preference for pure blackbody waste heat over dust.
- **Lesson:** Any future Kardashev waste-heat search MUST incorporate far-IR photometry (IRAS/AKARI/Herschel $60\text{--}160\,\mu{\rm m}$) directly into Estimator A so cold-dust LIRGs/ULIRGs cannot hide behind the $22\,\mu{\rm m}$ W4 cutoff!

---

## 3. Harsh Referee Attack #3: Did Estimator C Over-Veto Genuine Candidates?
- Estimator C vetoed **43 / 50** targets after the R1 `np.isfinite()` fix (44 / 50 in original freeze; `35` known AGN, `24` beam blends/artifacts, `9` Galactic stars/ISM, `6` known starbursts/ULIRGs).
- **Fair critique:** Could `VETO_BEAM_BLEND_OR_ARTIFACT` (24/50) falsely reject a nearby resolved galaxy because its own bright spiral-arm HII regions or foreground field stars create multiple peaks in Legacy DR10 / Gaia DR3? And could `VETO_KNOWN_AGN` falsely reject a galaxy with a weak LINER (`LIN`) or uncertain `AG?` label?
- **Direct check on ALL 9 `(A + B)` photometry-only survivors (ignoring Estimator C completely):**
  1. Rank 2 (`IRAS 04259-0440`): Known IRAS ULIRG/LINER.
  2. Rank 3 (`Arp 220`): Prototypical ULIRG merger.
  3. Rank 9 (`MCG +02-60-017` / `Z 432-31`): Confirmed Seyfert 2 (`Sy2`).
  4. Rank 12 (`IC 860`): Well-known compact obscured nucleus / LIRG (`LIN`, Aalto et al. 2019).
  5. Rank 14 (`IC 4686`): Interacting starburst/LIRG triplet (`IC 4686/4687/4689`).
  6. Rank 29 (`2MASX J00082041+4037560` / `NPM1G +40.0002`): Confirmed Seyfert 2 (`Sy2`).
  7. Rank 30 (`NGC 814`): Known HII/AGN-composite starburst lenticular (`AG?`).
  8. Rank 41 (`2MASX J05432362+5400439` / `IRAS F05393+5359`): Confirmed cold-dust LIRG (Section 2 above).
  9. Rank 43 (`2XMM J105918.1+243234` / `IRAS 10565+2448`): Famous interacting ULIRG merger (`LIN`).
- **Conclusion:** Even with Estimator C completely disabled, **0 / 9** photometry-only survivors are unexplained astrophysical anomalies.

---

## 4. Harsh Referee Attack #4: Missing 7-Band Photometry on 5 / 50 Targets
- Five targets (`NGC 3239`, `ESO 255-7`, `MCG-02-33-099`, `2MASX J13481892-5058391`, `AM 0223-245`) had `n_bands = 0` because 4 large interacting mergers had $>10''$ centroid offsets between Griffith Table 6 and IRSA AllWISE, and 1 lacked complete 7-band 2MASS+WISE magnitudes.
- All 5 are independently identified as well-known interacting galaxy mergers (`IG`/`GiG`/`EmG`) or AGN candidates (`LEDA 90183`) in SIMBAD/NED and vetoed by Estimator C.

---

## 5. Harsh Referee Attack #5: Multi-Temperature Dyson Swarm Blind Spot (Assumption A4) & Estimator-C Clean Targets
- As proven in `ASSUMPTIONS.md` (A4), a broad multi-temperature Dyson swarm ($T \in [120, 450]\,{\rm K}$) has `red_chi2_bb = 9.40 > 8.0` and fails Estimator A.
- Could one of the 4 Estimator-C-clean targets that failed Estimator A or B be a multi-temperature Dyson swarm?
  - Rank 4 (`UGCA 116` = `II Zw 40`): Archetypal blue compact dwarf starburst merger.
  - Rank 36 (`6dFGSg J080106.6-660915`): Known HII emission-line galaxy (`H2G`).
  - Rank 39 (`NGC 92`): Interacting spiral in Robert's Quartet.
  - Rank 45 (`NGC 1377`): Famous obscured nascent molecular outflow / S0 galaxy (Aalto et al. 2012).
- **Conclusion:** None of the 6 Estimator-C-clean targets are unexplained.

---

## 6. Harsh Referee Attack #6: Pre-Unblinding v1 → v2 Threshold Amendment
- We amended `SIGMA_FLOOR` ($0.05 \to 0.08$), `red_chi2_bb` ($\le 5.0 \to \le 8.0$), `tau_norm` cap, and the mixed-BB Stern-wedge exception in `FREEZE.md` Section 5 after v1 failed synthetic injection recovery (`38.2%` / `4.7%`).
- **Defense:** This amendment was executed and committed (`aa72323`) while **100% blind** (before `arXiv:1504.03418` was even downloaded), motivated purely by synthetic injections on real 2MRS hosts. Moreover, relaxing v1 → v2 made the pipeline *more* permissive (higher recall), so it could only increase — never artificially suppress — the number of unblinded survivors.

---

## 7. Harsh Referee Attack #7 (R1): Estimator B Photometry-Mode Mismatch (`profile` Calibration vs `extended_matched` Targets)
- **Defect:** In `src/fetch_calibration.py`, `agn_vv10.csv` ($N = 883$) and `ulirg_iras.csv` ($N = 394$) were standardized without 2MASS XSC (`100% profile`: 2MASS PSC + AllWISE `mpro`), whereas `normal_2mrs.csv` (1,120/1,154) and the G-HAT targets (38/45) used `extended_matched` (2MASS XSC + AllWISE `gmag`). Because extended nearby galaxies suffer the 2MASS-PSC vs WISE-PSF aperture offset (Assumption A2), `ulirg_iras.csv` has median $K_s - W1 = +1.476\,{\rm mag}$ (and `agn_vv10.csv` $+1.234\,{\rm mag}$), compared to $+0.345\,{\rm mag}$ for `extended_matched` G-HAT targets (vs $+1.474\,{\rm mag}$ for the 7 `profile` G-HAT targets).
- **Impact:** This mismatch pushes `extended_matched` targets *away* from the `profile` ULIRG/AGN clouds (inflating Estimator B pass rates — e.g., shifting `Arp 220` from `d_ulirg = 3.277` to `4.042` — and was not caught by `run_controls.py` because both ULIRG train and test halves were `profile`). Crucially, it biases Estimator B toward **more false positives, never missed Type-III anomalies**, so the 0/50 null conclusion is conservative and unaffected. Any v3 pipeline should fetch 2MASS XSC for `ulirg_iras.csv` and `agn_vv10.csv` so all three calibration loci match the target photometry mode.

---

## 8. Harsh Referee Attack #8 (R1): All-Sky Calibration–Target Overlap (16/50)
- **Receipt:** Although all calibration catalogs were independently fetched from standard all-sky VizieR tables prior to unblinding, post-unblinding cross-matching within $15''$ shows **16/50** bright local G-HAT Table 6 galaxies physically appear in `data/calibration/*.csv`:
  - `ulirg_iras.csv` (14): Ranks 1 (`NGC 4355`), 3 (`Arp 220`), 4 (`UGCA 116`), 7 (`ESO 350-38`), 10 (`ESO 286-19`), 11 (`NGC 1614`), 16 (`IRAS F15163+4255-NW`), 21 (`ESO 148-2`), 22 (`Mrk 273`), 24 (`ESO 255-7`), 31 (`MCG+12-02-001`), 35 (`MCG-02-01-051`), 48 (`IC 342`), 50 (`NGC 7714`).
  - `agn_vv10.csv` (1): Rank 29 (`2MASX J00082041+4037560`).
  - `normal_2mrs.csv` (1): Rank 13 (`IC 630`).
- **Impact:** This is expected for all-sky local galaxy reference catalogs and did not artificially suppress any survivor (indeed, due to Section 7's photometry-mode shift, `Arp 220` and Rank 29 both still passed Estimator B). Future versions should explicitly deduplicate targets from reference sets after target selection.

---

## 9. Harsh Referee Attack #9 (R1): Synthetic Control Caveat for Estimator C & `np.inf` Guard
- **Estimator C synthetic control qualification:** In `src/run_controls.py`, the 2,500 synthetic Kardashev injections use hardcoded clean metadata (`n_gaia_6arcsec=1`, `simbad_otype="G"`, `legacy_n_peaks_12=1`) and the 400 `blend_fgstar` nulls use hardcoded contaminated Gaia/Legacy flags (`gaia_max_plx_snr_6=18.0` or `legacy_n_peaks_12=2, sep=5.2"`). Accordingly, Estimator C's `100%` injection pass rate and `0.0%` blend FPR in `controls_summary.json` are **deterministic-flag verification checks**, not end-to-end imaging/astrometry simulations of resolved spiral-arm HII knots or chance field stars. On the real G-HAT 50 sample, the risk of Estimator C over-vetoing is bounded directly by the **0/9** photometry-only `(A+B)` audit in Section 3.
- **Missing-photometry `np.inf` guard (R1 fix):** Previously, `evaluate_vetoes()` tested `delta_bic_bb_mbb > -2.0` without `np.isfinite()`, causing missing-photometry (`n_bands = 0`, `delta_bic_bb_mbb = inf`) Ranks 24 (`ESO 255-7`) and 49 (`AM 0223-245`) to trigger `VETO_KNOWN_STARBURST_ULIRG` with zero fitted bands. Adding `np.isfinite(delta_bic_bb_mbb)` (covered by `test_regression_starburst_veto_guards_nonfinite_delta_bic`) cleanly fixes this edge case (`veto_known_starburst_ulirg`: 8 → 6, `pass_estimator_c`: 6 → 7, `pass_all_abc`: unchanged at 2/50).

