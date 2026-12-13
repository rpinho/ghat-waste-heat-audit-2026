# FREEZE.md — Pre-Registered Protocol for Independent Re-Audit of the 50 Highest-Gamma G-HAT Galaxies

**Pre-registration Timestamp (UTC):** 2026-12-13T14:16:00Z  
**Workspace:** `ghat-waste-heat-audit-2026`  
**Blinding Status:** BLIND (Zero G-HAT target rows downloaded, inspected, or scored prior to this commit.)

---

## 1. Exact Target Candidate List Source
- **Reference:** Griffith, R. L., Wright, J. T., Maldonado, J., Povich, M. S., Sigurdsson, S., & Mullan, B. (2015), *The $\hat{G}$ Infrared Search for Extraterrestrial Civilizations with Large Energy Supplies. III. The Reddest Extended Sources in WISE*, ApJS, 217, 25 (`arXiv:1504.03418`).
- **Retrieval Method (executed ONLY at unblinding):** Download the official public arXiv LaTeX/source archive (`https://arxiv.org/e-print/1504.03418`) and parse the published catalog table of the 50 highest-$\gamma$ extended WISE galaxy candidates (Table 5 / highest-$\gamma$ sample of 50 galaxies reported in Griffith et al. 2015; if multiple tables exist, extract the exact 50-galaxy high-$\gamma$ sample ranked by $\gamma$ as defined in the paper).
- **Public Catalogs Used for Target Re-Audit:**
  1. **AllWISE** (`II/328/allwise` via VizieR CfA / IRSA TAP `allwise_p3as_psd`): `W1, W2, W3, W4` profile-fit and elliptical/aperture magnitudes (`w1mpro..w4mpro`, `w1gmag..w4gmag`), uncertainties, `cc_flags`, `ext_flg`, `ph_qual`, `nb`, `na`.
  2. **2MASS** (`VII/233/xsc` and `II/246/out` via VizieR CfA / IRSA): `J, H, K_s` magnitudes and uncertainties.
  3. **Gaia DR3** (`gaiadr3.gaia_source` via ESA Gaia TAP): all sources within $15''$ (parallax $\varpi$, $\sigma_\varpi$, proper motion $\mu$, $\sigma_\mu$, `phot_g_mean_mag`, `ruwe`, `astrometric_excess_noise_sig`, `ipd_frac_multi_peak`, `in_qso_candidates`, `in_galaxy_candidates`, `non_single_star`).
  4. **SIMBAD** (CfA TAP `simbad.cfa.harvard.edu`): all objects within $15''$ (`main_id`, `otype`, `otypes`, `rvz_redshift`, `sp_type`).
  5. **NED** (`ned.ipac.caltech.edu`): object lookup / cone search within $15''$ (`prefname`, `pretype`, `z`).
  6. **Legacy Surveys DR10** (`legacysurvey.org/viewer/jpeg-cutout`): $64\times 64$ pixel ($16.8'' \times 16.8''$ at $0.262''$/pix) optical $g,r,z$ cutouts for quantitative blend/multi-source peak detection and flux-concentration check (for targets within DR10 footprint).

---

## 2. Three Independent Estimators / Classifiers

### Estimator A: Modified-Blackbody + Stellar-Population SED Fitter (`src/sed_fitter.py`)
- **Bands:** 7 NIR+MIR bands: $J\,(1.235\,\mu{\rm m})$, $H\,(1.662\,\mu{\rm m})$, $K_s\,(2.159\,\mu{\rm m})$, $W1\,(3.353\,\mu{\rm m})$, $W2\,(4.603\,\mu{\rm m})$, $W3\,(11.561\,\mu{\rm m})$, $W4\,(22.088\,\mu{\rm m})$.
- **Flux conversion:** Standard Vega zero points: $F_{\nu,0} = [1594, 1024, 666.7, 309.540, 171.787, 31.674, 8.363]\,{\rm Jy}$ (Cohen et al. 2003; Jarrett et al. 2011). Minimum fractional flux uncertainty floor: $\sigma_{\rm floor} = 0.05$ (5%, $\approx 0.054\,$mag) added in quadrature to catalog errors to absorb 2MASS–WISE aperture/calibration systematics.
- **Models fitted to $\nu F_\nu$ (erg s$^{-1}$ cm$^{-2}$) via bounded nonlinear least squares (`scipy.optimize.least_squares` with multi-start grid):**
  1. **Model BB (Kardashev waste-heat hypothesis):** Stellar Rayleigh–Jeans / blackbody ($T_\star \in [2500, 6000]\,{\rm K}$) + pure blackbody waste heat ($\beta = 0$, $T_w \in [80, 700]\,{\rm K}$).
     $$\hat{\gamma}_{\rm BB} = \frac{L_{\rm BB}}{L_\star + L_{\rm BB}}$$
     where $L_{\rm BB}$ and $L_\star$ are exact analytically integrated bolometric fluxes ($\int_0^\infty F_\nu d\nu$).
  2. **Model MBB (Dusty starburst / ULIRG hypothesis):** Stellar blackbody + modified blackbody dust ($\beta = 1.8$, $T_d \in [40, 500]\,{\rm K}$) + optional $11.3\,\mu{\rm m}$ PAH excess amplitude in W3 (constrained $\ge 0$).
  3. **Model AGN (Hot-dust torus / power-law AGN hypothesis):** Stellar blackbody + power-law continuum $F_\nu \propto \nu^{-\alpha}$ ($\alpha \in [0.5, 3.5]$) over $\lambda \ge 2\,\mu{\rm m}$.
- **Pass Criterion for Estimator A (Kardashev-like SED):**
  - $\hat{\gamma}_{\rm BB} \ge 0.25$
  - $\hat{T}_w \in [100, 600]\,{\rm K}$
  - Reduced $\chi^2_{\rm BB} / \mathrm{dof} \le 5.0$ (with $\mathrm{dof} = \max(1, N_{\rm bands} - 4)$)
  - Not strongly preferred by AGN power-law over pure BB: $\Delta \mathrm{BIC}_{\rm BB - AGN} = \mathrm{BIC}_{\rm BB} - \mathrm{BIC}_{\rm AGN} \le 6.0$.

### Estimator B: WISE + 2MASS Color-Space Anomaly Scorer (`src/color_anomaly.py`)
- **Feature Space (6D):** $\mathbf{c} = [J-H,\, H-K_s,\, K_s-W1,\, W1-W2,\, W2-W3,\, W3-W4]$.
- **Independent Calibration Sets (fetched from VizieR CfA, strictly disjoint from G-HAT target scoring):**
  1. **Normal Galaxies:** 2MRS (`J/ApJS/199/26/table3`) cross-matched to AllWISE (`II/328/allwise`), $N \ge 500$.
  2. **Known AGN:** Veron-Cetty & Veron 13th Ed. (`VII/258/vv10`) cross-matched to AllWISE + 2MASS, $N \ge 300$.
  3. **Known ULIRGs / LIRGs / Starbursts:** IRAS Revised Bright Galaxy Sample (`J/AJ/126/1607/table1`) + IRAS 1 Jy ULIRGs (`J/ApJS/143/315`) cross-matched to AllWISE + 2MASS, $N \ge 250$.
- **Metrics:**
  - Shrinkage-regularized robust Mahalanobis distances $D_{\rm norm}(\mathbf{c})$, $D_{\rm AGN}(\mathbf{c})$, $D_{\rm ULIRG}(\mathbf{c})$ (using `LedoitWolf` covariance on trimmed/Winsorized calibration samples).
  - `IsolationForest` (`n_estimators=200`, `random_state=42`) trained on the combined astrophysical locus (Normal + ULIRG + AGN).
- **Pass Criterion for Estimator B (Anomalous outside known astrophysical loci):**
  - Outside normal galaxy locus: $D_{\rm norm}(\mathbf{c}) > P_{99}(D_{\rm norm}^{\rm cal})$.
  - Outside BOTH known ULIRG and known AGN loci: $\min(D_{\rm ULIRG}(\mathbf{c}), D_{\rm AGN}(\mathbf{c})) > \tau_{\rm astro}$ (where $\tau_{\rm astro}$ is the 95th percentile of in-class distances on the calibration sets, capped at $\chi^2_{6, 0.95}$).
  - IsolationForest anomaly score below the 5th percentile of the combined astrophysical calibration set.
  - Not in the Stern et al. (2012) AGN wedge ($W1 - W2 \ge 0.8$ mag) unless $W2 - W3$ and $W3 - W4$ are consistent with a single-temperature $T_w \in [400, 600]\,{\rm K}$ blackbody ($| (W2-W3) - (W2-W3)_{\rm BB}(W1-W2) | < 0.6\,$mag).

### Estimator C: Gaia DR3 + SIMBAD/NED + Legacy Survey Blend/Star/Redshift Cross-Validator (`src/cross_validator.py`)
- **Explicit Veto Criteria (any triggered veto rejects the candidate as an astrophysical/instrumental contaminant):**
  1. **`VETO_GALACTIC_STAR_OR_ISM`:** Gaia DR3 source within $6''$ has significant parallax ($\varpi/\sigma_\varpi > 5$ and $\varpi > 0.2\,$mas) or proper motion ($\mu/\sigma_\mu > 5$ and $\mu > 2\,{\rm mas\,yr}^{-1}$) AND is the optical counterpart ($G < 18$), OR SIMBAD/NED primary object within $10''$ is Galactic (`*`, `Y*O`, `HII`, `PN`, `SNR`, `MolCld`, `ISM`, `Neb`, `C*`, `M*`, `V*`, `AGB*`, `pA*`, `Cl*`, `OH*`, `WR*`, `Be*`).
  2. **`VETO_BEAM_BLEND_OR_ARTIFACT`:** AllWISE `cc_flags` indicates contamination in W3 or W4 (`D`, `H`, `O`, `P` in positions 2 or 3), OR $\ge 2$ bright Gaia DR3 sources ($G < 18.5$) within $12''$ (the W4 beam FWHM) with flux ratio $> 0.1$, OR Legacy Survey DR10 cutout ($16.8''$ box) detects $\ge 2$ distinct bright optical peaks within $12''$ separated by $> 2.5''$ with secondary/primary peak ratio $> 0.25$.
  3. **`VETO_KNOWN_AGN`:** SIMBAD `otype`/`otypes` or NED `pretype` within $10''$ contains AGN/QSO/Seyfert/Blazar/LINER (`Sy1`, `Sy2`, `SyG`, `AGN`, `QSO`, `BLL`, `Bla`, `LIN`, `rG`, `Q?`), OR Gaia DR3 `in_qso_candidates = True` within $6''$.
  4. **`VETO_KNOWN_STARBURST_ULIRG`:** SIMBAD/NED identifies the object as a known starburst/ULIRG/LIRG/interacting/HII galaxy (`SBG`, `H2G`, `IG`, `PaG`, `ULIRG`, `LIRG`) AND Estimator A finds dust MBB ($\beta=1.8$) fits at least as well as pure BB ($\Delta \mathrm{BIC}_{\rm BB - MBB} > -2.0$).
  5. **`FLAG_HIGH_Z_KCORR` (diagnostic warning, not automatic veto unless paired with AGN/ULIRG):** Spectroscopic redshift $z > 0.05$ where rest-frame PAH/silicate bands shift substantially across WISE filters.

---

## 3. Pre-Unblinding Injection & Null Control Pass Gates
Before downloading or scoring ANY of the 50 G-HAT target galaxies, the pipeline MUST pass all of the following gates on synthetic injections and null controls:
1. **Synthetic Kardashev-Shell Injections ($N \ge 2,000$; specifically $N = 2,500$):**
   - Uniformly sample $\gamma \in [0.10, 0.90]$ and $T_w \in [100, 600]\,{\rm K}$ injected onto real normal-galaxy stellar SEDs with realistic AllWISE/2MASS noise.
   - **Pass Gate I1 (SED Recovery):** For high-$\gamma$ shells ($\gamma \ge 0.40$, $T_w \in [150, 450]\,{\rm K}$), Estimator A recovery $\ge 85\%$ and median $|\hat{\gamma}_{\rm BB} - \gamma_{\rm true}| \le 0.08$.
   - **Pass Gate I2 (Combined Pipeline Recovery):** For high-$\gamma$ shells ($\gamma \ge 0.40$, $T_w \in [150, 450]\,{\rm K}$) with clean mock Gaia/catalog metadata, combined (A + B + C) recovery $\ge 70\%$.
2. **Null Controls ($N \ge 2,000$; specifically $N = 3,000$):**
   - 800 known ULIRG/LIRG starbursts (real + bootstrap-perturbed),
   - 800 known AGN/QSOs (real + bootstrap-perturbed),
   - 1,000 scrambled-catalog nulls (random band/source permutation of 2MASS + AllWISE),
   - 400 synthetic foreground-star / beam-blend contaminants.
   - **Pass Gate N1 (Combined FPR):** Overall false-positive rate of the combined (A + B + C) pipeline across all 3,000 null controls $\le 5.0\%$.
   - **Pass Gate N2 (Per-Class FPR):** Combined FPR on known ULIRGs $\le 5.0\%$, on known AGN $\le 5.0\%$, on foreground-star/beam blends $\le 2.0\%$.

---

## 4. Reproducibility & Fresh-Clone Verification
- Fixed RNG seeds (`seed=42`) for all Monte Carlo injections, null scrambles, and IsolationForest training.
- Git commit of `FREEZE.md`, all `src/` modules, `tests/`, `ASSUMPTIONS.md`, and pre-unblinding control metrics BEFORE any unblinding script runs.
- Fresh-clone rerun in a clean directory verifying identical numerical output on cached target + calibration tables.

---

## 5. Pre-Unblinding Control-Driven Amendment (v2 — 2026-12-13T14:29:00Z, STRICTLY BLIND)
During pre-unblinding execution of the 2,500 synthetic Kardashev injections (zero G-HAT targets touched), initial v1 parameters revealed three quantifiable defects (each now covered by permanent `pytest` regression tests):
1. **Estimator A stellar-population floor:** Real 2MRS galaxies exhibit the $1.6\,\mu{\rm m}$ $H^-$ opacity bump and CO absorption bandheads, yielding median $\chi^2_{\rm red} = 5.92$ at a $5\%$ flux floor and falsely rejecting $62\%$ of genuine Kardashev injections despite median $|\hat{\gamma}_{\rm BB} - \gamma_{\rm true}| = 0.0255$. Updated systematic flux floor to `SIGMA_FLOOR = 0.08` ($8\%$) and `red_chi2_bb <= 8.0`.
2. **Estimator B heavy-tail cap & IsolationForest percentile:** Non-Gaussian heavy tails in 2MRS inflated uncapped `tau_norm` to $11.33$; capped `tau_norm <= sqrt(chi2_{6,0.99}) = 4.100` and set `iso_thresh` to the 10th percentile of the combined astrophysical locus.
3. **Estimator B Stern-wedge mixed-SED bug:** The v1 pure-BB $W2-W3(W1-W2)$ exception ignored host starlight in mixed starlight+BB Kardashev shells, falsely vetoing $52\%$ of genuine injections. Replaced with 6D AGN-locus separation (`d_agn > 5.0 and W2 - W3 > 1.5`).

**Pre-Unblinding Control Results (v2, all 7 gates PASSED):**
- Synthetic Kardashev injections ($N = 2,500$; $N_{\rm hi} = 988$ with $\gamma \ge 0.40, T_w \in [150, 450]\,{\rm K}$): Estimator A recovery = **93.62%**, median $|\hat{\gamma}_{\rm BB} - \gamma_{\rm true}|$ = **0.0255**, Estimator B recovery = **84.21%**, Combined (A+B+C) recovery = **79.15%**.
- Null controls ($N = 3,000$ out-of-sample): Combined (A+B+C) FPR = **0.067%** overall (**0.00%** on 800 ULIRGs, **0.00%** on 800 AGN, **0.20%** on 1,000 scrambled catalogs, **0.00%** on 400 foreground-star/beam blends).

---

## 6. Post-Unblinding R1 Referee Erratum (2026-12-13T15:06:00Z)
Sections 1–5 above are preserved verbatim from pre-unblinding commit `aa72323`. Following the independent `CLEAN_ROOM` referee audit (`REFEREE_R1.md`), three documentation clarifications and two targeted bug fixes are recorded here:
1. **Exact Frozen Token Lists (Minor #6):** In pre-unblinding commit `aa72323`, `src/cross_validator.py` froze `AGN_OTYPES = {"Sy1", "Sy2", "SyG", "AGN", "AG?", "QSO", "Q?", "BLL", "Bla", "Bz?", "LIN", "rG", "RG", "BZG", "BZQ", "Seyfert_1", "Seyfert_2", "Seyfert", "QSO_Candidate"}` and `STARBURST_OTYPES = {"SBG", "H2G", "IG", "PaG", "GrG", "EmG", "bCG", "ULIRG", "LIRG", "IRG", "StarburstG", "HIIG", "InteractingG"}` (slightly broader than the abbreviated summary in Section 2 above).
2. **All-Sky Calibration Overlap (Minor #2):** The calibration catalogs in Section 2 were independently fetched from all-sky public VizieR reference tables prior to unblinding; post-unblinding cross-matching within $15''$ shows 16/50 bright local G-HAT Table 6 galaxies naturally appear in those all-sky catalogs (14 in IRAS RBGS `ulirg_iras.csv`, 1 in `agn_vv10.csv`, 1 in `normal_2mrs.csv`; detailed in `GRIEF.md`).
3. **R1 Code Bug Fixes (Minor #3 & #5):** Added `np.isfinite(delta_bic_bb_mbb)` guard to `VETO_KNOWN_STARBURST_ULIRG` in `evaluate_vetoes()` (preventing missing-photometry `n_bands = 0` targets like Rank 24 `ESO 255-7` from triggering the starburst BIC veto; `pass_all_abc` unchanged at 2/50) and upgraded `query_simbad()` to `TOP 25` with parent-galaxy otype prioritization (`_select_best_simbad_row()`), verified by `pytest`.


