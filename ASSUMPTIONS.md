# ASSUMPTIONS.md — Implicit Assumptions, Mathematical/Numerical Proofs, and Concrete Counterexamples

Every implicit assumption underlying this 2MASS + AllWISE + Gaia DR3 + SIMBAD/NED + Legacy Survey waste-heat re-audit is listed below with an explicit proof or quantitative counterexample verified by `src/check_assumptions.py` (`results/assumption_checks.json`).

---

## A1. Mid-IR W3/W4 Excess Uniquely Traces a $100\text{--}600\,{\rm K}$ Blackbody Continuum (PAH / Silicate Degeneracy)
- **Status:** **COUNTEREXAMPLED (Refuted for single-band/unvetoed fits; mitigated by multi-band BB vs MBB+PAH + Estimator B/C)**
- **Concrete Counterexample (`check_assumptions.py`):**
  A starburst SED composed of a $3800\,{\rm K}$ stellar population plus a **cool** $T_d = 55\,{\rm K}$ modified blackbody ($\beta = 1.8$, optically thin dust) with zero warm ($>100\,{\rm K}$) blackbody component, plus a realistic $11.3\,\mu{\rm m}$ PAH emission complex boosting W3 by $1.8\,{\rm mag}$ ($\sim 5.2\times$), is misattributed by a pure blackbody fitter to a spurious $T_w = 131.4\,{\rm K}$ blackbody with $\hat{\gamma}_{\rm BB} = 0.1738$ and $\chi^2_{\rm red} = 0.000$ (exact degeneracy in 7 bands because W3+W4 are only 2 mid-IR points!).
  - If the PAH boost + warm HII dust reaches $\hat{\gamma}_{\rm BB} \ge 0.25$, Estimator A alone cannot distinguish it from a low-$T$ blackbody without far-IR photometry ($\lambda > 30\,\mu{\rm m}$, e.g., IRAS/Herschel/AKARI).
  - **Mitigation in pipeline:** Estimator B compares 6D colors against 394 real IRAS RBGS ULIRG/LIRGs; Estimator C vetoes confirmed starburst/HII/ULIRG galaxies when dust MBB ($\beta=1.8$) fits as well as pure BB ($\Delta\mathrm{BIC}_{\rm BB - MBB} > -2.0$).

---

## A2. 2MASS ($J, H, K_s$) and AllWISE ($W1\text{--}W4$) Measure the Same Astrophysical Source (Aperture Mismatch & W3/W4 Beam Confusion)
- **Status:** **COUNTEREXAMPLED (Two independent failure modes)**
- **Counterexample 2a — Aperture Mismatch (PSC vs XSC):**
  AllWISE's built-in `j_m_2mass, h_m_2mass, k_m_2mass` columns are 2MASS **Point Source Catalog** (small $\sim 2''$ PSF) magnitudes, whereas `w1mpro..w4mpro` use $6''\text{--}12''$ WISE PSFs. On extended nearby galaxies (e.g., M87 in IRSA `allwise_p3as_psd`: `j_m_2mass = 11.44` vs `w1mpro = 8.24`), this creates a $2\text{--}3\,{\rm mag}$ artificial drop in NIR flux. Injecting a $2.0\,{\rm mag}$ 2MASS aperture deficit onto a normal galaxy ($\gamma_{\rm true} = 0.020$) inflates $\hat{\gamma}_{\rm BB}$ by $5\times$ to $0.1009$ and blows up $\chi^2_{\rm red}$ to $97.32$ at the v2 $8\%$ flux error floor (`results/assumption_checks.json`; $213.62$ at the v1 $5\%$ floor).
  - **Fix & Regression Test:** Use matched elliptical-aperture photometry (`2MASS XSC` + `AllWISE w1gmag..w4gmag`) for extended galaxies (`test_regression_aperture_mismatch_uses_matched_extended_photometry`).
- **Counterexample 2b — $12''$ W4 Beam Confusion:**
  A normal galaxy ($\gamma_{\rm true} = 0.02$) blended within the $12''$ W4 FWHM with a background/foreground $220\,{\rm K}$ dusty source (e.g., Galactic AGB/YSO star or background starburst) yields $\hat{\gamma}_{\rm BB} = 0.3231$ and **falsely passes Estimator A** (`pass_estimator_a = True`).
  - **Mitigation:** Estimator C explicitly checks Gaia DR3 bright multiplicity within $12''$, AllWISE `cc_flags`, and Legacy Survey DR10 $64\times 64$ optical cutouts for secondary peaks $>2.5''$ away within the $12''$ beam.

---

## A3. Redshift K-Corrections Can Be Ignored When Estimating $\gamma$
- **Status:** **PROVEN for Pure Blackbody $\gamma$; COUNTEREXAMPLED for $T_w$ and PAH/Silicate Galaxies at $z > 0.05$**
- **Mathematical & Numerical Proof (Pure Blackbody Invariance):**
  Under cosmological redshift $z$, specific intensity transforms as $B_\nu(T_{\rm rest}) \to (1+z)^{-3} B_\nu(T_{\rm rest}/(1+z))$. Therefore, the bolometric ratio of two blackbodies is strictly invariant:
  $$\gamma(z) = \frac{\int_0^\infty F_\nu^{\rm BB}(T_w/(1+z))\,d\nu}{\int_0^\infty F_\nu^{\rm BB}(T_\star/(1+z))\,d\nu + \int_0^\infty F_\nu^{\rm BB}(T_w/(1+z))\,d\nu} = \gamma(0)$$
  while the apparent temperature shifts by $T_{\rm obs} = T_{\rm rest} / (1+z)$.
  - **Numerical verification (`check_assumptions.py`):** At $z = 0.20$ for $T_w \in \{180, 300, 450\}\,{\rm K}$ and $\gamma_{\rm true} = 0.5000$, Estimator A recovers $\hat{\gamma}_{\rm BB} = [0.5000, 0.5000, 0.5000]$ identically, and $T_{\rm obs}/T_{\rm rest} = [0.8333, 0.8333, 0.8333]$ (exact match to $1/1.2 = 0.8333$).
- **Counterexample (Non-Blackbody PAH Galaxies):**
  At $z \approx 0.05\text{--}0.50$, narrow rest-frame PAH features ($7.7\,\mu{\rm m}$, $11.3\,\mu{\rm m}$) and the $9.7\,\mu{\rm m}$ silicate trough shift into/out of the fixed W3 ($7.5\text{--}16.5\,\mu{\rm m}$) filter, breaking invariance. Estimator C therefore raises `FLAG_HIGH_Z_KCORR` for any target with spectroscopic $z > 0.05$.

---

## A4. A Type-III Kardashev Civilization Radiates as a Single-Temperature Blackbody
- **Status:** **COUNTEREXAMPLED (Sensitivity Blind Spot Disclosed)**
- **Concrete Counterexample (`check_assumptions.py`):**
  A log-uniform multi-temperature Dyson swarm ($T \in [120, 450]\,{\rm K}$, true total $\gamma = 0.60$) still recovers an accurate bolometric fraction ($\hat{\gamma}_{\rm BB} = 0.6069$, $T_{\rm eff} = 296.3\,{\rm K}$) and strongly beats the AGN power-law ($\Delta\mathrm{BIC}_{\rm BB - AGN} = -19.32$), **but** its broadened MIR continuum increases single-$T$ reduced $\chi^2_{\rm BB}$ to $9.399 > 8.0$, causing `pass_estimator_a = False`.
  - **Implication:** Our pipeline is optimized for narrow-temperature waste-heat shells (the G-HAT AGENT hypothesis); very broad multi-temperature civilizations ($>0.5\,$dex in $T$) would require checking `gamma_bb` and `delta_bic_bb_agn` without the strict single-$T$ $\chi^2_{\rm red} \le 8.0$ cut.

---

## A5. Monochromatic Vega Zero-Points Accurately Represent Wide-Bandpass WISE Fluxes
- **Status:** **QUANTITATIVELY BOUNDED (Up to $0.19\,{\rm mag}$ Color-Correction Bias in W3)**
- **Numerical Verification (`check_assumptions.py`):**
  Integrating $B_\nu(T)$ over a flat W3 bandpass ($7.5\text{--}16.5\,\mu{\rm m}$) vs monochromatic $\lambda_{\rm eff} = 11.561\,\mu{\rm m}$ gives:
  - At $T_w = 150\,{\rm K}$: $F_{\rm band}/F_{\rm mono} = 1.0122$ ($\Delta m = -0.0131\,{\rm mag}$).
  - At $T_w = 300\,{\rm K}$: $F_{\rm band}/F_{\rm mono} = 0.8405$ ($\Delta m = +0.1886\,{\rm mag}$).
  - This confirms Wright et al. (2010) Table 1 color-correction magnitudes and justifies our $8\%$ systematic flux error floor (`SIGMA_FLOOR = 0.08`) in Estimator A.

---

## A6. Astrophysical 6D Color Loci Are Multivariate Gaussian (Mahalanobis Assumption in Estimator B)
- **Status:** **COUNTEREXAMPLED on Real 2MRS Galaxies (Heavy Tails)**
- **Empirical Counterexample (`check_assumptions.py` on 1,154 real 2MRS galaxies):**
  - Theoretical $\sqrt{\chi^2_{6, 0.95}} = 3.548$, but empirical 95th percentile of $D_{\rm norm}$ is $5.538$ ($11.18\%$ exceed $3.548$ instead of $5\%$).
  - Theoretical $\sqrt{\chi^2_{6, 0.99}} = 4.100$, but empirical 99th percentile is $12.463$ ($8.67\%$ exceed $4.100$ instead of $1\%$).
  - **Fix:** Cap Mahalanobis thresholds at theoretical $\sqrt{\chi^2_6}$ quantiles so heavy-tailed catalog outliers cannot blow up $\tau_{\rm norm}$, AND require joint confirmation from non-parametric `IsolationForest`.

---

## A7. Gaia DR3 Completeness Rules Out All Foreground Galactic Contaminants
- **Status:** **COUNTEREXAMPLED in the Dust-Obscured Galactic Plane ($|b| < 10^\circ$)**
- **Physical Counterexample:**
  An embedded Galactic YSO or compact HII region behind $A_V = 15\text{--}25\,{\rm mag}$ of extinction has optical $G > 21$ (invisible to Gaia DR3) while shining brightly in WISE W3/W4 ($W3 \sim 4\text{--}8\,{\rm mag}$) with $T \sim 150\text{--}300\,{\rm K}$ — mimicking a high-$\gamma$ galaxy!
  - **Mitigation:** Estimator C never relies on Gaia DR3 alone; it cross-matches SIMBAD and NED for Galactic ISM/HII/YSO/PN/SNR classifications and flags low Galactic latitude ($|b| < 10^\circ$).

---

## A8. Galaxy Starlight Across $J, H, K_s, W1, W2$ Is Well-Approximated by a Single Blackbody $B_\nu(T_\star)$
- **Status:** **COUNTEREXAMPLED at 5% Floor; QUANTITATIVELY BOUNDED at 8% Floor**
- **Empirical Test (`check_assumptions.py` on 200 real 2MRS galaxies):**
  Because real stellar populations exhibit the $1.6\,\mu{\rm m}$ $H^-$ opacity bump and $2.3/4.6\,\mu{\rm m}$ CO absorption bandheads, a single $B_\nu(T_\star)$ has median $\chi^2_{\rm red} = 5.919$ at a $5\%$ flux error floor (which originally caused $62\%$ false rejections of synthetic Kardashev injections!).
  - Raising the systematic floor to `SIGMA_FLOOR = 0.08` ($8\%$) yields median $\chi^2_{\rm red} = 3.631$ ($P_{90} = 5.794$) and median $\hat{\gamma}_{\rm BB} = 0.0027$ ($P_{95} = 0.1497$) on real normal galaxies, cleanly separating normal starlight from $\gamma \ge 0.25$ waste heat.
