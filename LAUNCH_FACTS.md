# LAUNCH_FACTS.md — Verified Numbers & Claim Boundaries

**Repository:** `https://github.com/rpinho/ghat-waste-heat-audit-2026`  
**Zenodo DOI (Version 0.2.0):** `https://doi.org/10.5281/zenodo.25158971` (Concept DOI: `https://doi.org/10.5281/zenodo.25158970`)  
**Author / Director:** Ricardo Pinho (ORCID: `0009-0006-2744-2599`)  
**Verification Status:** Blind `CLEAN_ROOM` Referee R2 **`VERDICT: ACCEPT`** (0 FATAL, 0 open MINOR). **Not externally peer-reviewed.**  
**AI-Assistance Disclosure:** Directed by Ricardo Pinho; analysis and independent blind `CLEAN_ROOM` refereeing performed by AI agents; numbers reproduced bit-for-bit from a fresh clone. Not externally peer-reviewed.

---

## Verified Headline Numbers

- **Target catalog:** 50 highest-$\gamma$ galaxies from Griffith et al. (2015, ApJS 217, 25, Table 6; `arXiv:1504.03418`).
- **7-band 2MASS + AllWISE photometry coverage:** **45 / 50** (38 extended matched apertures, 7 profile); **5 / 50** missing 7-band photometry (all 5 are known interacting mergers or AGN candidates vetoed by Estimator C).
- **Pre-unblinding blind validation (`results/controls_summary.json`, all 7/7 gates PASSED):**
  - Calibration catalogs: 1,154 normal galaxies (2MRS), 883 known AGN (VV10), 394 known ULIRGs/LIRGs (IRAS RBGS).
  - High-$\gamma$ synthetic Kardashev injections ($\gamma \in [0.40, 0.90]$, $T_w \in [150, 450]\,{\rm K}$, $N = 988$): Estimator A recovery **93.62%**, Estimator B **84.21%**, Combined `(A + B + C)` **79.15%**, median $|\hat{\gamma}_{\rm BB} - \gamma_{\rm true}| = 0.0255$.
  - Out-of-sample null controls ($N = 3,000$): Combined `(A + B + C)` overall FPR **0.067%** (ULIRG 0.00%, AGN 0.00%, Scrambled 0.20%, Blend/FG-star 0.00%).
- **Unblinded G-HAT 50 scores (`results/ghat50_summary.json`):**
  - Median Griffith et al. (2015) $\gamma$: **0.54**; median re-audit $\hat{\gamma}_{\rm BB}$: **0.6964**; median $T_{\rm waste}$: **165.7 K**.
  - Estimator A pass: **16 / 50**
  - Estimator B pass: **28 / 50**
  - Photometry-only `(A + B)` pass: **9 / 50**
  - Estimator C clean: **7 / 50** (43 / 50 vetoed: 35 known AGN, 24 beam blends/artifacts, 9 Galactic stars/ISM, 6 known starbursts/ULIRGs; categories overlap)
  - Frozen `(A + B + C)` survivors: **2 / 50** (`Arp 220` and `2MASX J05432362+5400439`)
  - **Credible Type-III Kardashev anomalies after far-IR + literature verification:** **0 / 50**
- **Disposition of the 2 frozen survivors (`GRIEF.md`):**
  - **`Arp 220` (Rank 3):** Prototypical local ULIRG merger ($L_{\rm IR} \approx 1.4 \times 10^{12}\,L_\odot$). Slipped past frozen Estimator C due to SIMBAD nearest-neighbor sub-source shadowing (`[CMS2002] X-4`); fixed in R1 (`SELECT TOP 25` + parent-galaxy otype prioritization + regression test).
  - **`2MASX J05432362+5400439` (Rank 41, `IRAS F05393+5359`, $z = 0.0270$):** Confirmed cold-dust LIRG ($T_{\rm dust} \approx 35\,{\rm K}$, $L_{\rm IR} \approx 1.0 \times 10^{11}\,L_\odot$, $q_{\rm IR} \approx 2.48$) via IRAS ($F_{60} = 2.01\,{\rm Jy}$, $F_{100} = 2.90\,{\rm Jy}$), AKARI-FIS ($S_{90} = 1.94\,{\rm Jy}$, $S_{140} = 2.57\,{\rm Jy}$), and NVSS ($S_{1.4\,{\rm GHz}} = 6.9\,{\rm mJy}$).

---

## Bit-for-Bit Reproducibility Receipts (`REFEREE_R2.md`)

- `pytest -v`: **12 passed**
- `results/ghat50_unblinded_results.csv`: SHA-256 prefix `39df86a35be5`
- `results/ghat50_summary.json`: SHA-256 prefix `6c412b8985f4`
- `results/assumption_checks.json`: SHA-256 prefix `14cb72ffe221`

---

## Explicit Claim Boundaries (Do Not Overstate)

- This audit tests only **single-temperature mid-infrared blackbody waste heat ($T_w \in [120, 600]\,{\rm K}$, $\gamma \ge 0.25$)** in the 50 highest-$\gamma$ G-HAT Table 6 galaxies.
- It does **not** rule out low-$\gamma$ civilizations ($\gamma < 0.25$), cold waste heat ($T_w < 100\,{\rm K}$), broad multi-temperature Dyson swarms (which fail single-BB $\chi^2_\nu \le 8.0$, see `ASSUMPTIONS.md` A4), or galaxies outside Griffith et al. (2015) Table 6.
- Known pipeline caveats explicitly documented in `GRIEF.md` Sections 7–9 (Estimator B `profile` vs `extended_matched` calibration mode mismatch, 16/50 all-sky calibration–target overlap, and deterministic-flag Estimator C synthetic checks) are conservative with respect to the 0/50 null result.
