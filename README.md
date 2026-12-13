# G-HAT Waste-Heat Audit (2026): Blind Re-Audit of the 50 Highest-$\gamma$ Galaxies

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25158971.svg)](https://doi.org/10.5281/zenodo.25158971)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC_BY_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)
[![Code License: MIT](https://img.shields.io/badge/Code_License-MIT-blue.svg)](LICENSE)

An independent, pre-registered, strictly blind re-audit of the **50 highest-$\gamma$ mid-infrared-excess galaxies** from the Glimpsing Heat from Alien Technologies (G-HAT) survey (Griffith et al. 2015, *ApJS* 217, 25, Table 6; `arXiv:1504.03418`), using 2MASS + AllWISE 7-band SED modeling, non-parametric 6D color-space outlier scoring against public galaxy/AGN/ULIRG catalogs, and multi-catalog cross-matching (Gaia DR3, SIMBAD, NED, Legacy Surveys DR10, IRAS, AKARI, NVSS).

---

## Key Result

- **0 / 50 credible Type-III Kardashev waste-heat anomalies.**
- **2 / 50** targets survived the pre-registered frozen 3-estimator `(A + B + C)` pipeline upon unblinding (`Arp 220` and `2MASX J05432362+5400439`), and **both are confirmed astrophysical false positives**:
  1. **`Arp 220` (G-HAT Rank 3):** Prototypical local ULIRG starburst merger ($L_{\rm IR} \approx 1.4 \times 10^{12}\,L_\odot$). Slipped past Estimator C because SIMBAD nearest-neighbor matching resolved an embedded Chandra X-ray point source (`[CMS2002] X-4`, `otype = "X"`) closer to the WISE centroid than the parent galaxy (fixed in R1 with a permanent regression test; frozen unblinding snapshot retained untouched for auditability).
  2. **`2MASX J05432362+5400439` (G-HAT Rank 41, `IRAS F05393+5359`, $z = 0.0270$):** Refuted by public far-IR and radio catalogs — IRAS ($F_{60} = 2.01\,{\rm Jy}$, $F_{100} = 2.90\,{\rm Jy}$), AKARI-FIS ($S_{90} = 1.94\,{\rm Jy}$, $S_{140} = 2.57\,{\rm Jy}$), and NVSS ($S_{1.4\,{\rm GHz}} = 6.9\,{\rm mJy}$) — as an ordinary cold-dust star-forming LIRG ($T_{\rm dust} \approx 35\,{\rm K}$, $L_{\rm IR} \approx 1.0 \times 10^{11}\,L_\odot$, $q_{\rm IR} \approx 2.48$). A $174\,{\rm K}$ blackbody peaks at $17\,\mu{\rm m}$ and falls by $>100\times$ by $140\,\mu{\rm m}$; instead, the flux rises monotonically into the far-IR.
- Even with Estimator C (catalog vetoes) completely disabled, **0 / 9** photometry-only `(A + B)` survivors are unexplained astrophysical anomalies (all 9 are known ULIRGs, LIRGs, or Seyfert 2 / LINER AGN; see [`GRIEF.md`](GRIEF.md)).

---

## Pre-Unblinding Validation & Blinding Integrity

All thresholds, priors, and pass gates were frozen in [`FREEZE.md`](FREEZE.md) **before** downloading or inspecting `arXiv:1504.03418` (Griffith et al. 2015 Table 6). While strictly blind, the pipeline passed all 7 pre-registered validation gates (`results/controls_summary.json`):

| Validation Metric | Result | Pre-Registered Gate |
|---|---|---|
| High-$\gamma$ synthetic injection recovery ($\gamma \in [0.40, 0.90]$, $T_w \in [150, 450]\,{\rm K}$, $N=988$) — Estimator A | **93.62%** | $\ge 85\%$ |
| High-$\gamma$ median $|\hat{\gamma}_{\rm BB} - \gamma_{\rm true}|$ | **0.0255** | $\le 0.08$ |
| High-$\gamma$ combined `(A + B + C)` recovery | **79.15%** | $\ge 70\%$ |
| Overall null-control FPR ($N = 3,000$: 800 ULIRGs, 800 AGN, 1,000 scrambled, 400 blends) | **0.067%** | $\le 5\%$ |
| Per-class null FPR (ULIRG / AGN / Scrambled / Blend) | **0.00% / 0.00% / 0.20% / 0.00%** | $\le 5\%$ ($\le 2\%$ blend) |

---

## Verification & AI-Assistance Disclosure

- **AI-Assistance Disclosure:** Directed by Ricardo Pinho; analysis and independent blind `CLEAN_ROOM` refereeing performed by AI agents; numbers reproduced bit-for-bit from a fresh clone. **Not externally peer-reviewed.**
- **Referee Audit Trail:**
  - Round 1 ([`REFEREE_R1.md`](REFEREE_R1.md)): 0 FATAL, 7 MINOR items identified (photometry-mode disclosure, 16/50 all-sky catalog overlap disclosure, SIMBAD sub-source shadowing fix + regression test, synthetic Estimator C caveat, `np.isfinite()` missing-photometry guard + regression test, doc alignment, `pyproject.toml` ergonomics).
  - Round 2 ([`REFEREE_R2.md`](REFEREE_R2.md)): **VERDICT: ACCEPT** (0 FATAL, 0 open MINOR). Verified 12/12 `pytest` tests and bit-for-bit SHA-256 reproduction from a fresh clone.

---

## Repository Structure

| Path | Description |
|---|---|
| [`FREEZE.md`](FREEZE.md) | Pre-registered protocol (Sections 1–5 frozen pre-unblinding; Section 6 post-unblinding errata) |
| [`ASSUMPTIONS.md`](ASSUMPTIONS.md) | Explicit physical & statistical assumptions (A1–A8) with executable counterexamples |
| [`GRIEF.md`](GRIEF.md) | Harsh post-unblinding audit of both frozen survivors, all 9 `(A+B)` targets, and pipeline failure modes |
| [`REFEREE_R1.md`](REFEREE_R1.md), [`REFEREE_R2.md`](REFEREE_R2.md) | Independent blind `CLEAN_ROOM` referee reports (R1 minor revision → R2 `ACCEPT`) |
| [`LAUNCH_FACTS.md`](LAUNCH_FACTS.md) | Exact verified numbers, SHA-256 receipts, and claim boundaries |
| `src/` | Pipeline code: `sed_fitter.py`, `color_anomaly.py`, `cross_validator.py`, `fetch_calibration.py`, `run_controls.py`, `unblind_ghat50.py`, `check_assumptions.py` |
| `tests/test_pipeline.py` | 12 unit & regression tests (including R1 SIMBAD shadowing and non-finite $\Delta{\rm BIC}$ tests) |
| `data/calibration/` | Public VizieR CfA + IRSA AllWISE reference catalogs (`normal_2mrs.csv`, `agn_vv10.csv`, `ulirg_iras.csv`) |
| `results/` | Frozen target snapshot (`ghat50_fetched_catalog.csv`), unblinded scores (`ghat50_unblinded_results.csv`, `ghat50_summary.json`), synthetic controls (`controls_*.{csv,json}`), and assumption checks (`assumption_checks.json`) |

---

## Reproducing Bit-for-Bit from a Fresh Clone

Requires Python $\ge 3.11$ with `numpy`, `scipy`, `pandas`, `scikit-learn`, `requests`, and `pytest`.

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy pandas scikit-learn requests pytest

# 1. Run all 12 unit & regression tests
pytest -v

# 2. Reproduce unblinded G-HAT 50 scoring & assumption checks offline (bit-for-bit exact)
python -c "from src.unblind_ghat50 import score_ghat50; score_ghat50()"
python -m src.check_assumptions

# 3. Verify SHA-256 checksums
shasum -a 256 results/ghat50_unblinded_results.csv results/ghat50_summary.json results/assumption_checks.json
```

Expected SHA-256 prefixes (verified in [`REFEREE_R2.md`](REFEREE_R2.md)):
- `results/ghat50_unblinded_results.csv`: `39df86a35be5...`
- `results/ghat50_summary.json`: `6c412b8985f4...`
- `results/assumption_checks.json`: `14cb72ffe221...`

---

## Credits & Data Sources

- **Target sample:** Griffith, R. L., Wright, J. T., Maldonado, J., Povich, M. S., Sigurdsson, S., & Mullan, B. (2015), *The $\hat{G}$ Infrared Search for Extraterrestrial Civilizations with Large Energy Supplies. III. The Reddest Extended Sources in WISE*, ApJS 217, 25 (`arXiv:1504.03418`, Table 6).
- **Public catalogs:** 2MASS PSC/XSC, IRSA AllWISE, 2MRS (Huchra et al. 2012), Véron-Cetty & Véron (2010, VV10), IRAS RBGS (Sanders et al. 2003), IRAS Faint Source Catalog (`II/156A`), AKARI-FIS (`II/298`), AKARI-IRC (`II/297`), NVSS (`VIII/65`), Gaia DR3, SIMBAD, NED, and Legacy Surveys DR10.

## Citation

If you use this audit, code, or reproduced results, please cite the archived Zenodo release:

> Pinho, R. (2026). *G-HAT Waste-Heat Audit (2026): Blind Re-Audit of the 50 Highest-Gamma Galaxies* (Version 0.2.0) [Dataset]. Zenodo. https://doi.org/10.5281/zenodo.25158971 (Concept DOI: https://doi.org/10.5281/zenodo.25158970)

## License

Data, documentation, and results are licensed under [CC-BY-4.0](https://creativecommons.org/licenses/by/4.0/). Source code (`src/`, `tests/`) is licensed under the [MIT License](LICENSE).
