# REFEREE_R1.md — Independent CLEAN_ROOM Referee Report

**Audited Repository:** `rpinho/dyson-100pc-gaia-allwise-2026`  
**Audited Commit:** `69ac266` (pre-unblinding freeze commit: `8f9cc85`)  
**Audit Date (UTC):** 2026-12-13  
**VERDICT: REVISE**

---

## Executive Summary

The pipeline demonstrates strong blinding hygiene (`git diff 8f9cc85..8e41294` confirms zero post-freeze edits to `src/model_a.py`, `src/model_b.py`, `src/physics.py`, or Model C thresholds), exact reproducibility of both the 5,500-star pre-unblinding control swarm (`results/swarm_controls.json`) and the real-data candidate counts (`results/unblinded_summary.json`: 44,080 FGK MS stars, A=150, B=19, AB=18, C1+C2=1 = Gaia DR3 `4045698423617983488` / `HD 319139` / V4046 Sgr, 0 unvetoed survivors), and candid self-critique in `ASSUMPTIONS.md` and `GRIEF.md`.

However, **one FATAL statistical error** invalidates the headline occurrence upper limit ($f_{\text{Dyson}} < 6.8 \times 10^{-5}$ for $\gamma \ge 0.005$, $T_{\text{shell}} \in [150, 600]$ K), overstating the constraint by **2.22x to 3.77x**. In addition, four **MINOR** reproducibility and data-hygiene defects must be resolved before acceptance.

---

## Verification of Headline Numbers & Reproducibility

| Check | Reported (`STATUS.md` / JSON) | Referee Independent Rerun | Status |
|---|---|---|---|
| Bare `.venv/bin/pytest -v` | `6 / 6 passed` (`STATUS.md:47`) | **ERROR** (`ModuleNotFoundError: No module named 'src'`) | **FAIL (MINOR #1)** |
| `.venv/bin/python -m pytest -v` | `6 / 6 passed` | `6 passed in 0.95s` | PASS |
| `swarm_controls.json` (seed `20261213`, $N=5,500$ + 200 disks) | All 8 gates PASS | Byte-for-byte identical (`sw == sw_orig: True`) | PASS |
| Raw / unique / FGK MS counts | 45,377 / 45,377 / 44,080 | 45,377 / 45,377 / 44,080 | PASS |
| W3 / W4 detected (MS) | 44,050 / 29,734 | 44,050 / 29,734 | PASS |
| Model A / B / Joint AB | 150 / 19 / 18 | 150 / 19 / 18 (18 unchanged under `force_polish_all=True`) | PASS |
| AB & C1 / AB & C2 / AB & C1 & C2 | 13 / 1 / 1 (`HD 319139` / V4046 Sgr) | 13 / 1 / 1 (`4045698423617983488`) | PASS |
| Final unvetoed survivors | 0 | 0 | PASS |
| **95% Poisson UL $f_{\text{Dyson}}$** | **$< 6.8 \times 10^{-5}$** ($\gamma \ge 0.005, T \in [150, 600]$ K) | **$< 1.51 \times 10^{-4}$** ($\gamma \ge 0.01$); **$< 1.62\text{–}2.56 \times 10^{-4}$** ($\gamma = 0.005$) | **FAIL (FATAL #1)** |

---

## FATAL Issues (Must Fix Before Acceptance)

### FATAL #1 — Uncorrected Denominator & Unvalidated Boundary Completeness Overstate the 95% Upper Limit by 2.22x–3.77x
- **Locations:** `STATUS.md:5-6`, `GRIEF.md:3`, `src/swarm_sim.py:154-155`, `src/run_unblind.py:97-121`.
- **Finding (Part A — Vetoed Stars Included in Denominator):**
  The headline 95% Poisson upper limit $f_{\text{Dyson}} < 6.8 \times 10^{-5}$ is computed as $-\ln(0.05) / 44{,}080 = 6.796 \times 10^{-5}$, treating all 44,080 FGK main-sequence stars as searchable. However, running Model C1, Model C2, and Model C3 (embedded IRSA PSF/blend columns already present in `data/gaia_100pc_fgk_raw.csv`) across the full 44,080-star MS sample reveals massive catalog-level attrition:

  | Cut Level | Remaining Stars ($N$) | Fraction of 44,080 | Unadjusted 95% UL ($2.99573/N$) |
  |---|---:|---:|---:|
  | Total FGK MS (claimed denominator) | 44,080 | 100.00% | $6.80 \times 10^{-5}$ |
  | `w3_detected` | 44,050 | 99.93% | $6.80 \times 10^{-5}$ |
  | Model C1 pass (astrometric) | 28,146 | 63.85% | $1.06 \times 10^{-4}$ |
  | Model C2 pass (photometric/artifact) | 28,997 | 65.78% | $1.03 \times 10^{-4}$ |
  | **Model C1 & C2 pass** | **20,036** | **45.45%** | **$1.50 \times 10^{-4}$** |
  | **Model C1 & C2 & IRSA C3 pass** | **19,849** | **45.03%** | **$1.51 \times 10^{-4}$** |
  | C1 & C2 & IRSA & $\chi^2_{\text{red}, H_1} \le 5.0$ | 19,055 | 43.23% | $1.57 \times 10^{-4}$ |
  | C1 & C2 & IRSA & $|b| \ge 10^\circ$ | 17,480 | 39.66% | $1.71 \times 10^{-4}$ |
  | C1 & C2 & IRSA & unsaturated ($W1 \ge 8, W2 \ge 7$) | 12,855 | 29.16% | $2.33 \times 10^{-4}$ |

  Individual veto failure counts across the 44,080 stars: `c1_ruwe_pass` fails 11,317 (25.67%), `c2_cc_pass` fails 10,631 (24.12%), `c1_aen_pass` fails 6,305 (14.30%), `c1_ipd_pass` fails 4,560 (10.34%), `c1_nss_pass` fails 4,068 (9.23%), `c1_dup_pass` fails 3,957 (8.98%), `c2_ext_pass` fails 3,611 (8.19%), `c2_cstar_pass` fails 2,977 (6.75%), `c2_unique_pass` fails 1,742 (3.95%), `irsa nb > 1` fails 1,704 (3.87%), `irsa na > 0` fails 1,393 (3.16%), `irsa w3rchi2 > 5` fails 136 (0.31%), `w3_detected` fails 30 (0.07%), `irsa w3snr < 3` fails 25 (0.06%).

  **Any star that fails C1, C2, or IRSA C3 is unconditionally rejected even if it hosts a 100% genuine partial Dyson sphere.** Including those 24,231 unsearchable stars in the Poisson denominator artificially tightens the 95% upper limit by **2.22x**.

- **Finding (Part B — Unvalidated $\gamma = 0.005$ and $T_{\text{shell}} = 500\text{–}600$ K Boundary):**
  `STATUS.md:5` claims the bound applies to $\gamma \ge 0.005$ and $T_{\text{shell}} \in [150, 600]$ K, yet `src/swarm_sim.py:154-155` only injected $\gamma \in [0.01, 0.50]$ and $T_{\text{shell}} \in [150, 500]$ K onto idealized Planck stars. Injecting partial Dyson shells directly onto **$N = 300$ real C1+C2+IRSA-clean stars** drawn from `data/gaia_100pc_fgk_raw.csv` yields:

  | True $\gamma$ | True $T_{\text{shell}}$ (K) | Model A | Model B | Joint A & B | $N_{\text{eff}} = 19{,}849 \times \epsilon_{AB}$ | True 95% Poisson UL |
  |---:|---:|---:|---:|---:|---:|---:|
  | **0.005** | 150 | 99.7% | 80.7% | **80.3%** | 15,945 | **$1.88 \times 10^{-4}$** |
  | **0.005** | 200 | 100.0% | 85.0% | **85.0%** | 16,872 | **$1.78 \times 10^{-4}$** |
  | **0.005** | 300 | 100.0% | 93.0% | **93.0%** | 18,460 | **$1.62 \times 10^{-4}$** |
  | **0.005** | 500 | 99.7% | 68.0% | **68.0%** | 13,497 | **$2.22 \times 10^{-4}$** |
  | **0.005** | 600 | 99.7% | 59.0% | **59.0%** | 11,711 | **$2.56 \times 10^{-4}$** |
  | **0.010** | 150–600 | 100.0% | 99.3–100.0% | **99.3–100.0%** | 19,717–19,849 | **$1.51\text{–}1.52 \times 10^{-4}$** |
  | **0.020–0.100** | 150–600 | 100.0% | 99.3–100.0% | **99.3–100.0%** | 19,717–19,849 | **$1.51\text{–}1.52 \times 10^{-4}$** |

  Because Model B's hard threshold $\hat{\gamma} \ge 0.005$ sits directly on the $\gamma = 0.005$ boundary, real-star completeness drops to 59.0%–93.0% at $\gamma = 0.005$ (up to **3.77x weaker** than $6.8 \times 10^{-5}$).

- **Required Fix:**
  1. Compute and log $N_{\text{clean, C1+C2}}$ (20,036) and $N_{\text{clean, C1+C2+IRSA}}$ (19,849) plus a real-star injection completeness table $\epsilon(\gamma, T_{\text{shell}})$ across $\gamma \in [0.005, 0.10]$ and $T_{\text{shell}} \in [150, 600]$ K in `src/run_unblind.py` / `results/unblinded_summary.json`.
  2. Replace the invalid $6.8 \times 10^{-5}$ headline in `STATUS.md` and `GRIEF.md` with the completeness-corrected 95% Poisson upper limit: **$f_{\text{Dyson}} < 1.51\text{–}1.52 \times 10^{-4}$** for $\gamma \ge 0.01, T_{\text{shell}} \in [150, 600]$ K (and **$1.62\text{–}2.56 \times 10^{-4}$** at $\gamma = 0.005$), explicitly noting the additional 15.7% 2MASS high-PM attrition and 20.15% bright-star ($G < 8$) $\chi^2_{\text{red}} > 5$ loss.

---

## MINOR Issues (Fix Recommended in Same Revision)

### MINOR #1 — Bare `pytest` Fails Collection (`ModuleNotFoundError: No module named 'src'`)
- **Location:** Repo root (no `pyproject.toml` / `pytest.ini` / `conftest.py`); `STATUS.md:47`.
- **Receipt:** Running `.venv/bin/pytest -v` exits with code 2 (`tests/test_pipeline.py:9: ModuleNotFoundError: No module named 'src'`), whereas `.venv/bin/python -m pytest -v` passes 6/6.
- **Fix:** Add `pyproject.toml` or `pytest.ini` with `pythonpath = ["."]` and verify bare `.venv/bin/pytest -v` passes.

### MINOR #2 — Hardcoded `tm_ph_qual = "AAA"` Silently Disables the Frozen 2MASS Quality Gate
- **Location:** `src/fetch_data.py:137-141`, `src/model_c.py:74-75`.
- **Receipt:** Because `allwise_p3as_psd` does not carry 2MASS `ph_qual`, `fetch_data.py` sets `tm_ph_qual = "AAA"` for every row with non-null `j_m`, `h_m`, `ks_m`, causing `c2_tmass_pass` to fail **0 / 44,080 (0.00%)** stars. In the real catalog, **41** FGK MS stars have `ks_msigcom = NaN` (74 have at least one $J/H/K_s$ error `NaN`), **84** have `ks_msigcom > 0.10` mag, and **76** have `ks_msigcom > 0.20` mag — yet all pass as `"AAA"`.
- **Fix:** Require finite `ks_msigcom` (e.g., `<= 0.10` mag, matching 2MASS `A`/`B` SNR $\ge 7\text{–}10$) when `tm_ph_qual` is unavailable from IRSA, disclose the substitution, and add a pytest regression test.

### MINOR #3 — Undocumented `na > 0` Veto in Model C3 & Fail-Open SIMBAD Error Handling
- **Location:** `src/model_c.py:168-169`, `src/model_c.py:237`; `FREEZE.md:140`.
- **Receipt:** `FREEZE.md:140` specifies IRSA C3 vetoes on `nb > 1`, `w3rchi2 > 5.0`, and `w3snr < 3.0`, but `src/model_c.py:168-169` also vetoes `na > 0` (active deblending; affects 1,393/44,080 stars overall, 0/1 of the C1+C2 survivors since V4046 Sgr has `na = 0`). Additionally, `src/model_c.py:237` sets `simbad_pass = True` if the SIMBAD TAP HTTP request raises an exception (failing open rather than flagging/failing closed).
- **Fix:** Document `na > 0` as part of C3 (and include it in $N_{\text{clean}}$), and fail closed (or raise) on SIMBAD TAP network errors.

### MINOR #4 — Temperature-Independent `phot_corr` Inflates $\chi^2_{\text{red}}$ at F and Late-K Spectral Edges
- **Location:** `src/model_b.py:50-101`.
- **Receipt:** Calibrating a single scalar `phot_corr` vector across all FGK stars (`0.45 <= (BP-RP)_0 <= 1.85`) yields well-calibrated G/early-K fits (median $\chi^2_{\text{red}, H_0} = 0.68$ and $0.93$, $< 0.7\%$ with $\chi^2_{\text{red}, H_1} > 5$), but degrades at the edges: F stars (`0.45–0.75`) have median $\chi^2_{\text{red}, H_0} = 1.93$ (**10.71%** with $\chi^2_{\text{red}, H_1} > 5.0$) and late-K stars (`1.45–1.85`) have median $\chi^2_{\text{red}, H_0} = 2.25$ (**10.03%** with $\chi^2_{\text{red}, H_1} > 5.0$), alongside bright stars ($G < 8.0$, **20.15%** with $\chi^2_{\text{red}, H_1} > 5.0$).
- **Fix:** Disclose this spectral-edge $\chi^2_{\text{red}}$ inflation in `GRIEF.md` (and note that it is automatically captured by the real-star injection completeness curve required in FATAL #1).

---

## Summary Decision

**VERDICT: REVISE** — The null detection (0 unvetoed survivors, with V4046 Sgr cleanly recovered and vetoed) and blinding discipline are solid, but the headline $f_{\text{Dyson}} < 6.8 \times 10^{-5}$ upper limit is mathematically invalid due to the 55% unvetoed-denominator error and unvalidated $\gamma = 0.005$ / $T = 500\text{–}600$ K completeness (**FATAL #1**). Fixing FATAL #1 and MINOR #1–#4 will clear the path to `ACCEPT` on R2.
