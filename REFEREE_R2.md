# REFEREE_R2.md — Independent CLEAN_ROOM Referee Re-Audit (R2)

**Audited Repository:** `rpinho/dyson-100pc-gaia-allwise-2026`  
**Audited Commit:** `7df3190` (prior R1 commit: `69ac266`; pre-unblinding freeze commit: `8f9cc85`)  
**Audit Date (UTC):** 2026-12-13  
**VERDICT: ACCEPT**

---

## R1-to-R2 Closure Checklist

| R1 Item | Requirement | R2 Verification Receipt (`7df3190`) | Status |
|---|---|---|---|
| **FATAL #1** | Replace invalid $N=44{,}080$ denominator ($6.8\times 10^{-5}$) with searchable $N_{\text{clean, C1+C2+IRSA}}$ and real-star injection completeness $\epsilon_{AB}(\gamma, T_{\text{shell}})$ across $\gamma \in [0.005, 0.10], T \in [150, 600]$ K | `src/run_unblind.py:32-136,172-271` computes $N_{\text{clean}} = 19{,}804$ (after C1, C2 with `ks_msigcom <= 0.10`, and vectorized IRSA C3) and runs 8,000 real-star injections (400 clean stars $\times$ 20 $(\gamma, T_{\text{shell}})$ cells), handling W4 upper limits via photospheric W4 replacement. `STATUS.md:5-8,44-56` and `GRIEF.md:3,7-9` now report exact completeness-corrected 95% Poisson ULs: **$f_{\text{Dyson}} < 1.51\text{–}1.54 \times 10^{-4}$** ($\gamma \ge 0.01, T \in [150, 600]$ K; $\epsilon_{AB} = 98.50\text{–}100.00\%$, $N_{\text{eff}} = 19{,}506.9\text{–}19{,}804.0$) and **$2.95\text{–}4.69 \times 10^{-4}$** at $\gamma = 0.005$ ($\epsilon_{AB} = 32.25\text{–}51.25\%$, $N_{\text{eff}} = 6{,}386.8\text{–}10{,}149.5$). Covered by regression test `test_poisson_ul95_denominator_and_completeness_enforcement`. | **CLOSED** |
| **MINOR #1** | Fix bare `pytest -v` (`ModuleNotFoundError: No module named 'src'`) | `pyproject.toml` added (`pythonpath = ["."]`, `testpaths = ["tests"]`). Bare `.venv/bin/pytest -v` now passes **9 / 9 in 1.29s**. | **CLOSED** |
| **MINOR #2** | Remove silent `tm_ph_qual = "AAA"` fabrication; enforce actual 2MASS $K_s$ uncertainty | `src/fetch_data.py:136-149` derives `tm_ph_qual` from actual 2MASS errors; `src/model_c.py:75-76` enforces `ks_msigcom <= 0.10` mag (reducing `n_c2_pass` from 28,997 to 28,928 and `n_clean_c1_c2_irsa` from 19,849 to 19,804). Covered by `test_2mass_ks_uncertainty_veto_overrides_hardcoded_aaa`. | **CLOSED** |
| **MINOR #3** | Document `na > 0` C3 veto & fail closed on SIMBAD TAP network errors | `FREEZE.md` Post-Freeze Errata (item 3) and `GRIEF.md:25-26` explicitly document `na > 0` (and include it in $N_{\text{clean}} = 19{,}804$). `src/model_c.py:261-262` now sets `simbad_pass = False` (`query_error_fail_closed(...)`) on exceptions. Covered by `test_simbad_network_error_fails_closed`. | **CLOSED** |
| **MINOR #4** | Disclose F/late-K spectral-edge and bright-star $\chi^2_{\text{red}}$ inflation from scalar `phot_corr` | `GRIEF.md:11-16` explicitly reports F-star (10.71%), late-K (10.03%), and bright-star $G < 8.0$ (20.15%) $\chi^2_{\text{red}, H_1} > 5.0$ rejection rates, and notes that real-star completeness injections propagate these losses directly into $\epsilon_{AB}$. | **CLOSED** |

---

## Independent R2 Reproducibility Verification

- **Bare test suite:** `.venv/bin/pytest -v` $\rightarrow$ **9 / 9 PASSED** in `1.29s`.
- **Full unblinded pipeline + 8,000 real-star completeness injections:** Independent rerun of `run_unblinded_analysis(Path("data/gaia_100pc_fgk_raw.csv"), tmp, run_external_c3=False)` reproduced **every field** of `results/unblinded_summary.json` (`n_raw_rows`, `n_unique_sources`, `n_fgk_main_sequence`, `n_w3_detected_ms`, `n_w4_detected_ms`, `searchable_denominators`, `phot_corr_model_b`, `counts` through `joint_a_b_c1_c2`, and all 20 cells of `real_star_completeness_grid`) **byte-for-byte**.
- **Pre-unblinding freeze integrity:** Original `FREEZE.md` Sections 1–5 remain intact, with post-R1 operational errata transparently appended in a separate section.

---

## Final Decision

**VERDICT: ACCEPT** — All R1 FATAL and MINOR items are cleanly closed, statistically sound, regression-tested, and independently reproduced byte-for-byte.
