# STATUS.md — Blind 100 pc FGK Partial Dyson-Sphere Search

**Last Updated (UTC):** 2026-12-13T16:12:00Z  
**Pre-Unblinding Freeze Commit:** `8f9cc85`  
**Overall Result:** **0 unvetoed partial Dyson-sphere candidates** among **$N_{\text{clean}} = 19{,}804$ searchable clean FGK main-sequence stars** (out of 44,080 FGK MS stars within 100 pc passing C1+C2+IRSA C3).  
**Completeness-Corrected 95% Poisson Occurrence Upper Limits ($N_{\text{eff}} = N_{\text{clean}} \times \epsilon_{AB}$):**
- **$\gamma \ge 0.01$, $T_{\text{shell}} \in [150, 600]$ K:** **$f_{\text{Dyson}} < 1.51\text{–}1.54 \times 10^{-4}$** ($\epsilon_{AB} = 98.5\%\text{–}100.0\%$, $N_{\text{eff}} = 19{,}507\text{–}19{,}804$)
- **$\gamma = 0.005$ (threshold boundary), $T_{\text{shell}} \in [150, 600]$ K:** **$f_{\text{Dyson}} < 2.95\text{–}4.69 \times 10^{-4}$** ($\epsilon_{AB} = 32.25\%\text{–}51.25\%$, $N_{\text{eff}} = 6{,}387\text{–}10{,}150$)

---

## 1. Pre-Unblinding Swarm Controls (`results/swarm_controls.json`, seed `20261213`)
- **Synthetic Partial-Dyson-Shell Injections ($N = 2,500$, $\gamma \in [0.01, 0.50]$, $T \in [150, 500]$ K):**
  - Detectable regime ($\gamma \ge 0.03$, $T \in [200, 500]$ K; $N = 1,567$): Model A **100.0%**, Model B **100.0%**, Joint A & B & C **100.0%** (gates $\ge 85\%/85\%/80\%$) — PASS.
  - Model B parameter accuracy: median $|\log_{10}(\hat{\gamma}/\gamma)| = \mathbf{0.0070}$ dex (gate $\le 0.20$), median $|\hat{T}_{\text{shell}} - T_{\text{shell}}| = \mathbf{3.30}$ K (gate $\le 45$ K) — PASS.
- **Adversarial Null Controls ($N = 3,000$ total):**
  - Clean single FGK photospheres ($N = 1,000$): Joint A & B & C **0.0%** (gate $\le 0.5\%$) — PASS.
  - Scrambled-photometry nulls ($N = 1,000$): Model A **20.9%**, Model B **0.2%**, Joint A & B & C **0.2%**.
  - Unresolved FGK + M-dwarf binaries ($N = 500$): Joint A & B & C **0.0%** (gate $\le 1.0\%$) — PASS.
  - W3/W4 upper-limit (`U`) + artifact (`cc_flags`, `ext_flag`) nulls ($N = 500$): Model A **60.0%** (0% on `U`), Model B **60.0%** (0% on `U`), Joint A & B & C **0.0%** (gate $= 0.0\%$) — PASS.
- **Warm Debris-Disk Degeneracy Counterexample ($N = 200$, $\lambda_0 = 100\,\mu$m, $\beta = 1$):**
  - **200 / 200 (100.0%)** pass Joint A & B & C with median $\chi^2_{\text{red}, H_1} = 0.405$.

---

## 2. Unblinded Real 100 pc FGK Results (`results/unblinded_summary.json`)
- **Sample & Searchable Clean Denominator Waterfall:**
  - Gaia DR3 + AllWISE best-neighbour ($\le 3''$, $d \le 100$ pc, FGK): **53,850**
  - Matched AllWISE PSD + 2MASS $J, H, K_s$ ($\le 2''$): **45,377**
  - FGK Main-Sequence ($|M_{G,0} - M_{G,\text{MS}}| \le 1.25$ mag): **44,080** (W3 detected: 44,050; W4 detected: 29,734)
  - Searchable passing Model C1 (astrometric): **28,146**
  - Searchable passing Model C2 (photometric/artifact + 2MASS `ks_msigcom <= 0.10`): **28,928**
  - Searchable passing Model C1 & C2: **19,989**
  - **Searchable Clean Denominator $N_{\text{clean}}$ (C1 & C2 & IRSA C3 `nb<=1, na==0, w3rchi2<=5, w3snr>=3`)**: **19,804** (17,441 at $|b| \ge 10^\circ$)
- **Candidate Detection & Vetting Waterfall:**
  - **Model A pass**: **150** | **Model B pass**: **19** | **Joint A & B**: **18**
  - **C1 pass on AB**: **13 / 18** | **C2 pass on AB**: **1 / 18** | **Joint A & B & C1 & C2**: **1** (`Gaia DR3 4045698423617983488`, $d = 71.48$ pc, $\hat{\gamma} = 0.0481$, $\hat{T}_{\text{shell}} = 168.9$ K, $\Delta\text{BIC} = 6816.1$)
  - **C3 IRSA PSF/blend**: **1 / 1 pass** (`w3snr = 70.4`, `w3rchi2 = 1.985`, `nb = 1`, `na = 0`)
  - **C3 SIMBAD**: **0 / 1 pass** — vetoed as **`HD 319139` (V4046 Sgr)**, known pre-MS K5+K7 spectroscopic binary (`SB*`) with circumbinary disk.
  - **Final Unvetoed Survivors:** **0 / 19,804**

---

## 3. Real-Star Completeness & 95% Poisson Upper Limit Table ($N_{\text{clean}} = 19{,}804$, 400 real clean stars injected per cell)

| $\gamma$ | $T_{\text{shell}}$ (K) | Comp. A | Comp. B | Joint $\epsilon_{AB}$ | $N_{\text{eff}}$ | 95% Poisson UL |
|---:|---:|---:|---:|---:|---:|---:|
| 0.005 | 150 | 99.25% | 32.50% | 32.50% | 6,436.3 | $4.65 \times 10^{-4}$ |
| 0.005 | 200 | 100.00% | 51.25% | 51.25% | 10,149.5 | $2.95 \times 10^{-4}$ |
| 0.005 | 300 | 100.00% | 45.00% | 45.00% | 8,911.8 | $3.36 \times 10^{-4}$ |
| 0.005 | 500 | 100.00% | 43.75% | 43.75% | 8,664.2 | $3.46 \times 10^{-4}$ |
| 0.005 | 600 | 99.75% | 32.25% | 32.25% | 6,386.8 | $4.69 \times 10^{-4}$ |
| 0.010 | 150–600 | 100.00% | 98.50–99.75% | 98.50–99.75% | 19,506.9–19,754.5 | $1.52\text{–}1.54 \times 10^{-4}$ |
| 0.030 | 150–600 | 100.00% | 98.50–100.00% | 98.50–100.00% | 19,506.9–19,804.0 | $1.51\text{–}1.54 \times 10^{-4}$ |
| 0.100 | 150–600 | 100.00% | 98.50–100.00% | 98.50–100.00% | 19,506.9–19,804.0 | $1.51\text{–}1.54 \times 10^{-4}$ |

---

## 4. Verification & Reproducibility
- Bare `.venv/bin/pytest -v`: **9 / 9 passed** (configured via `pyproject.toml`).
- Fresh-clone rerun: **PASSED** (verified byte-for-byte identical after R1 fixes).
