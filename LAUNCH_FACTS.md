# LAUNCH_FACTS.md — Verified Release Facts

**Repository:** `https://github.com/rpinho/dyson-100pc-gaia-allwise-2026`  
**Zenodo DOI:** `https://doi.org/10.5281/zenodo.25159814` (Concept DOI: `https://doi.org/10.5281/zenodo.25159813`)  
**Date (UTC):** 2026-12-13  
**Author:** Ricardo Pinho (ORCID: `0009-0006-2744-2599`)  
**Referee Status:** Independent blind `CLEAN_ROOM` R2 **VERDICT: ACCEPT** (`REFEREE_R2.md`)  
**AI-Assistance Disclosure:** Directed by Ricardo Pinho; analysis and independent blind CLEAN_ROOM refereeing performed by AI agents; numbers reproduced bit-for-bit from a fresh clone. Not externally peer-reviewed.

## Verified Numbers (Source: `results/unblinded_summary.json`, `results/swarm_controls.json`, `results/candidates_vetted.csv`)

- **Volume & Target Class:** FGK main-sequence stars within 100 pc (~326 light-years) using Gaia DR3 + AllWISE + 2MASS 10-band photometry (`G, BP, RP, J, H, Ks, W1, W2, W3, W4`).
- **Initial Gaia DR3 + AllWISE cross-match ($\le 3''$, $d \le 100$ pc, FGK):** 53,850 stars.
- **Matched AllWISE PSD + 2MASS ($\le 2''$):** 45,377 stars.
- **FGK main-sequence band ($|M_{G,0} - M_{G,\text{MS}}| \le 1.25$ mag):** 44,080 stars (44,050 W3-detected; 29,734 W4-detected).
- **Searchable clean denominator $N_{\text{clean}}$ (passing Model C1 astrometric, Model C2 photometric/artifact + 2MASS `ks_msigcom <= 0.10`, and IRSA C3 PSF/blend `nb <= 1, na == 0, w3rchi2 <= 5, w3snr >= 3`):** **19,804** stars (17,441 at $|b| \ge 10^\circ$).
- **Candidates passing Model A (color-locus excess):** 150.
- **Candidates passing Model B (10-band SED fit, $\Delta\text{BIC} \ge 30$, $\hat{\gamma} \ge 0.005$):** 19.
- **Candidates passing Joint A & B:** 18.
- **Candidates passing Joint A & B & C1 & C2 & IRSA C3:** 1 (`Gaia DR3 4045698423617983488`, $d = 71.48$ pc, $\hat{\gamma} = 0.0481$, $\hat{T}_{\text{shell}} = 168.9$ K, $\Delta\text{BIC} = 6816.1$, `w3snr = 70.4`, `w3rchi2 = 1.985`).
- **SIMBAD veto on the sole survivor:** `HD 319139` (V4046 Sgr), known pre-MS K5+K7 spectroscopic binary (`SB*`) with a circumbinary disk.
- **Final unvetoed candidates:** **0 / 19,804**.
- **Completeness-corrected 95% Poisson occurrence upper limits** (8,000 real-star injections = 400 clean stars $\times$ 20 cells):
  - $\gamma \ge 0.01$, $T_{\text{shell}} \in [150, 600]$ K: **$f_{\text{Dyson}} < 1.51\text{–}1.54 \times 10^{-4}$** ($\epsilon_{AB} = 98.50\%\text{–}100.00\%$, $N_{\text{eff}} = 19{,}506.9\text{–}19{,}804.0$; fewer than ~1 in 6,500 clean solar-type stars).
  - $\gamma = 0.005$, $T_{\text{shell}} \in [150, 600]$ K: **$f_{\text{Dyson}} < 2.95\text{–}4.69 \times 10^{-4}$** ($\epsilon_{AB} = 32.25\%\text{–}51.25\%$, $N_{\text{eff}} = 6{,}386.8\text{–}10{,}149.5$).
- **Pre-unblinding swarm controls (`seed = 20261213`):**
  - 2,500 synthetic partial Dyson shells: 100.0% recovery in detectable regime ($\gamma \ge 0.03, T \in [200, 500]$ K, $N = 1,567$); median $|\log_{10}(\hat{\gamma}/\gamma)| = 0.0070$ dex; median $|\hat{T}_{\text{shell}} - T_{\text{shell}}| = 3.30$ K.
  - 3,000 adversarial nulls: 0.0% FPR on clean single FGK photospheres ($N=1,000$), 0.0% on unresolved FGK+M-dwarf binaries ($N=500$), 0.0% on W3/W4 upper-limit + artifact nulls ($N=500$), 0.2% on scrambled-photometry nulls ($N=1,000$).
  - 200 warm debris-disk counterexamples ($\lambda_0 = 100\,\mu\text{m}, \beta = 1$): 200/200 (100.0%) pass Joint A & B & C (proving broadband photometry cannot distinguish warm dust from partial Dyson shells).
- **Tests:** `pytest -v` passes 9 / 9.
