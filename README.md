# Blind 100 pc FGK Partial Dyson-Sphere Search (Gaia DR3 + AllWISE + 2MASS)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25159814.svg)](https://doi.org/10.5281/zenodo.25159814)

A pre-registered, strictly blind, clean-room search for waste-heat mid-infrared excesses from partial Dyson spheres around FGK main-sequence stars within 100 pc (~326 light-years), combining **Gaia DR3**, **AllWISE**, and **2MASS** 10-band photometry (`G, BP, RP, J, H, Ks, W1, W2, W3, W4`).

## Headline Result

- **Unvetoed partial Dyson-sphere candidates:** **0 / 19,804** searchable clean FGK main-sequence stars within 100 pc (out of 44,080 FGK main-sequence stars passing catalog cross-match).
- **Sole joint-model survivor before SIMBAD vetting:** `Gaia DR3 4045698423617983488` ($d = 71.48$ pc, $\hat{\gamma} = 0.0481$, $\hat{T}_{\text{shell}} = 168.9$ K, $\Delta\text{BIC} = 6816.1$) — cleanly vetoed by SIMBAD as **`HD 319139` (V4046 Sgr)**, a well-known pre-main-sequence K5+K7 spectroscopic binary (`SB*`) with a circumbinary gas/dust disk.
- **Completeness-corrected 95% Poisson occurrence upper limits** ($N_{\text{eff}} = N_{\text{clean}} \times \epsilon_{AB}$, calibrated via 8,000 real-star injections):
  - **$\gamma \ge 0.01$, $T_{\text{shell}} \in [150, 600]$ K:** **$f_{\text{Dyson}} < 1.51\text{–}1.54 \times 10^{-4}$** ($\epsilon_{AB} = 98.50\%\text{–}100.00\%$, $N_{\text{eff}} = 19{,}506.9\text{–}19{,}804.0$)
  - **$\gamma = 0.005$ (threshold boundary), $T_{\text{shell}} \in [150, 600]$ K:** **$f_{\text{Dyson}} < 2.95\text{–}4.69 \times 10^{-4}$** ($\epsilon_{AB} = 32.25\%\text{–}51.25\%$, $N_{\text{eff}} = 6{,}386.8\text{–}10{,}149.5$)

## Sample & Vetting Waterfall

| Stage | Count |
|---|---:|
| Gaia DR3 + AllWISE best-neighbour ($\le 3''$, $d \le 100$ pc, FGK) | 53,850 |
| Matched AllWISE PSD + 2MASS $J, H, K_s$ ($\le 2''$) | 45,377 |
| FGK Main-Sequence ($|M_{G,0} - M_{G,\text{MS}}| \le 1.25$ mag) | 44,080 |
| Searchable passing Model C1 (astrometric binarity) | 28,146 |
| Searchable passing Model C2 (photometric/artifact + 2MASS `ks_msigcom <= 0.10`) | 28,928 |
| Searchable passing Model C1 & C2 | 19,989 |
| **Searchable Clean Denominator $N_{\text{clean}}$ (C1 & C2 & IRSA C3)** | **19,804** |
| High-Galactic-latitude subset ($|b| \ge 10^\circ$) | 17,441 |
| Model A pass (empirical color-locus excess) | 150 |
| Model B pass (10-band physical SED fit, $\Delta\text{BIC} \ge 30$, $\hat{\gamma} \ge 0.005$) | 19 |
| Joint A & B | 18 |
| Joint A & B & C1 & C2 | 1 |
| Joint A & B & C1 & C2 & C3 (IRSA PSF/blend) | 1 |
| **Final Unvetoed Survivors (after C3 SIMBAD)** | **0** |

## Real-Star Completeness & 95% Poisson Upper Limits

Each grid cell injects synthetic partial Dyson shells onto 400 real clean FGK stars drawn from $N_{\text{clean}} = 19{,}804$ (8,000 injections total; see `results/unblinded_summary.json`):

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

## Pre-Unblinding Controls & Known Degeneracies

- **Synthetic injections ($N = 2,500$, seed `20261213`):** 100.0% recovery in the detectable regime ($\gamma \ge 0.03$, $T_{\text{shell}} \in [200, 500]$ K; $N = 1,567$); median $|\log_{10}(\hat{\gamma}/\gamma)| = 0.0070$ dex; median $|\hat{T}_{\text{shell}} - T_{\text{shell}}| = 3.30$ K.
- **Adversarial null controls ($N = 3,000$):** 0.0% false positive rate on clean single FGK photospheres ($N=1,000$), 0.0% on unresolved FGK+M-dwarf binaries ($N=500$), 0.0% on W3/W4 upper-limit + artifact nulls ($N=500$), and 0.2% on scrambled-photometry nulls ($N=1,000$).
- **Warm debris-disk degeneracy:** 200 / 200 simulated optically thin warm debris disks ($\lambda_0 = 100\,\mu\text{m}, \beta = 1$) pass Joint A & B & C (median $\chi^2_{\text{red}, H_1} = 0.405$). Broadband $0.5\text{–}22\,\mu\text{m}$ photometry constrains the combined occurrence of partial Dyson spheres *and* bright warm debris disks, and cannot separate the two without mid-IR spectroscopy (e.g., JWST MIRI) or sub-mm imaging (ALMA).
- See [`ASSUMPTIONS.md`](ASSUMPTIONS.md), [`GRIEF.md`](GRIEF.md), [`REFEREE_R1.md`](REFEREE_R1.md), and [`REFEREE_R2.md`](REFEREE_R2.md) for full caveats, R1-to-R2 audit closure, and blind clean-room verification receipts.

## Reproduction

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install numpy pandas scipy requests pytest

# 1. Run unit & regression test suite (9 tests)
pytest -v

# 2. Re-run pre-unblinding synthetic & adversarial swarm controls
python -m src.swarm_sim

# 3. Fetch fresh public Gaia DR3 + IRSA AllWISE + 2MASS catalog (~17 MB)
python -m src.fetch_data

# 4. Run full unblinded pipeline + 8,000 real-star completeness injections
python -m src.run_unblind
```

## Repository Contents

- [`FREEZE.md`](FREEZE.md) — Pre-registered protocol frozen prior to data download, plus post-R1 operational errata.
- [`ASSUMPTIONS.md`](ASSUMPTIONS.md) — Physical model assumptions, parameter ranges, and debris-disk degeneracy counterexample.
- [`GRIEF.md`](GRIEF.md) — Self-critique covering catalog attrition, spectral-edge / bright-star $\chi^2_{\text{red}}$ inflation, sub-threshold boundary stars, and obscuration limits.
- [`REFEREE_R1.md`](REFEREE_R1.md) & [`REFEREE_R2.md`](REFEREE_R2.md) — Independent blind `CLEAN_ROOM` referee audit rounds (R2 verdict: `ACCEPT`).
- [`STATUS.md`](STATUS.md) & [`LAUNCH_FACTS.md`](LAUNCH_FACTS.md) — Verified summary metrics and release facts.
- `src/` — Data fetch (`fetch_data.py`), physics (`physics.py`), Models A/B/C (`model_a.py`, `model_b.py`, `model_c.py`), swarm controls (`swarm_sim.py`), and unblinding pipeline (`run_unblind.py`).
- `tests/test_pipeline.py` — Regression suite verifying Poisson UL completeness, 2MASS $K_s$ uncertainty veto, fail-closed SIMBAD handling, and model physics.
- `results/` — Machine-readable summaries (`unblinded_summary.json`, `swarm_controls.json`, `candidates_vetted.csv`).

## Citation

Pinho, R. (2026). *Blind 100 pc FGK Partial Dyson-Sphere Search (Gaia DR3 + AllWISE + 2MASS)* (v1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25159814 (Concept DOI: `10.5281/zenodo.25159813`). See [`CITATION.cff`](CITATION.cff).

## Authorship & AI-Assistance Disclosure

Directed by Ricardo Pinho; analysis and independent blind CLEAN_ROOM refereeing performed by AI agents; numbers reproduced bit-for-bit from a fresh clone. Not externally peer-reviewed.

## License

Documentation, tables, and results are licensed under [CC-BY-4.0](LICENSE); source code is licensed under [MIT](LICENSE).
