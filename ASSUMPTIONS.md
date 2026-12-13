# ASSUMPTIONS.md — Explicit Audit of Implicit Assumptions (Proofs & Counterexamples)

Every implicit assumption in our blind 100 pc FGK partial Dyson-sphere search is listed below and tested either mathematically or with an executable numerical counterexample.

---

## Assumption 1: AllWISE W3/W4 Upper-Limit Censoring Bias
- **Implicit Assumption (if violated):** Treating AllWISE `w3mpro` / `w4mpro` magnitudes as flux detections regardless of `ph_qual` (`U` = 95% confidence upper limit, `w3mpro_error` / `w4mpro_error` = NULL).
- **Numerical Counterexample (Verified):**
  - In our 100 pc FGK simulation ($N = 1,000$ clean stars with realistic AllWISE sensitivity limits), **407 / 1,000 (40.7%)** of stars have W4 upper limits (`ph_qual[3] == 'U'`).
  - Because AllWISE reports a *brighter* (smaller magnitude) 95% upper limit when a star is undetected in W4, naively treating `U` magnitudes as detections causes **291 / 407 (71.5%)** of undetected clean stars to exhibit fake $\Delta(W1 - W4) \ge 0.80$ mag excesses!
  - Similarly, in our artifact/upper-limit null swarm ($N = 500$, including 200 forced `w3_ph_qual == 'U'` bright upper limits), our strict `ph_qual` gate + one-sided W4 censored likelihood achieves **0 / 500 (0.0%)** false positives (and **0 / 1,000 (0.0%)** on clean photospheres).
- **Mitigation Enforced in Code:** `src/physics.py` defines `w3_detected` (`ph_qual[2] in {'A','B','C'}` and finite `w3mpro_error <= 0.35`) and `w4_detected` (`ph_qual[3] in {'A','B'}` and finite `w4mpro_error <= 0.35`). `src/model_b.py` applies a one-sided censored penalty for W4 upper limits (`pen = max(0, (F_mod - F_UL)/(0.20 * F_UL))`). Covered by permanent regression test `test_w3_upper_limit_never_triggers_any_model`.

---

## Assumption 2: Warm Debris-Disk vs. Partial Dyson-Sphere SED Degeneracy
- **Implicit Assumption (if violated):** A 2-component blackbody fit ($\Delta\text{BIC} \ge 20$, $\chi^2_{\text{red}} \le 5.0$, $150 \le \hat{T}_{\text{shell}} \le 600$ K) across Gaia + 2MASS + AllWISE ($0.5\text{–}22\,\mu$m) uniquely identifies a partial Dyson sphere over natural warm circumstellar dust.
- **Concrete Counterexample (DISPROVED — Degeneracy Holds):**
  - An optically thin warm debris disk has modified-blackbody emission $F_\nu \propto Q(\lambda) B_\nu(\lambda, T_{\text{dust}})$ with $Q(\lambda) = (\lambda / \lambda_0)^{-\beta}$ for $\lambda > \lambda_0$ and $Q(\lambda) \approx 1$ for $\lambda \le \lambda_0$.
  - For blowout-size dust grains around FGK stars ($a \gtrsim 1\text{–}5\,\mu$m), $\lambda_0 \approx 2\pi a \gtrsim 20\text{–}100\,\mu$m, which lies *longward* of AllWISE W4 ($22.1\,\mu$m).
  - **Numerical test ($N = 200$ warm debris disks, $f_{\text{IR}} \in [0.01, 0.20]$, $T_{\text{dust}} \in [180, 450]$ K, $\lambda_0 = 100\,\mu$m, $\beta = 1.0$):** **200 / 200 (100.0%)** pass Joint Models A & B & C with median $\chi^2_{\text{red}, H_1} = 0.405$.
  - **Boundary test ($f_{\text{IR}} = 0.05$, $T_{\text{dust}} = 300$ K around G2V at 50 pc):**
    - $\lambda_0 = 100\,\mu$m: passes Model B ($\chi^2_{\text{red}} = 0.739$, $\hat{\gamma} = 0.0504$, $\hat{T} = 303.5$ K).
    - $\lambda_0 = 20\,\mu$m: passes Model B ($\chi^2_{\text{red}} = 0.660$, $\hat{\gamma} = 0.0518$, $\hat{T} = 308.0$ K).
    - $\lambda_0 = 10\,\mu$m (sub-blowout grains): rejected by Model B ($\chi^2_{\text{red}} = 7.786 > 5.0$).
- **Consequence:** Broadband $0.5\text{–}22\,\mu$m photometry **cannot** separate a partial Dyson sphere from a warm debris disk (or extreme warm collision-cascade dust like BD+20 307 / HD 113766). Any unvetoed survivor is strictly a *Dyson-compatible warm mid-IR excess candidate* requiring far-IR/sub-mm (ALMA/Herschel) or mid-IR spectroscopy (JWST MIRI silicate features) to break the degeneracy.

---

## Assumption 3: Unresolved M-Dwarf (or Brown-Dwarf) Companion Mimicry
- **Implicit Assumption:** An unresolved cool stellar companion (M0–M6 dwarf) might add red flux and mimic a 150–600 K partial Dyson shell in WISE W3/W4.
- **Mathematical & Numerical Proof (Cannot Mimic):**
  - At $\lambda \ge 3.35\,\mu$m (W1–W4), even an M6V star ($T_{\text{eff}} = 2600$ K) has $hc / (\lambda k_B T) \le 1.65$, approaching the Rayleigh-Jeans limit $B_\nu \propto T \lambda^{-2}$. Thus adding an M-dwarf to an FGK star increases W1, W2, W3, and W4 almost proportionally, producing negligible $(W1 - W3)$ color excess.
  - Exact flux-addition around a G2V primary ($5772$ K, $1.0 R_\odot$):
    - + M0V ($3800$ K, $0.60 R_\odot$): $\Delta(W1 - W3) = +0.0304$ mag, $\Delta(W1 - W4) = +0.0362$ mag.
    - + M3V ($3200$ K, $0.35 R_\odot$): $\Delta(W1 - W3) = +0.0145$ mag, $\Delta(W1 - W4) = +0.0174$ mag.
    - + M6V ($2600$ K, $0.15 R_\odot$): $\Delta(W1 - W3) = +0.0031$ mag, $\Delta(W1 - W4) = +0.0038$ mag.
    - + T-dwarf ($800$ K, $0.10 R_\odot$): $\Delta(W1 - W3) = +0.0006$ mag, $\Delta(W1 - W4) = +0.0010$ mag.
  - All are $\ge 8\times$ smaller than Model A's frozen threshold $\Delta(W1 - W3) \ge 0.25$ mag.
  - In our $N = 500$ unresolved FGK + M-dwarf binary null swarm (50% with clean RUWE $\le 1.35$), FPR is **0 / 500 (0.0%)** across Models A, B, and C.
  - **Caveat:** Binaries *can* still be contaminants indirectly if they host circumbinary dust, active chromospheric/mass-transfer circumstellar material, or produce astrometric/photometric cross-match confusion — which is why Model C1 (RUWE/NSS/IPD) and Model C3 (SIMBAD binary veto) remain mandatory.

---

## Assumption 4: Ideal Planck Photosphere vs. Real FGK Atmospheres
- **Implicit Assumption (if violated):** Real FGK stars deviate from pure Planck blackbodies due to $H^-$ bound-free/free-free opacity (peak near $1.6\,\mu$m $H$-band) and molecular CO absorption ($4.6\,\mu$m W2).
- **Mitigation:** Model B calibrates a frozen empirical per-band photospheric correction $c_\lambda$ (anchored at $K_s$) on clean single MS stars, while Model A is purely non-parametric and empirical in $(BP - RP)_0$ color space.

---

## Assumption 5: Local Bubble Extinction ($d \le 100$ pc)
- **Implicit Assumption:** Within 100 pc, interstellar reddening is small ($A_G \lesssim 0.05$ mag median) and `ag_gspphot` (capped at 0.5 mag, fallback 0.0 when null) is sufficient.
- **Risk & Disclosure:** Stars behind compact local dust filaments or low Galactic latitude ($|b| < 10^\circ$) can suffer both under-estimated extinction and bright background IR cirrus in WISE W3/W4 (6.5"–12" PSF). Model C3 flags $|b| < 10^\circ$ and checks IRSA AllWISE `w3rchi2 > 5.0` and `nb > 1` to catch cirrus and background blends.
