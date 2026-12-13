# FREEZE.md — Pre-Registered Protocol: Blind 100 pc FGK Partial Dyson-Sphere / Warm-Dust Mid-IR Excess Search

**Status:** FROZEN BEFORE ANY REAL TARGET DATA DOWNLOAD OR SCORING  
**Workspace:** `rpinho/dyson-100pc-gaia-allwise-2026`  
**Blinding Rule:** Strictly blind clean-room execution. Only fresh public Gaia DR3 TAP, IRSA AllWISE TAP, 2MASS (via Gaia DR3 cross-match), and SIMBAD TAP queries are permitted.

---

## 1. Exact Volume-Limited Target Query (Gaia DR3 + AllWISE + 2MASS)

Endpoint: `https://gea.esac.esa.int/tap-server/tap/async` (fallback `sync`).

```sql
SELECT
    g.source_id,
    g.ra, g.dec, g.l, g.b,
    g.parallax, g.parallax_error, g.parallax_over_error,
    g.pmra, g.pmdec,
    g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag, g.bp_rp,
    g.phot_bp_rp_excess_factor,
    g.ruwe, g.ipd_frac_multi_peak, g.ipd_gof_harmonic_amplitude,
    g.astrometric_excess_noise, g.astrometric_excess_noise_sig,
    g.non_single_star, g.duplicated_source,
    g.teff_gspphot, g.logg_gspphot, g.mh_gspphot,
    g.ag_gspphot, g.ebpminrp_gspphot,
    aw_bn.angular_distance AS aw_dist_arcsec,
    aw_bn.number_of_neighbours AS aw_n_neighbours,
    aw_bn.number_of_mates AS aw_n_mates,
    aw.designation AS allwise_designation,
    aw.w1mpro, aw.w1mpro_error,
    aw.w2mpro, aw.w2mpro_error,
    aw.w3mpro, aw.w3mpro_error,
    aw.w4mpro, aw.w4mpro_error,
    aw.cc_flags, aw.ext_flag, aw.var_flag, aw.ph_qual AS aw_ph_qual,
    tm_bn.angular_distance AS tm_dist_arcsec,
    tm.j_m, tm.j_msigcom, tm.h_m, tm.h_msigcom, tm.ks_m, tm.ks_msigcom,
    tm.ph_qual AS tm_ph_qual
FROM gaiadr3.gaia_source AS g
JOIN gaiadr3.allwise_best_neighbour AS aw_bn
    ON g.source_id = aw_bn.source_id
JOIN gaiadr1.allwise_original_valid AS aw
    ON aw_bn.allwise_oid = aw.allwise_oid
JOIN gaiadr3.tmass_psc_xsc_best_neighbour AS tm_bn
    ON g.source_id = tm_bn.source_id
JOIN gaiadr3.tmass_psc_xsc_join AS tm_j
    ON tm_bn.clean_tmass_psc_xsc_oid = tm_j.clean_tmass_psc_xsc_oid
JOIN gaiadr1.tmass_original_valid AS tm
    ON tm_j.original_psc_source_id = tm.designation
WHERE
    g.parallax >= 10.0
    AND g.parallax_over_error >= 10.0
    AND g.phot_g_mean_mag IS NOT NULL
    AND g.phot_bp_mean_mag IS NOT NULL
    AND g.phot_rp_mean_mag IS NOT NULL
    AND g.bp_rp BETWEEN 0.45 AND 1.85
    AND (g.phot_g_mean_mag + 5.0 * LOG10(g.parallax / 100.0)) BETWEEN 2.0 AND 9.5
    AND aw_bn.angular_distance <= 3.0
    AND tm_bn.angular_distance <= 2.0
    AND aw.w1mpro IS NOT NULL
    AND aw.w2mpro IS NOT NULL
    AND aw.w3mpro IS NOT NULL
```

### Main-Sequence FGK Sample Cut (Applied In-Pipeline)
- Distance $d = 1000 / \varpi \le 100.0$ pc.
- Empirical FGK main-sequence band in dereddened CMD:
  - $0.45 \le (BP - RP)_0 \le 1.85$
  - Empirical MS ridge: $M_{G,\text{MS}}(c) = 0.85 + 4.45 c$ (for $c = (BP-RP)_0$).
  - Main-sequence selection: $|M_{G,0} - M_{G,\text{MS}}((BP-RP)_0)| \le 1.25$ mag (excludes white dwarfs, subgiants, red giants, and equal-mass photometric binaries $>0.75$ mag above MS, while retaining mild metallicity spread; stars outside this band are logged separately as evolved/WD/binary controls).

---

## 2. Photometric Calibration & Extinction Law

Effective wavelengths ($\mu$m), Vega zero-point flux densities $F_{\nu,0}$ (Jy), and extinction ratios $A_\lambda / A_G$ (Wang & Chen 2019; Jarrett et al. 2011; Cohen et al. 2003; Riello et al. 2021):

| Band | $\lambda_{\text{eff}}$ ($\mu$m) | $F_{\nu,0}$ (Jy) | $A_\lambda / A_G$ | Sys. Error Floor (mag) |
|------|----------------------------------|------------------|-------------------|------------------------|
| $G$ | 0.622 | 3228.75 | 1.000 | 0.02 |
| $BP$ | 0.511 | 3552.01 | 1.289 | 0.02 |
| $RP$ | 0.777 | 2554.95 | 0.745 | 0.02 |
| $J$ | 1.235 | 1594.00 | 0.289 | 0.025 |
| $H$ | 1.662 | 1024.00 | 0.179 | 0.025 |
| $K_s$ | 2.159 | 666.70 | 0.112 | 0.025 |
| $W1$ | 3.353 | 309.54 | 0.056 | 0.03 |
| $W2$ | 4.603 | 171.79 | 0.036 | 0.03 |
| $W3$ | 11.561 | 31.674 | 0.050 | 0.05 |
| $W4$ | 22.088 | 8.363 | 0.020 | 0.06 |

Extinction correction: use Gaia DR3 `ag_gspphot` when finite and $\ge 0$, capped at $A_G \le 0.5$ mag for $d < 100$ pc (fallback $A_G = 0.0$ when `ag_gspphot` is null, since Local Bubble $d < 100$ pc median $A_G \approx 0.01$ mag).

---

## 3. Three Independent Models & Frozen Detection Thresholds

### Model A — Empirical Gaia $(BP-RP)_0$-to-WISE Color-Locus Excess Estimator
1. Compute dereddened colors $(BP-RP)_0$, $(W1-W3)_0$, $(K_s-W3)_0$, $(W1-W4)_0$.
2. On the clean subset (`aw_ph_qual[2] in {'A','B','C'}`, `cc_flags == '0000'`, `ext_flag == 0`, `ruwe <= 1.4`), fit a robust empirical median + MAD locus $\mu_k(c), \sigma_{\text{locus},k}(c)$ in 28 equal-width bins across $c = (BP-RP)_0 \in [0.45, 1.85]$ (iteratively $3\sigma$-clipped, linearly interpolated).
3. For every star, compute:
   - $\Delta_{W1-W3} = (W1-W3)_0 - \mu_{W1-W3}(c)$, $Z_{W3} = \Delta_{W1-W3} / \sqrt{\sigma_{\text{locus},W3}^2 + \sigma_{W1}^2 + \sigma_{W3}^2}$
   - $\Delta_{Ks-W3} = (K_s-W3)_0 - \mu_{Ks-W3}(c)$, $Z_{KsW3} = \Delta_{Ks-W3} / \sqrt{\sigma_{\text{locus},KsW3}^2 + \sigma_{Ks}^2 + \sigma_{W3}^2}$
   - $\Delta_{W1-W4} = (W1-W4)_0 - \mu_{W1-W4}(c)$, $Z_{W4} = \Delta_{W1-W4} / \sqrt{\sigma_{\text{locus},W4}^2 + \sigma_{W1}^2 + \sigma_{W4}^2}$ (only when `aw_ph_qual[3] in {'A','B'}` and `w4mpro_error` finite).
4. **Frozen Model A Detection Gate**:
   - `W3_detected`: `aw_ph_qual[2] in {'A','B','C'}` and `w3mpro_error` finite and `w3mpro_error <= 0.35`.
   - Trigger A1 (W3 excess): `W3_detected` AND $Z_{W3} \ge 5.0$ AND $Z_{KsW3} \ge 4.0$ AND $\Delta_{W1-W3} \ge 0.25$ mag.
   - Trigger A2 (W4+W3 excess): `W3_detected` AND `W4_detected` (`aw_ph_qual[3] in {'A','B'}` and `w4mpro_error <= 0.35`) AND $Z_{W4} \ge 5.0$ AND $\Delta_{W1-W4} \ge 0.80$ mag AND $Z_{W3} \ge 2.5$ AND $\Delta_{W1-W3} \ge 0.12$ mag.
   - `model_a_pass = A1 OR A2`.

### Model B — Two-Component Blackbody (Star + Partial Dyson Shell) SED Fitter
1. Convert dereddened magnitudes to $F_\nu$ (Jy) across 9–10 bands ($G, BP, RP, J, H, K_s, W1, W2, W3$, plus $W4$ if detected; if $W4$ is an upper limit `U`, include a one-sided censored likelihood penalty $\chi^2_{W4,\text{UL}} = \max(0, (F_{\text{mod}}(W4) - F_{\text{UL}}(W4)) / (0.2 F_{\text{UL}}(W4)))^2$).
2. **Null Hypothesis ($H_0$)**: Single blackbody star $F_\nu(\lambda; T_\star, \Omega_\star) = \Omega_\star B_\nu(\lambda, T_\star)$, $T_\star \in [3200, 8000]$ K. (To eliminate systematic $H^-$ opacity / bandpass-mismatch residuals without tuning on anomalies, we compute a frozen empirical per-band photospheric correction factor $c_\lambda$ from the clean median photosphere; we also compare against raw uncorrected blackbody in `ASSUMPTIONS.md` and nulls.)
3. **Alternative Hypothesis ($H_1$)**: Star + partial Dyson shell with covering factor $\gamma \in [10^{-4}, 0.85]$ and equilibrium temperature $T_{\text{shell}} \in [150, 600]$ K:
   $$F_\nu(\lambda) = \Omega_\star \left[ (1 - \gamma) B_\nu(\lambda, T_\star) + \gamma \left(\frac{T_\star}{T_{\text{shell}}}\right)^4 B_\nu(\lambda, T_{\text{shell}}) \right]$$
4. Fit both $H_0$ and $H_1$ by multi-start bounded nonlinear least squares in $\log_{10} F_\nu$ space (equivalent to magnitude space with quadrature error floor).
5. Compute $\Delta\chi^2 = \chi^2_{H_0} - \chi^2_{H_1}$, $\Delta\text{BIC} = \Delta\chi^2 - 2\ln N_{\text{bands}}$, and $\chi^2_{\text{red}, H_1} = \chi^2_{H_1} / (N_{\text{bands}} - 4)$.
6. **Frozen Model B Detection Gate**:
   - `W3_detected` (never fit excess on upper-limit W3!)
   - $\Delta\text{BIC} \ge 20.0$
   - $\hat{\gamma} \ge 0.005$
   - $150.0 \le \hat{T}_{\text{shell}} \le 600.0$ K
   - $\chi^2_{\text{red}, H_1} \le 5.0$

### Model C — Multi-Layer Astrometric, Photometric & Astrophysical Contamination Veto
A candidate passes Model C (`model_c_pass`) iff ALL layers pass:
- **C1 (Astrometric Binarity / Multiplicity)**:
  - `ruwe <= 1.4`
  - `non_single_star == 0`
  - `ipd_frac_multi_peak <= 2`
  - `duplicated_source == False`
  - `astrometric_excess_noise <= 0.5` mas OR `astrometric_excess_noise_sig <= 5.0`
- **C2 (Photometric Quality & Extended/Artifact Veto)**:
  - `cc_flags[:3] == '000'` (clean W1, W2, W3; and if W4 used, `cc_flags[3] == '0'`)
  - `ext_flag == 0` (point source in WISE/2MASS)
  - `aw_ph_qual[2] in {'A','B','C'}` (real W3 detection, not upper limit `U`)
  - `aw_n_neighbours == 1` and `aw_n_mates == 0` (unique Gaia-AllWISE cross-match)
  - Gaia BP/RP excess factor consistency (Riello et al. 2021): $|C^*| \le 5 \sigma_{C^*}(G)$
  - 2MASS quality: `tm_ph_qual == 'AAA'` (or at least `K_s` in `{'A','B'}`)
- **C3 (Galactic Plane / IRSA AllWISE PSF & Blend / SIMBAD Astrophysical Veto)**:
  - Applied to all candidates surviving A & B & C1 & C2:
    1. Query **IRSA AllWISE** (`allwise_p3as_psd`) at candidate coordinates (3" radius): veto if `nb > 1` (blended neighbor), `w3rchi2 > 5.0` (poor W3 PSF / cirrus / extended background), or `w3snr < 3.0`.
    2. Query **SIMBAD TAP** (`https://simbad.harvard.edu/simbad/sim-tap/sync`) within 10": veto known YSOs / pre-MS / T Tauri (`Y*O`, `Y*?`, `TT*`, `Or*`, `Ae*`, `Be*`), known binaries / active variables (`**`, `SB*`, `EB*`, `RS*`, `BY*`, `Al*`, `bL*`), giants/AGB/LPV (`RG*`, `AB*`, `LP*`, `Mi*`), nebulae/galaxies (`PN`, `HII`, `G`, `AGN`, `QSO`), and flag known debris-disk / Vega-like stars for explicit disclosure.
    3. Flag low Galactic latitude $|b| < 10^\circ$ (high IR cirrus / background confusion risk).

---

## 4. Pre-Unblinding Swarm Verification Gates

Before downloading or scoring ANY real target star:
1. **Synthetic Partial-Dyson-Shell Injections** ($N = 2,500$):
   - Host FGK stars drawn across $T_\star \in [3900, 6800]$ K, $d \in [10, 100]$ pc, with realistic photometric errors, W4 upper-limit censoring, and empirical photospheric dispersion.
   - Shell parameters: $\gamma \in [0.01, 0.50]$ (log-uniform), $T_{\text{shell}} \in [150, 500]$ K (uniform).
   - **Pass Gate**:
     - Recovery rate in detectable regime ($\gamma \ge 0.03$, $T_{\text{shell}} \in [200, 500]$ K): Model A $\ge 85\%$, Model B $\ge 85\%$, Joint (A & B) $\ge 80\%$.
     - Model B parameter recovery on detected injections: median $|\log_{10}(\hat{\gamma}/\gamma)| \le 0.20$ dex, median $|\hat{T}_{\text{shell}} - T_{\text{shell}}| \le 45$ K.
2. **Adversarial Null Controls** ($N = 3,000$):
   - $N = 1,000$ clean single FGK photospheres (with realistic noise + W4 upper-limit censoring): Joint (A & B & C) FPR $\le 0.5\%$.
   - $N = 1,000$ scrambled-photometry nulls (W3/W4 shuffled across stars): Joint (A & B & C) FPR logged (quantifies color-mismatch rejection).
   - $N = 500$ unresolved FGK + M-dwarf binary companions (flux-added across all 9 bands + elevated RUWE/IPD): Joint (A & B & C) FPR $\le 1.0\%$.
   - $N = 500$ W3/W4 upper-limit (`U`) + artifact (`cc_flags != '0000'`, `ext_flag > 0`) nulls: Joint (A & B & C) FPR $= 0.0\%$.

---

## 5. Joint Survivor Definition & Reporting
- **Primary Unblinded Candidates**: Stars in the 100 pc FGK main-sequence sample passing `Model A AND Model B AND Model C1 AND Model C2`, then individually vetted through `Model C3` (IRSA AllWISE PSF/blend + SIMBAD cross-match).
- Every stage's exact counts, survival fractions, and individual vetted survivor properties will be reported in `STATUS.md` and critiqued in `GRIEF.md`.


---

## Post-Freeze Errata & Operational Clarifications (Recorded Transparently Post-R1 Audit)
*(Original Sections 1–5 above remain untouched from pre-unblinding commit `8f9cc85`.)*

1. **TAP Mirror:** ESA Gaia TAP (`gea.esac.esa.int`) returned HTTP 503 overload during execution; data were fetched from Caltech/IPAC IRSA TAP (`gaia_dr3_source` + `gaia_dr3_allwise_best_neighbour` + `allwise_p3as_psd`) using the identical selection cuts.
2. **2MASS Photometric Quality Proxy (MINOR #2):** Because IRSA `allwise_p3as_psd` does not carry the 2MASS `ph_qual` string, `src/fetch_data.py` derives `tm_ph_qual` from actual 2MASS uncertainties (`A` if $\sigma \le 0.10$, `B` if $\le 0.15$, `C` if $\le 0.20$, `U` otherwise) and `src/model_c.py` enforces finite `ks_msigcom <= 0.10` mag in `c2_tmass_pass`.
3. **IRSA C3 Active-Deblending (`na > 0`) & Fail-Closed SIMBAD (MINOR #3):** Model C3 additionally vetoes actively deblended AllWISE sources (`na > 0`, included in the searchable denominator $N_{\text{clean}} = 19{,}804$), and SIMBAD TAP network exceptions fail closed (`simbad_pass = False`).
4. **Searchable Denominator & Real-Star Completeness (FATAL #1):** Occurrence upper limits are computed strictly as $\text{UL}_{95}(\gamma, T_{\text{shell}}) = -\ln(0.05) / (N_{\text{clean}} \cdot \epsilon_{AB}(\gamma, T_{\text{shell}}))$ using $N_{\text{clean, C1+C2+IRSA}} = 19{,}804$ and real-star injection completeness $\epsilon_{AB}(\gamma, T_{\text{shell}})$, never the unvetoed $N_{\text{MS}} = 44{,}080$.
