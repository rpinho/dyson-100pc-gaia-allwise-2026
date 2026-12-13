# GRIEF.md — Harsh Referee Critique of Our Own 100 pc FGK Dyson-Sphere Search

Attacking our own null result (**0 / 19,804 searchable clean FGK main-sequence stars** passing C1+C2+IRSA C3 within 100 pc; completeness-corrected 95% Poisson upper limit **$f_{\text{Dyson}} < 1.51\text{–}1.54 \times 10^{-4}$** for $\gamma \ge 0.01, T_{\text{shell}} \in [150, 600]$ K, and **$2.95\text{–}4.69 \times 10^{-4}$** at the $\gamma = 0.005$ threshold boundary) as the harshest referee would:

---

## Critique 1: Catalog Attrition & Searchable Denominator (53,850 $\to$ 44,080 $\to$ 19,804)
- **Attack:** Only 19,804 of the 44,080 FGK main-sequence stars (44.9%) survive Model C1 (astrometric binarity), Model C2 (AllWISE artifacts/extended/Riello $C^*$/2MASS $K_s \le 0.10$ mag), and Model C3 IRSA PSF/blend (`nb <= 1`, `na == 0`, `w3rchi2 <= 5.0`, `w3snr >= 3.0`). Furthermore, switching from overloaded ESA Gaia TAP (HTTP 503) to IRSA TAP (`allwise_p3as_psd`) lost 8,473 / 53,850 (15.7%) stars to missing 2MASS photometry or `r_2mass > 2.0''` (primarily high-proper-motion nearby stars with $\mu > 200$ mas/yr).
- **Honest Accounting:** Any star failing C1, C2, or IRSA C3 is unconditionally vetoed even if it hosted a real Dyson sphere. Our R1 draft mistakenly divided $-\ln(0.05)$ by 44,080 (overstating the bound by >2.2x). We now compute $N_{\text{clean, C1+C2+IRSA}} = 19{,}804$ (and 17,441 at $|b| \ge 10^\circ$) and multiply by real-star injection completeness $\epsilon_{AB}(\gamma, T_{\text{shell}})$ to obtain $N_{\text{eff}}$. High-proper-motion nearby stars ($d \lesssim 20$ pc) remain under-represented and require proper-motion-propagated 2MASS `fp_psc` cross-matching for 100% volume completeness.

## Critique 2: Temperature-Independent `phot_corr` & Bright-Star WISE Saturation (MINOR #4)
- **Attack:** Model B calibrates a single scalar 10-band photospheric correction vector `phot_corr` across the entire FGK range $0.45 \le (BP-RP)_0 \le 1.85$. While G and early-K stars fit cleanly (median $\chi^2_{\text{red}, H_0} \approx 0.68\text{–}0.93$, $<0.7\%$ failing $\chi^2_{\text{red}, H_1} > 5.0$), spectral-type-dependent $H^-$ and molecular-band residuals inflate $\chi^2_{\text{red}}$ at both edges:
  - F stars ($0.45 \le (BP-RP)_0 < 0.75$): median $\chi^2_{\text{red}, H_0} = 1.93$, **10.71%** rejected by $\chi^2_{\text{red}, H_1} > 5.0$.
  - Late-K stars ($1.45 < (BP-RP)_0 \le 1.85$): median $\chi^2_{\text{red}, H_0} = 2.25$, **10.03%** rejected by $\chi^2_{\text{red}, H_1} > 5.0$.
  - Bright stars ($G < 8.0$, $W1 \lesssim 7\text{–}8$ mag): **20.15%** rejected by $\chi^2_{\text{red}, H_1} > 5.0$ due to AllWISE W1/W2 detector saturation (e.g., `1418718308795145344` at $G=8.22$ and `1408252637429693696` at $G=7.92$).
- **Impact & Mitigation:** Injecting partial Dyson shells directly onto 400 real clean stars (`results/unblinded_summary.json`) automatically propagates this spectral-edge and bright-star loss into $\epsilon_{AB}(\gamma, T_{\text{shell}})$ (yielding 98.5%–100.0% completeness for $\gamma \ge 0.01$ and 32.25%–51.25% at $\gamma = 0.005$). A future bright-star or spectral-edge search should use a $(BP-RP)_0$-dependent photospheric template and mask saturated W1/W2 bands.

## Critique 3: Sub-Threshold Boundary Sensitivity ($\hat{\gamma} \in [0.0014, 0.0043]$)
- **Attack:** Right at the frozen boundary $\gamma = 0.005$, real-star completeness drops to 32.25%–51.25% because ~50% of noisy real-star estimates scatter below the hard $\hat{\gamma} \ge 0.005$ cut, and 10 real clean C1+C2+IRSA stars sit just below $\gamma = 0.005$ ($\hat{\gamma} = 0.0014\text{–}0.0043$, $\Delta\text{BIC} = 43.7\text{–}375.4$, $\chi^2_{\text{red}} = 0.11\text{–}2.88$, $\hat{T}_{\text{shell}} = 155\text{–}290$ K).
- **Honest Audit:** Of those 10 sub-threshold stars:
  - 4 sit directly in the Galactic plane ($|b| < 5^\circ$: `466192968840655616`, `2074703365587377536`, `4281805420263719040`, `2066466133709268480`) where WISE W3/W4 Galactic IR cirrus confusion is high.
  - 2 are young/active K dwarfs (`1RXS J002012.0-341630` X-ray `K5e`, `TYC 700-548-1` `Em*` K3) — classic warm debris-disk hosts.
  - 4 high-latitude stars (`6038474914382460416`, `3025527559197406336`, `4824320438981225856`, `6697978996781266304`) have $\hat{\gamma} = 0.0014\text{–}0.0025$ — consistent with rare warm debris disks or faint background galaxy alignments within the 6.5"–12" WISE beam.

## Critique 4: Operational Veto Clarifications (`tm_ph_qual`, `na > 0`, Fail-Closed SIMBAD)
- **Disclosure:** IRSA `allwise_p3as_psd` omits the 2MASS `ph_qual` string; we therefore enforce finite `ks_msigcom <= 0.10` mag in `c2_tmass_pass` (vetoing 41 `NaN` and 84 noisy $>0.10$ mag $K_s$ stars). Model C3 also vetoes actively deblended AllWISE sources (`na > 0`, 1,393/44,080 stars, included in $N_{\text{clean}} = 19{,}804$) and fails closed on SIMBAD TAP network errors.

## Critique 5: Complete Optical Obscuration ($\gamma \to 1$), Cold Shells ($T < 150$ K), & Warm Debris-Disk Degeneracy
- **Attack:** Dyson spheres with $\gamma \gtrsim 0.85$ dim the host star out of our MS band ($|M_{G,0} - M_{G,\text{MS}}| \le 1.25$ mag), and cold shells ($T < 120$ K) peak longward of W4 ($22\,\mu$m). Furthermore, as proved by counterexample in `ASSUMPTIONS.md` (200/200 warm debris disks with $\lambda_0 \ge 20\,\mu$m pass Joint A & B & C with median $\chi^2_{\text{red}} = 0.405$), $0.5\text{–}22\,\mu$m broadband photometry cannot separate warm dust from a partial Dyson sphere without JWST MIRI spectroscopy or ALMA sub-mm imaging.
