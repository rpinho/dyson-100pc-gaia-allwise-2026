"""Synthetic partial-Dyson-shell injection & adversarial null-control swarm."""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import pandas as pd

from src.model_a import fit_color_locus, score_model_a
from src.model_b import calibrate_photospheric_correction, score_model_b
from src.model_c import score_model_c_catalog
from src.physics import (
    A_OVER_AG,
    BANDS,
    ERR_COLS,
    F0_JY,
    LAMBDA_M,
    MAG_COLS,
    compute_dereddened_table,
    dyson_sed_jy,
    flux_jy_to_mag,
    modified_bb_disk_sed_jy,
    planck_bnu_jy_sr,
    solid_angle_star,
)


def _realistic_fgk_hosts(n: int, rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Draw volume-limited FGK host stars: T_star (K), R_star (R_sun), dist (pc), A_G (mag)."""
    # Skewed toward G/K stars as in the solar neighborhood
    t_star = rng.uniform(3950.0, 6750.0, size=n)
    r_star = np.clip((t_star / 5772.0) ** 0.88 * rng.normal(1.0, 0.05, size=n), 0.50, 1.80)
    # Volume-weighted distance in [10, 100] pc
    u = rng.uniform((10.0 / 100.0) ** 3, 1.0, size=n)
    dist_pc = 100.0 * (u ** (1.0 / 3.0))
    ag = np.clip(rng.exponential(0.025, size=n) * (dist_pc / 50.0), 0.0, 0.35)
    return t_star, r_star, dist_pc, ag


def _synthesize_catalog_from_fluxes(
    flux_jy: np.ndarray,
    dist_pc: np.ndarray,
    ag: np.ndarray,
    rng: np.random.Generator,
    ruwe_override: np.ndarray | None = None,
    cc_override: list[str] | None = None,
    ext_override: np.ndarray | None = None,
    force_w3_ul_mask: np.ndarray | None = None,
) -> pd.DataFrame:
    """Convert true dereddened flux densities (N, 10) into a realistic Gaia+2MASS+AllWISE table."""
    n = flux_jy.shape[0]
    true_mags_0 = flux_jy_to_mag(flux_jy, F0_JY[None, :])
    true_mags_obs = true_mags_0 + ag[:, None] * A_OVER_AG[None, :]

    # Realistic band-dependent photometric uncertainties (mag)
    errs = np.zeros((n, len(BANDS)), dtype=float)
    errs[:, 0:3] = 0.005  # Gaia G, BP, RP
    errs[:, 3:6] = rng.uniform(0.018, 0.032, size=(n, 3))  # 2MASS J, H, Ks
    errs[:, 6:8] = rng.uniform(0.020, 0.035, size=(n, 2))  # WISE W1, W2
    # W3 & W4 SNR scales strongly with brightness (AllWISE 5-sigma ~ 11.4 in W3, ~8.0 in W4)
    w3_m = true_mags_obs[:, 8]
    w4_m = true_mags_obs[:, 9]
    errs[:, 8] = np.clip(0.015 + 0.012 * (10.0 ** (0.4 * (w3_m - 9.0))), 0.015, 0.45)
    errs[:, 9] = np.clip(0.030 + 0.080 * (10.0 ** (0.4 * (w4_m - 6.5))), 0.030, 0.80)

    # Add realistic photometric + small intrinsic stellar scatter
    intrinsic_jit = np.array([0.008, 0.008, 0.008, 0.012, 0.012, 0.012, 0.015, 0.015, 0.025, 0.030])
    total_sig = np.sqrt(errs ** 2 + intrinsic_jit[None, :] ** 2)
    obs_mags = true_mags_obs + rng.normal(0.0, total_sig)

    # Assign realistic AllWISE ph_qual flags (including W4 upper-limit censoring!)
    w3_ul = (obs_mags[:, 8] > 12.2) | (errs[:, 8] > 0.35)
    if force_w3_ul_mask is not None:
        w3_ul = w3_ul | force_w3_ul_mask
    w4_ul = (obs_mags[:, 9] > 8.4) | (errs[:, 9] > 0.32)

    # When upper-limited ('U'), AllWISE reports a 95%-confidence bright upper limit (smaller mag)
    # and null error!
    obs_mags_out = obs_mags.copy()
    errs_out = errs.copy()
    obs_mags_out[w3_ul, 8] = np.minimum(obs_mags_out[w3_ul, 8], 11.8) - rng.uniform(0.3, 1.0, size=int(w3_ul.sum()))
    errs_out[w3_ul, 8] = np.nan
    obs_mags_out[w4_ul, 9] = np.minimum(obs_mags_out[w4_ul, 9], 8.3) - rng.uniform(0.3, 1.2, size=int(w4_ul.sum()))
    errs_out[w4_ul, 9] = np.nan

    ph_qual = []
    for i in range(n):
        q3 = "U" if w3_ul[i] else ("A" if errs[i, 8] < 0.11 else ("B" if errs[i, 8] < 0.25 else "C"))
        q4 = "U" if w4_ul[i] else ("A" if errs[i, 9] < 0.11 else "B")
        ph_qual.append(f"AA{q3}{q4}")

    plx = 1000.0 / dist_pc
    bp_rp = obs_mags_out[:, 1] - obs_mags_out[:, 2]
    # Riello et al. (2021) clean excess factor
    f_c = np.where(
        bp_rp < 0.5,
        1.154360 + 0.033772 * bp_rp + 0.032277 * (bp_rp ** 2),
        1.162004 + 0.011464 * bp_rp + 0.049255 * (bp_rp ** 2) - 0.005879 * (bp_rp ** 3),
    )
    exc_fac = f_c + rng.normal(0.0, 0.005, size=n)

    data = {
        "source_id": np.arange(1, n + 1, dtype=np.int64),
        "ra": rng.uniform(0.0, 360.0, size=n),
        "dec": np.degrees(np.arcsin(rng.uniform(-1.0, 1.0, size=n))),
        "b": rng.choice([-1.0, 1.0], size=n) * rng.uniform(15.0, 85.0, size=n),
        "parallax": plx,
        "parallax_error": plx * rng.uniform(0.002, 0.02, size=n),
        "parallax_over_error": rng.uniform(50.0, 500.0, size=n),
        "bp_rp": bp_rp,
        "phot_bp_rp_excess_factor": exc_fac,
        "ruwe": ruwe_override if ruwe_override is not None else rng.normal(1.02, 0.08, size=n).clip(0.8, 1.35),
        "ipd_frac_multi_peak": np.zeros(n, dtype=int),
        "astrometric_excess_noise": np.zeros(n, dtype=float),
        "astrometric_excess_noise_sig": np.zeros(n, dtype=float),
        "non_single_star": np.zeros(n, dtype=int),
        "duplicated_source": np.zeros(n, dtype=bool),
        "ag_gspphot": ag,
        "aw_n_neighbours": np.ones(n, dtype=int),
        "aw_n_mates": np.zeros(n, dtype=int),
        "cc_flags": cc_override if cc_override is not None else ["0000"] * n,
        "ext_flag": ext_override if ext_override is not None else np.zeros(n, dtype=int),
        "aw_ph_qual": ph_qual,
        "tm_ph_qual": ["AAA"] * n,
    }
    for j, b in enumerate(BANDS):
        data[MAG_COLS[b]] = obs_mags_out[:, j]
        ec = ERR_COLS[b]
        if ec is not None:
            data[ec] = errs_out[:, j]

    return compute_dereddened_table(pd.DataFrame(data))


def run_pre_unblinding_swarm(seed: int = 20261213, out_json: Path | None = None) -> dict:
    """Run >=2,500 partial-Dyson-shell injections + >=3,000 adversarial nulls BEFORE unblinding."""
    rng = np.random.default_rng(seed)

    # 0. Reference clean sample (N=2,000) used ONLY to fit the empirical Model A color locus
    #    and Model B photospheric correction (no leakage into test nulls/injections!)
    n_ref = 2000
    t_ref, r_ref, d_ref, ag_ref = _realistic_fgk_hosts(n_ref, rng)
    om_ref = solid_angle_star(r_ref, d_ref)
    f_ref = om_ref[:, None] * planck_bnu_jy_sr(LAMBDA_M[None, :], t_ref[:, None])
    df_ref = _synthesize_catalog_from_fluxes(f_ref, d_ref, ag_ref, rng)
    locus = fit_color_locus(df_ref)
    phot_corr = calibrate_photospheric_correction(df_ref)

    # 1. Synthetic Partial-Dyson-Shell Injections (N = 2,500)
    n_inj = 2500
    t_inj, r_inj, d_inj, ag_inj = _realistic_fgk_hosts(n_inj, rng)
    om_inj = solid_angle_star(r_inj, d_inj)
    gamma_true = 10.0 ** rng.uniform(np.log10(0.01), np.log10(0.50), size=n_inj)
    tshell_true = rng.uniform(150.0, 500.0, size=n_inj)
    f_inj = np.vstack([
        dyson_sed_jy(LAMBDA_M, float(t_inj[i]), float(om_inj[i]), float(gamma_true[i]), float(tshell_true[i]))
        for i in range(n_inj)
    ])
    df_inj = _synthesize_catalog_from_fluxes(f_inj, d_inj, ag_inj, rng)
    res_inj_a = score_model_a(df_inj, locus)
    res_inj_b = score_model_b(df_inj, phot_corr=phot_corr, force_polish_all=False)
    res_inj_c = score_model_c_catalog(df_inj)

    det_regime = (gamma_true >= 0.03) & (tshell_true >= 200.0) & (tshell_true <= 500.0)
    a_pass_inj = res_inj_a["model_a_pass"].to_numpy(dtype=bool)
    b_pass_inj = res_inj_b["model_b_pass"].to_numpy(dtype=bool)
    c_pass_inj = res_inj_c["model_c_catalog_pass"].to_numpy(dtype=bool)
    joint_inj = a_pass_inj & b_pass_inj & c_pass_inj

    rec_a_det = float(a_pass_inj[det_regime].mean())
    rec_b_det = float(b_pass_inj[det_regime].mean())
    rec_ab_det = float((a_pass_inj & b_pass_inj)[det_regime].mean())
    rec_abc_det = float(joint_inj[det_regime].mean())

    # Parameter recovery on Model B detections
    b_det_mask = b_pass_inj & np.isfinite(res_inj_b["b_gamma"].to_numpy())
    log_gam_err = np.abs(np.log10(res_inj_b["b_gamma"].to_numpy()[b_det_mask] / gamma_true[b_det_mask]))
    tsh_err = np.abs(res_inj_b["b_tshell_k"].to_numpy()[b_det_mask] - tshell_true[b_det_mask])
    med_log_gam_err = float(np.median(log_gam_err))
    med_tsh_err = float(np.median(tsh_err))

    # 2. Null Control Family 1: Clean single FGK photospheres (N = 1,000)
    n_null1 = 1000
    t_n1, r_n1, d_n1, ag_n1 = _realistic_fgk_hosts(n_null1, rng)
    f_n1 = solid_angle_star(r_n1, d_n1)[:, None] * planck_bnu_jy_sr(LAMBDA_M[None, :], t_n1[:, None])
    df_n1 = _synthesize_catalog_from_fluxes(f_n1, d_n1, ag_n1, rng)
    n1_a = score_model_a(df_n1, locus)["model_a_pass"].to_numpy(dtype=bool)
    n1_b = score_model_b(df_n1, phot_corr=phot_corr)["model_b_pass"].to_numpy(dtype=bool)
    n1_c = score_model_c_catalog(df_n1)["model_c_catalog_pass"].to_numpy(dtype=bool)
    fpr_clean_a = float(n1_a.mean())
    fpr_clean_b = float(n1_b.mean())
    fpr_clean_abc = float((n1_a & n1_b & n1_c).mean())

    # 3. Null Control Family 2: Scrambled-photometry nulls (N = 1,000)
    # Shuffle W3 & W4 across stars of similar G brightness (within +/- 0.5 mag)
    df_n2 = df_n1.copy()
    perm = rng.permutation(len(df_n2))
    # Sort by G and permute within blocks of 50 to create realistic brightness-matched mismatches
    order = np.argsort(df_n2["phot_g_mean_mag"].to_numpy())
    inv_order = np.argsort(order)
    w3_s = df_n2["w3mpro"].to_numpy()[order].copy()
    w3e_s = df_n2["w3mpro_error"].to_numpy()[order].copy()
    w4_s = df_n2["w4mpro"].to_numpy()[order].copy()
    w4e_s = df_n2["w4mpro_error"].to_numpy()[order].copy()
    phq_s = df_n2["aw_ph_qual"].to_numpy()[order].copy()
    for blk in range(0, len(order), 50):
        sl = slice(blk, min(blk + 50, len(order)))
        p = rng.permutation(sl.stop - sl.start)
        w3_s[sl] = w3_s[sl][p]
        w3e_s[sl] = w3e_s[sl][p]
        w4_s[sl] = w4_s[sl][p]
        w4e_s[sl] = w4e_s[sl][p]
        phq_s[sl] = phq_s[sl][p]
    df_n2["w3mpro"] = w3_s[inv_order]
    df_n2["w3mpro_error"] = w3e_s[inv_order]
    df_n2["w4mpro"] = w4_s[inv_order]
    df_n2["w4mpro_error"] = w4e_s[inv_order]
    df_n2["aw_ph_qual"] = phq_s[inv_order]
    df_n2 = compute_dereddened_table(df_n2)
    n2_a = score_model_a(df_n2, locus)["model_a_pass"].to_numpy(dtype=bool)
    n2_b = score_model_b(df_n2, phot_corr=phot_corr)["model_b_pass"].to_numpy(dtype=bool)
    n2_c = score_model_c_catalog(df_n2)["model_c_catalog_pass"].to_numpy(dtype=bool)
    fpr_scram_a = float(n2_a.mean())
    fpr_scram_b = float(n2_b.mean())
    fpr_scram_abc = float((n2_a & n2_b & n2_c).mean())

    # 4. Null Control Family 3: Unresolved FGK + M-dwarf binary companions (N = 500)
    n_null3 = 500
    t_p, r_p, d_b, ag_b = _realistic_fgk_hosts(n_null3, rng)
    t_m = rng.uniform(2600.0, 3600.0, size=n_null3)  # M0-M6 dwarf companion
    r_m = np.clip((t_m / 3800.0) ** 1.8 * 0.55, 0.12, 0.55)
    f_bin = (
        solid_angle_star(r_p, d_b)[:, None] * planck_bnu_jy_sr(LAMBDA_M[None, :], t_p[:, None])
        + solid_angle_star(r_m, d_b)[:, None] * planck_bnu_jy_sr(LAMBDA_M[None, :], t_m[:, None])
    )
    # Half have elevated RUWE (wide/intermediate binaries), half have clean RUWE (tight binaries)
    ruwe_bin = np.where(rng.random(n_null3) < 0.5, rng.uniform(1.45, 5.0, size=n_null3), rng.normal(1.05, 0.08, size=n_null3).clip(0.85, 1.35))
    df_n3 = _synthesize_catalog_from_fluxes(f_bin, d_b, ag_b, rng, ruwe_override=ruwe_bin)
    n3_a = score_model_a(df_n3, locus)["model_a_pass"].to_numpy(dtype=bool)
    n3_b = score_model_b(df_n3, phot_corr=phot_corr)["model_b_pass"].to_numpy(dtype=bool)
    n3_c = score_model_c_catalog(df_n3)["model_c_catalog_pass"].to_numpy(dtype=bool)
    fpr_bin_a = float(n3_a.mean())
    fpr_bin_b = float(n3_b.mean())
    fpr_bin_abc = float((n3_a & n3_b & n3_c).mean())

    # 5. Null Control Family 4: W3/W4 upper-limit ('U') & artifact (cc_flags / ext_flag) nulls (N = 500)
    n_null4 = 500
    t_n4, r_n4, d_n4, ag_n4 = _realistic_fgk_hosts(n_null4, rng)
    # Inject strong fake W3/W4 excess (as if background galaxy / artifact / bright upper limit)
    f_n4 = np.vstack([
        dyson_sed_jy(LAMBDA_M, float(t_n4[i]), float(solid_angle_star(r_n4[i], d_n4[i])), 0.15, 300.0)
        for i in range(n_null4)
    ])
    # Split into 3 artifact classes: 200 W3='U' upper limits, 150 cc_flags != '0000', 150 ext_flag > 0
    force_w3_ul = np.zeros(n_null4, dtype=bool)
    force_w3_ul[:200] = True
    cc_n4 = ["0000"] * n_null4
    for i in range(200, 350):
        cc_n4[i] = rng.choice(["00D0", "00H0", "00O0", "D000", "0P00"])
    ext_n4 = np.zeros(n_null4, dtype=int)
    ext_n4[350:] = rng.choice([1, 2, 3, 5], size=150)

    df_n4 = _synthesize_catalog_from_fluxes(
        f_n4, d_n4, ag_n4, rng, cc_override=cc_n4, ext_override=ext_n4, force_w3_ul_mask=force_w3_ul
    )
    n4_a = score_model_a(df_n4, locus)["model_a_pass"].to_numpy(dtype=bool)
    n4_b = score_model_b(df_n4, phot_corr=phot_corr)["model_b_pass"].to_numpy(dtype=bool)
    n4_c = score_model_c_catalog(df_n4)["model_c_catalog_pass"].to_numpy(dtype=bool)
    fpr_art_a = float(n4_a.mean())
    fpr_art_b = float(n4_b.mean())
    fpr_art_abc = float((n4_a & n4_b & n4_c).mean())

    # 6. Bonus diagnostic for ASSUMPTIONS.md: Warm debris-disk vs Dyson-shell SED degeneracy (N = 200)
    n_disk = 200
    t_dk, r_dk, d_dk, ag_dk = _realistic_fgk_hosts(n_disk, rng)
    om_dk = solid_angle_star(r_dk, d_dk)
    fir_dk = 10.0 ** rng.uniform(np.log10(0.01), np.log10(0.20), size=n_disk)
    tdust_dk = rng.uniform(180.0, 450.0, size=n_disk)
    f_dk = np.vstack([
        modified_bb_disk_sed_jy(LAMBDA_M, float(t_dk[i]), float(om_dk[i]), float(fir_dk[i]), float(tdust_dk[i]), lam0_um=100.0, beta=1.0)
        for i in range(n_disk)
    ])
    df_dk = _synthesize_catalog_from_fluxes(f_dk, d_dk, ag_dk, rng)
    dk_a = score_model_a(df_dk, locus)["model_a_pass"].to_numpy(dtype=bool)
    dk_b = score_model_b(df_dk, phot_corr=phot_corr)
    dk_c = score_model_c_catalog(df_dk)["model_c_catalog_pass"].to_numpy(dtype=bool)
    disk_mimic_rate = float((dk_a & dk_b["model_b_pass"].to_numpy(dtype=bool) & dk_c).mean())
    disk_med_chi2_red = float(np.nanmedian(dk_b["b_chi2_red_h1"].to_numpy()[dk_b["model_b_pass"].to_numpy(dtype=bool)])) if dk_b["model_b_pass"].any() else np.nan

    # Evaluate pre-registered pass gates (FREEZE.md Section 4)
    gates = {
        "gate_inj_model_a_ge_85pct": rec_a_det >= 0.85,
        "gate_inj_model_b_ge_85pct": rec_b_det >= 0.85,
        "gate_inj_joint_ab_ge_80pct": rec_ab_det >= 0.80,
        "gate_param_log_gamma_le_0.20": med_log_gam_err <= 0.20,
        "gate_param_tshell_le_45K": med_tsh_err <= 45.0,
        "gate_null_clean_fpr_le_0.5pct": fpr_clean_abc <= 0.005,
        "gate_null_binary_fpr_le_1.0pct": fpr_bin_abc <= 0.010,
        "gate_null_artifact_fpr_eq_0pct": fpr_art_abc == 0.0,
    }

    summary = {
        "seed": seed,
        "n_injections": n_inj,
        "n_injections_detectable_regime": int(det_regime.sum()),
        "injection_recovery": {
            "all_model_a": float(a_pass_inj.mean()),
            "all_model_b": float(b_pass_inj.mean()),
            "all_joint_abc": float(joint_inj.mean()),
            "det_regime_model_a": rec_a_det,
            "det_regime_model_b": rec_b_det,
            "det_regime_joint_ab": rec_ab_det,
            "det_regime_joint_abc": rec_abc_det,
            "median_abs_log10_gamma_err": med_log_gam_err,
            "median_abs_tshell_err_k": med_tsh_err,
        },
        "null_controls": {
            "n_total_nulls": n_null1 + len(df_n2) + n_null3 + n_null4,
            "clean_photosphere_n": n_null1,
            "clean_fpr_model_a": fpr_clean_a,
            "clean_fpr_model_b": fpr_clean_b,
            "clean_fpr_joint_abc": fpr_clean_abc,
            "scrambled_n": len(df_n2),
            "scrambled_fpr_model_a": fpr_scram_a,
            "scrambled_fpr_model_b": fpr_scram_b,
            "scrambled_fpr_joint_abc": fpr_scram_abc,
            "unresolved_mdwarf_binary_n": n_null3,
            "unresolved_mdwarf_binary_fpr_a": fpr_bin_a,
            "unresolved_mdwarf_binary_fpr_b": fpr_bin_b,
            "unresolved_mdwarf_binary_fpr_abc": fpr_bin_abc,
            "artifact_upper_limit_n": n_null4,
            "artifact_fpr_a": fpr_art_a,
            "artifact_fpr_b": fpr_art_b,
            "artifact_fpr_abc": fpr_art_abc,
        },
        "debris_disk_degeneracy_test": {
            "n_disks": n_disk,
            "disk_joint_abc_trigger_rate": disk_mimic_rate,
            "disk_median_chi2_red_h1": disk_med_chi2_red,
        },
        "gates": gates,
        "all_gates_passed": all(gates.values()),
    }
    if out_json is not None:
        out_json.parent.mkdir(parents=True, exist_ok=True)
        out_json.write_text(json.dumps(summary, indent=2) + "\n")
    return summary


if __name__ == "__main__":
    res = run_pre_unblinding_swarm(out_json=Path("results/swarm_controls.json"))
    print(json.dumps(res, indent=2))
