"""Run frozen Models A, B, and C on the real 100 pc FGK Gaia+AllWISE+2MASS dataset."""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2

from src.model_a import ColorLocus, fit_color_locus, score_model_a
from src.model_b import calibrate_photospheric_correction, score_model_b
from src.model_c import (
    query_irsa_allwise_vetting,
    query_simbad_vetting,
    score_irsa_c3_catalog,
    score_model_c_catalog,
)
from src.physics import (
    A_OVER_AG,
    BANDS,
    F0_JY,
    LAMBDA_M,
    MAG_COLS,
    compute_dereddened_table,
    flux_jy_to_mag,
    mag_to_flux_jy,
    planck_bnu_jy_sr,
)


def compute_poisson_ul95(n_clean: int, completeness: float, n_obs: int = 0) -> dict:
    """Compute completeness-corrected 95% CL Poisson occurrence upper limit on searchable stars.

    Strictly requires n_clean > 0 and 0 < completeness <= 1.0, returning:
      n_eff = n_clean * completeness
      ul95  = 0.5 * chi2.ppf(0.95, 2 * (n_obs + 1)) / n_eff
    (For n_obs = 0, 0.5 * chi2.ppf(0.95, 2) = -ln(0.05) = 2.99573227.)
    """
    if n_clean <= 0:
        raise ValueError(f"n_clean must be positive, got {n_clean}")
    if not (0.0 < completeness <= 1.0):
        raise ValueError(f"completeness must be in (0, 1], got {completeness}")
    n_eff = float(n_clean) * float(completeness)
    numerator = 0.5 * float(chi2.ppf(0.95, 2 * (n_obs + 1)))
    return {
        "n_clean": int(n_clean),
        "completeness": float(completeness),
        "n_eff": float(n_eff),
        "n_obs": int(n_obs),
        "ul95": float(numerator / n_eff),
    }


def measure_real_star_completeness(
    df_clean: pd.DataFrame,
    locus: ColorLocus,
    phot_corr: np.ndarray,
    n_clean_total: int,
    n_stars: int = 400,
    seed: int = 20261213,
) -> list[dict]:
    """Inject partial Dyson shells directly onto real C1+C2+IRSA-clean stars to measure completeness."""
    rng = np.random.default_rng(seed)
    n_draw = min(n_stars, len(df_clean))
    idx = rng.choice(len(df_clean), size=n_draw, replace=False)
    base = df_clean.iloc[idx].copy().reset_index(drop=True)

    # Extract real dereddened fluxes and anchor Omega_star at Ks using each star's H0 T_star
    ag = base["ag_used"].to_numpy(dtype=float)
    t_star = np.clip(pd.to_numeric(base["b_tstar_k"], errors="coerce").fillna(5500.0).to_numpy(dtype=float), 3500.0, 7200.0)
    f_obs_0 = np.column_stack([
        mag_to_flux_jy(base[f"{b}_0"].to_numpy(dtype=float), F0_JY[j])
        for j, b in enumerate(BANDS)
    ])
    b_ks = planck_bnu_jy_sr(LAMBDA_M[5], t_star)
    omega_star = f_obs_0[:, 5] / np.maximum(phot_corr[5] * b_ks, 1e-300)

    w4_det_orig = base["w4_detected"].to_numpy(dtype=bool)
    w4_ul_mag_orig = base["w4mpro"].to_numpy(dtype=float)
    phq_orig = base["aw_ph_qual"].astype(str).to_numpy()

    gammas = (0.005, 0.01, 0.03, 0.10)
    t_shells = (150.0, 200.0, 300.0, 500.0, 600.0)
    results = []

    for gamma in gammas:
        for t_sh in t_shells:
            b_shell = planck_bnu_jy_sr(LAMBDA_M, t_sh)  # (10,)
            shell_flux = (gamma * omega_star * ((t_star / t_sh) ** 4))[:, None] * b_shell[None, :]
            # For stars with W4 upper limit, estimate photospheric W4 from star blackbody before adding shell
            f_star_w4 = omega_star * phot_corr[9] * planck_bnu_jy_sr(LAMBDA_M[9], t_star)
            f_base = f_obs_0.copy()
            f_base[~w4_det_orig, 9] = f_star_w4[~w4_det_orig]

            f_inj_0 = (1.0 - gamma) * f_base + shell_flux
            m_inj_obs = flux_jy_to_mag(f_inj_0, F0_JY[None, :]) + ag[:, None] * A_OVER_AG[None, :]

            df_inj = base.copy()
            for j, b in enumerate(BANDS):
                df_inj[MAG_COLS[b]] = m_inj_obs[:, j]
            df_inj["bp_rp"] = df_inj["phot_bp_mean_mag"] - df_inj["phot_rp_mean_mag"]

            # Update W4 detection status if injected shell pushes W4 brighter than AllWISE ~8.3 mag limit
            becomes_w4_det = (~w4_det_orig) & (m_inj_obs[:, 9] < np.minimum(w4_ul_mag_orig, 8.3))
            new_phq = np.array(phq_orig, dtype=object, copy=True)
            new_w4_err = pd.to_numeric(df_inj["w4mpro_error"], errors="coerce").to_numpy(dtype=float, copy=True)
            for k in np.where(becomes_w4_det)[0]:
                new_phq[k] = new_phq[k][:3] + "A"
                new_w4_err[k] = float(np.clip(0.03 + 0.05 * (10.0 ** (0.4 * (m_inj_obs[k, 9] - 6.5))), 0.03, 0.20))
            # If still undetected in W4, restore original upper-limit mag and NaN error
            still_w4_ul = (~w4_det_orig) & (~becomes_w4_det)
            df_inj.loc[still_w4_ul, "w4mpro"] = w4_ul_mag_orig[still_w4_ul]
            new_w4_err[still_w4_ul] = np.nan
            df_inj["aw_ph_qual"] = new_phq
            df_inj["w4mpro_error"] = new_w4_err

            df_inj = compute_dereddened_table(df_inj)
            ra = score_model_a(df_inj, locus)["model_a_pass"].to_numpy(dtype=bool)
            rb = score_model_b(df_inj, phot_corr=phot_corr, force_polish_all=False)["model_b_pass"].to_numpy(dtype=bool)
            comp_a = float(ra.mean())
            comp_b = float(rb.mean())
            comp_ab = float((ra & rb).mean())

            ul_info = compute_poisson_ul95(n_clean_total, max(comp_ab, 1e-6), n_obs=0)
            results.append({
                "gamma": float(gamma),
                "tshell_k": float(t_sh),
                "n_real_stars_injected": int(n_draw),
                "comp_model_a": round(comp_a, 4),
                "comp_model_b": round(comp_b, 4),
                "comp_joint_ab": round(comp_ab, 4),
                "n_eff": round(ul_info["n_eff"], 1),
                "ul95": float(ul_info["ul95"]),
            })
    return results


def run_unblinded_analysis(
    raw_csv: Path,
    results_dir: Path,
    run_external_c3: bool = True,
    run_completeness_grid: bool = True,
) -> dict:
    """Execute frozen pipeline on real 100 pc FGK catalog and save full vetting outputs."""
    results_dir.mkdir(parents=True, exist_ok=True)
    df_raw = pd.read_csv(raw_csv, low_memory=False)
    n_raw = len(df_raw)

    # Deduplicate by source_id if any join multiplicity occurred (keep closest AllWISE match)
    df_raw = df_raw.sort_values(["source_id", "aw_dist_arcsec", "tm_dist_arcsec"]).drop_duplicates(
        subset=["source_id"], keep="first"
    ).reset_index(drop=True)
    n_unique = len(df_raw)

    df = compute_dereddened_table(df_raw)
    df_ms = df.loc[df["in_fgk_ms"]].copy().reset_index(drop=True)
    n_ms = len(df_ms)

    # Fit Model A empirical color locus & Model B empirical photospheric correction on clean MS stars
    locus = fit_color_locus(df_ms)
    phot_corr = calibrate_photospheric_correction(df_ms, max_stars=1000, seed=42)

    # Score all 3 independent models + full-catalog IRSA C3 on the full MS sample
    res_a = score_model_a(df_ms, locus)
    res_b = score_model_b(df_ms, phot_corr=phot_corr, force_polish_all=False, grid_dchi2_trigger=10.0)
    res_c = score_model_c_catalog(df_ms)
    res_irsa_all = score_irsa_c3_catalog(df_ms)

    full = pd.concat([df_ms, res_a, res_b, res_c, res_irsa_all], axis=1)

    # Searchable clean denominators (FATAL #1 fix: exclude stars unconditionally vetoed by C1/C2/IRSA C3)
    m_c1 = full["c1_pass"].to_numpy(dtype=bool)
    m_c2 = full["c2_pass"].to_numpy(dtype=bool)
    m_c12 = full["model_c_catalog_pass"].to_numpy(dtype=bool)
    m_irsa_all = full["c3_irsa_catalog_pass"].to_numpy(dtype=bool)
    m_clean_searchable = m_c12 & m_irsa_all
    n_clean_searchable = int(m_clean_searchable.sum())

    # Joint survivor masks
    m_a = full["model_a_pass"].to_numpy(dtype=bool)
    m_b = full["model_b_pass"].to_numpy(dtype=bool)
    m_ab = m_a & m_b
    m_abc12 = m_ab & m_c12

    candidates = full.loc[m_abc12].copy().sort_values("b_delta_bic", ascending=False).reset_index(drop=True)

    # Run external C3 vetting (IRSA AllWISE PSF/blend + SIMBAD TAP) on all A & B & C1 & C2 survivors
    if run_external_c3 and len(candidates) > 0:
        irsa_df = query_irsa_allwise_vetting(candidates)
        irsa_new_cols = ["source_id"] + [c for c in irsa_df.columns if c not in candidates.columns]
        simbad_df = query_simbad_vetting(candidates, radius_arcsec=10.0)
        candidates = candidates.merge(irsa_df[irsa_new_cols], on="source_id", how="left")
        candidates = candidates.merge(simbad_df, on="source_id", how="left")
        candidates["c3_pass"] = candidates["irsa_pass"].fillna(False) & candidates["simbad_pass"].fillna(False)
        candidates["final_unvetoed_survivor"] = candidates["c3_pass"]
    else:
        candidates["irsa_pass"] = True
        candidates["irsa_veto_reason"] = "skipped"
        candidates["simbad_main_id"] = ""
        candidates["simbad_otype"] = ""
        candidates["simbad_sp_type"] = ""
        candidates["simbad_pass"] = True
        candidates["simbad_category"] = "skipped"
        candidates["c3_pass"] = True
        candidates["final_unvetoed_survivor"] = True

    # Real-star completeness grid on C1+C2+IRSA-clean stars (FATAL #1 fix)
    completeness_grid = []
    if run_completeness_grid and n_clean_searchable > 0:
        completeness_grid = measure_real_star_completeness(
            full.loc[m_clean_searchable],
            locus=locus,
            phot_corr=phot_corr,
            n_clean_total=n_clean_searchable,
            n_stars=400,
            seed=20261213,
        )

    # Save candidate vetting table
    keep_cols = [
        "source_id", "ra", "dec", "l", "b", "dist_pc", "phot_g_mean_mag", "bp_rp_0", "m_g_0",
        "ruwe", "non_single_star", "ipd_frac_multi_peak", "allwise_designation",
        "w1mpro", "w3mpro", "w3mpro_error", "w4mpro", "w4mpro_error", "aw_ph_qual", "cc_flags", "ext_flag",
        "a_delta_w1_w3", "a_z_w3", "a_z_ks_w3", "a_delta_w1_w4", "a_z_w4",
        "b_delta_bic", "b_chi2_red_h1", "b_tstar_k", "b_gamma", "b_tshell_k",
        "c_low_gal_b", "w3snr", "w4snr", "w3rchi2", "w4rchi2", "nb", "na", "irsa_pass", "irsa_veto_reason",
        "simbad_main_id", "simbad_otype", "simbad_sp_type", "simbad_sep_arcsec", "simbad_pass", "simbad_category",
        "final_unvetoed_survivor",
    ]
    keep_cols = [c for c in keep_cols if c in candidates.columns]
    candidates[keep_cols].to_csv(results_dir / "candidates_vetted.csv", index=False)

    # Summarize headline completeness-corrected 95% Poisson upper limits
    ul_ge_001 = [r["ul95"] for r in completeness_grid if r["gamma"] >= 0.01]
    ul_at_0005 = [r["ul95"] for r in completeness_grid if r["gamma"] == 0.005]

    summary = {
        "n_raw_rows": int(n_raw),
        "n_unique_sources": int(n_unique),
        "n_fgk_main_sequence": int(n_ms),
        "n_w3_detected_ms": int(full["w3_detected"].sum()),
        "n_w4_detected_ms": int(full["w4_detected"].sum()),
        "searchable_denominators": {
            "n_c1_pass": int(m_c1.sum()),
            "n_c2_pass": int(m_c2.sum()),
            "n_clean_c1_c2": int(m_c12.sum()),
            "n_clean_c1_c2_irsa": n_clean_searchable,
            "n_clean_c1_c2_irsa_high_gal_b": int((m_clean_searchable & (~full["c_low_gal_b"].to_numpy(dtype=bool))).sum()),
            "unadjusted_ul95_on_n_clean": compute_poisson_ul95(n_clean_searchable, 1.0, n_obs=0)["ul95"] if n_clean_searchable > 0 else np.nan,
            "ul95_range_gamma_ge_0p01_T150_600K": [min(ul_ge_001), max(ul_ge_001)] if ul_ge_001 else [],
            "ul95_range_gamma_eq_0p005_T150_600K": [min(ul_at_0005), max(ul_at_0005)] if ul_at_0005 else [],
        },
        "phot_corr_model_b": {b: round(float(v), 5) for b, v in zip(BANDS, phot_corr)},
        "counts": {
            "model_a_pass": int(m_a.sum()),
            "model_b_pass": int(m_b.sum()),
            "joint_a_and_b": int(m_ab.sum()),
            "c1_astrometric_pass_on_ab": int((m_ab & m_c1).sum()),
            "c2_photometric_pass_on_ab": int((m_ab & m_c2).sum()),
            "joint_a_b_c1_c2": int(m_abc12.sum()),
            "c3_irsa_pass": int(candidates["irsa_pass"].sum()) if len(candidates) > 0 else 0,
            "c3_simbad_pass": int(candidates["simbad_pass"].sum()) if len(candidates) > 0 else 0,
            "final_unvetoed_survivors": int(candidates["final_unvetoed_survivor"].sum()) if len(candidates) > 0 else 0,
            "final_unvetoed_high_gal_b": int((candidates["final_unvetoed_survivor"] & (~candidates["c_low_gal_b"])).sum()) if len(candidates) > 0 else 0,
        },
        "c3_veto_breakdown": {
            "irsa_reasons": candidates["irsa_veto_reason"].value_counts().to_dict() if len(candidates) > 0 else {},
            "simbad_categories": candidates["simbad_category"].value_counts().to_dict() if len(candidates) > 0 else {},
        },
        "real_star_completeness_grid": completeness_grid,
    }
    (results_dir / "unblinded_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


if __name__ == "__main__":
    s = run_unblinded_analysis(Path("data/gaia_100pc_fgk_raw.csv"), Path("results"), run_external_c3=True)
    print(json.dumps(s, indent=2))
