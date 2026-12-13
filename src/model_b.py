"""Model B: Two-component blackbody (star + partial Dyson shell, 150-600 K) SED fitter."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from src.physics import (
    BANDS,
    ERR_COLS,
    F0_JY,
    LAMBDA_M,
    SYS_ERR_MAG,
    dyson_sed_jy,
    mag_to_flux_jy,
    planck_bnu_jy_sr,
)


def _extract_sed_arrays(df: pd.DataFrame) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Extract dereddened flux densities (Jy), mag errors, detection mask, and W4 upper-limit flux."""
    n = len(df)
    mags = np.full((n, len(BANDS)), np.nan, dtype=float)
    errs = np.full((n, len(BANDS)), np.nan, dtype=float)
    for j, b in enumerate(BANDS):
        mags[:, j] = pd.to_numeric(df[f"{b}_0"], errors="coerce").to_numpy(dtype=float)
        ec = ERR_COLS[b]
        if ec is not None and ec in df.columns:
            e = pd.to_numeric(df[ec], errors="coerce").to_numpy(dtype=float)
            errs[:, j] = np.sqrt(np.where(np.isfinite(e) & (e > 0), e, 0.0) ** 2 + SYS_ERR_MAG[j] ** 2)
        else:
            errs[:, j] = SYS_ERR_MAG[j]

    flux_jy = mag_to_flux_jy(mags, F0_JY[None, :])
    det_mask = np.isfinite(mags) & np.isfinite(flux_jy) & (flux_jy > 0.0)

    # Enforce strict W3 and W4 ph_qual detection masks (never treat upper limits as detections!)
    w3_det = df["w3_detected"].to_numpy(dtype=bool)
    w4_det = df["w4_detected"].to_numpy(dtype=bool)
    det_mask[:, 8] &= w3_det
    det_mask[:, 9] &= w4_det

    # W4 upper-limit flux (used for one-sided censoring penalty when W4 is 'U' and finite)
    w4_ul_jy = np.where((~w4_det) & np.isfinite(flux_jy[:, 9]) & (flux_jy[:, 9] > 0.0), flux_jy[:, 9], np.nan)
    sig_logf = 0.4 * errs
    return flux_jy, sig_logf, det_mask, w4_ul_jy, w3_det


def calibrate_photospheric_correction(df: pd.DataFrame, max_stars: int = 800, seed: int = 42) -> np.ndarray:
    """Compute frozen empirical per-band photospheric correction c_lambda on clean stars.

    Normalizes c_Ks = 1.0 and caps extreme deviations; removes systematic H- opacity /
    bandpass-response offsets between real FGK atmospheres and ideal Planck blackbodies.
    """
    cc = df["cc_flags"].fillna("XXXX").astype(str)
    ext = pd.to_numeric(df["ext_flag"], errors="coerce").fillna(99)
    ruwe = pd.to_numeric(df["ruwe"], errors="coerce").fillna(99.0)
    clean = (
        df["w3_detected"].astype(bool)
        & (cc.str[:3] == "000")
        & (ext == 0)
        & (ruwe <= 1.4)
        & df["bp_rp_0"].between(0.45, 1.85)
    )
    sub = df.loc[clean]
    if len(sub) == 0:
        return np.ones(len(BANDS), dtype=float)
    if len(sub) > max_stars:
        rng = np.random.default_rng(seed)
        idx = rng.choice(len(sub), size=max_stars, replace=False)
        sub = sub.iloc[idx]

    flux_jy, sig_logf, det_mask, _, _ = _extract_sed_arrays(sub)
    t_grid = np.linspace(3400.0, 7200.0, 77)
    log_b_grid = np.log10(np.maximum(planck_bnu_jy_sr(LAMBDA_M[None, :], t_grid[:, None]), 1e-300))

    residuals = np.full_like(flux_jy, np.nan)
    for i in range(len(sub)):
        m = det_mask[i].copy()
        m[8] = False  # Do not use W3/W4 to fit photospheric T_star during calibration
        m[9] = False
        if m.sum() < 6:
            continue
        y = np.log10(flux_jy[i, m])
        w = 1.0 / (sig_logf[i, m] ** 2)
        w_sum = w.sum()
        diff = y[None, :] - log_b_grid[:, m]
        log_om = (diff * w[None, :]).sum(axis=1) / w_sum
        chi2 = (((diff - log_om[:, None]) ** 2) * w[None, :]).sum(axis=1)
        best = int(np.argmin(chi2))
        pred_logf = log_om[best] + log_b_grid[best]
        valid = det_mask[i]
        residuals[i, valid] = np.log10(flux_jy[i, valid]) - pred_logf[valid]

    med_res = np.nanmedian(residuals, axis=0)
    med_res = np.where(np.isfinite(med_res), med_res, 0.0)
    # Anchor at Ks (index 5)
    med_res = med_res - med_res[5]
    corr = 10.0 ** np.clip(med_res, -0.25, 0.25)
    return corr


def _fit_single_star_exact(
    flux_i: np.ndarray,
    sig_logf_i: np.ndarray,
    det_i: np.ndarray,
    w4_ul_i: float,
    t0_init: float,
    log_om0_init: float,
    gamma_init: float,
    tshell_init: float,
    phot_corr: np.ndarray,
) -> tuple[float, float, float, float, float, float, float, int]:
    """Exact bounded nonlinear least squares for H0 (star) and H1 (star + Dyson shell)."""
    idx = np.where(det_i)[0]
    n_bands = int(idx.size)
    if n_bands < 7:
        return np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, n_bands

    lam_obs = LAMBDA_M[idx]
    y_obs = np.log10(flux_i[idx])
    s_obs = sig_logf_i[idx]
    corr_obs = phot_corr[idx]
    has_w4_ul = np.isfinite(w4_ul_i) and (not det_i[9])

    # H0: single star [T_star, log10(Omega_star)]
    def res_h0(params: np.ndarray) -> np.ndarray:
        t_s, log_om = params
        f_mod = (10.0 ** log_om) * corr_obs * planck_bnu_jy_sr(lam_obs, t_s)
        r = (np.log10(np.maximum(f_mod, 1e-30)) - y_obs) / s_obs
        if has_w4_ul:
            f_w4 = (10.0 ** log_om) * phot_corr[9] * planck_bnu_jy_sr(LAMBDA_M[9], t_s)
            pen = max(0.0, (f_w4 - w4_ul_i) / (0.20 * w4_ul_i))
            return np.append(r, pen)
        return r

    r0 = least_squares(
        res_h0,
        x0=np.array([np.clip(t0_init, 3300.0, 7800.0), log_om0_init]),
        bounds=([3200.0, -25.0], [8000.0, -10.0]),
        max_nfev=60,
    )
    chi2_h0 = float(np.sum(r0.fun ** 2))
    t_star_h0, log_om_h0 = float(r0.x[0]), float(r0.x[1])

    # H1: star + partial Dyson shell [T_star, log10(Omega_star), log10(gamma), T_shell]
    def res_h1(params: np.ndarray) -> np.ndarray:
        t_s, log_om, log_g, t_sh = params
        gam = 10.0 ** log_g
        f_mod = dyson_sed_jy(lam_obs, t_s, 10.0 ** log_om, gam, t_sh, phot_corr=corr_obs)
        r = (np.log10(np.maximum(f_mod, 1e-30)) - y_obs) / s_obs
        if has_w4_ul:
            f_w4 = float(
                dyson_sed_jy(np.array([LAMBDA_M[9]]), t_s, 10.0 ** log_om, gam, t_sh, phot_corr=np.array([phot_corr[9]]))[0]
            )
            pen = max(0.0, (f_w4 - w4_ul_i) / (0.20 * w4_ul_i))
            return np.append(r, pen)
        return r

    # Multi-start from grid winner + canonical mid-temp start
    starts = [
        np.array([np.clip(t_star_h0, 3300.0, 7800.0), log_om_h0, np.clip(np.log10(max(gamma_init, 1e-4)), -3.9, -0.1), np.clip(tshell_init, 155.0, 595.0)]),
        np.array([np.clip(t_star_h0, 3300.0, 7800.0), log_om_h0, -1.5, 300.0]),
    ]
    best_r1 = None
    best_chi2_h1 = np.inf
    for x0 in starts:
        r1 = least_squares(
            res_h1,
            x0=x0,
            bounds=([3200.0, -25.0, -4.0, 150.0], [8000.0, -10.0, np.log10(0.85), 600.0]),
            max_nfev=120,
        )
        c1 = float(np.sum(r1.fun ** 2))
        if c1 < best_chi2_h1:
            best_chi2_h1 = c1
            best_r1 = r1

    assert best_r1 is not None
    t_star_h1 = float(best_r1.x[0])
    gamma_hat = float(10.0 ** best_r1.x[2])
    tshell_hat = float(best_r1.x[3])
    dchi2 = max(0.0, chi2_h0 - best_chi2_h1)
    dbic = dchi2 - 2.0 * np.log(n_bands)
    dof = max(n_bands - 4, 1)
    chi2_red_h1 = best_chi2_h1 / dof
    return chi2_h0, best_chi2_h1, dbic, chi2_red_h1, t_star_h1, gamma_hat, tshell_hat, n_bands


def score_model_b(
    df: pd.DataFrame,
    phot_corr: np.ndarray | None = None,
    force_polish_all: bool = False,
    grid_dchi2_trigger: float = 10.0,
) -> pd.DataFrame:
    """Run Model B across all stars using vectorized coarse grid + exact least-squares polish."""
    if phot_corr is None:
        phot_corr = np.ones(len(BANDS), dtype=float)
    else:
        phot_corr = np.asarray(phot_corr, dtype=float)

    n = len(df)
    flux_jy, sig_logf, det_mask, w4_ul_jy, w3_det = _extract_sed_arrays(df)

    # Step 1: Vectorized H0 grid over T_star
    t_grid = np.linspace(3300.0, 7600.0, 44)  # 100 K steps
    b_star_grid = planck_bnu_jy_sr(LAMBDA_M[None, :], t_grid[:, None]) * phot_corr[None, :]  # (T, 10)
    log_b_star = np.log10(np.maximum(b_star_grid, 1e-300))

    # Precompute shell templates for coarse H1 grid
    tsh_grid = np.array([160.0, 200.0, 250.0, 300.0, 360.0, 430.0, 520.0, 590.0])
    gam_grid = np.array([0.004, 0.012, 0.035, 0.10, 0.25, 0.50])
    b_shell_grid = planck_bnu_jy_sr(LAMBDA_M[None, :], tsh_grid[:, None])  # (S, 10)

    chi2_h0_arr = np.full(n, np.nan)
    chi2_h1_arr = np.full(n, np.nan)
    dbic_arr = np.full(n, np.nan)
    chi2_red_arr = np.full(n, np.nan)
    tstar_arr = np.full(n, np.nan)
    gamma_arr = np.full(n, np.nan)
    tshell_arr = np.full(n, np.nan)
    nbands_arr = np.zeros(n, dtype=int)

    # Process in chunks of 2000 for low memory footprint
    chunk_size = 2000
    for start in range(0, n, chunk_size):
        end = min(start + chunk_size, n)
        fl = flux_jy[start:end]
        sl = sig_logf[start:end]
        dm = det_mask[start:end]
        w4u = w4_ul_jy[start:end]
        w3d = w3_det[start:end]

        log_f = np.where(dm, np.log10(np.maximum(fl, 1e-30)), 0.0)
        w = np.where(dm, 1.0 / (sl ** 2), 0.0)  # (C, 10)
        w_sum = np.maximum(w.sum(axis=1), 1e-30)  # (C,)

        # Vectorized H0 evaluation: (C, T, 10)
        diff0 = log_f[:, None, :] - log_b_star[None, :, :]
        log_om0 = (diff0 * w[:, None, :]).sum(axis=2) / w_sum[:, None]  # (C, T)
        chi2_0_all = (((diff0 - log_om0[:, :, None]) ** 2) * w[:, None, :]).sum(axis=2)  # (C, T)
        best_t_idx = np.argmin(chi2_0_all, axis=1)  # (C,)
        row_arange = np.arange(end - start)
        best_chi2_0 = chi2_0_all[row_arange, best_t_idx]
        best_t0 = t_grid[best_t_idx]
        best_log_om0 = log_om0[row_arange, best_t_idx]

        # Vectorized coarse H1 evaluation around best_t0: (C, S*G)
        b_s_best = b_star_grid[best_t_idx]  # (C, 10)
        best_chi2_1 = best_chi2_0.copy()
        best_gam_init = np.full(end - start, 0.02)
        best_tsh_init = np.full(end - start, 300.0)

        for s_i, t_sh in enumerate(tsh_grid):
            b_sh = b_shell_grid[s_i][None, :]  # (1, 10)
            t_ratio4 = (best_t0 / t_sh) ** 4  # (C,)
            for gam in gam_grid:
                f_unit = (1.0 - gam) * b_s_best + (gam * t_ratio4)[:, None] * b_sh  # (C, 10)
                log_u = np.log10(np.maximum(f_unit, 1e-300))
                diff1 = log_f - log_u
                log_om1 = (diff1 * w).sum(axis=1) / w_sum
                c1 = (((diff1 - log_om1[:, None]) ** 2) * w).sum(axis=1)
                # Add W4 upper limit penalty if W4 not detected
                has_ul = (~dm[:, 9]) & np.isfinite(w4u)
                if np.any(has_ul):
                    f_w4_pred = (10.0 ** log_om1) * f_unit[:, 9]
                    pen = np.where(has_ul, np.maximum(0.0, (f_w4_pred - w4u) / (0.20 * w4u)) ** 2, 0.0)
                    c1 = c1 + pen
                better = c1 < best_chi2_1
                best_chi2_1 = np.where(better, c1, best_chi2_1)
                best_gam_init = np.where(better, gam, best_gam_init)
                best_tsh_init = np.where(better, t_sh, best_tsh_init)

        dchi2_grid = np.maximum(0.0, best_chi2_0 - best_chi2_1)
        nb = dm.sum(axis=1)

        # Store grid results as baseline
        chi2_h0_arr[start:end] = best_chi2_0
        chi2_h1_arr[start:end] = best_chi2_1
        dbic_arr[start:end] = dchi2_grid - 2.0 * np.log(np.maximum(nb, 1))
        chi2_red_arr[start:end] = best_chi2_1 / np.maximum(nb - 4, 1)
        tstar_arr[start:end] = best_t0
        gamma_arr[start:end] = best_gam_init
        tshell_arr[start:end] = best_tsh_init
        nbands_arr[start:end] = nb

        # Exact least-squares polish for all candidate/near-candidate stars (or all if force_polish_all)
        to_polish = np.where(w3d & (nb >= 7) & (force_polish_all | (dchi2_grid >= grid_dchi2_trigger)))[0]
        for loc in to_polish:
            g_idx = start + int(loc)
            c0, c1, db, cr, ts, gh, tsh, n_b = _fit_single_star_exact(
                flux_jy[g_idx],
                sig_logf[g_idx],
                det_mask[g_idx],
                float(w4_ul_jy[g_idx]),
                float(best_t0[loc]),
                float(best_log_om0[loc]),
                float(best_gam_init[loc]),
                float(best_tsh_init[loc]),
                phot_corr,
            )
            chi2_h0_arr[g_idx] = c0
            chi2_h1_arr[g_idx] = c1
            dbic_arr[g_idx] = db
            chi2_red_arr[g_idx] = cr
            tstar_arr[g_idx] = ts
            gamma_arr[g_idx] = gh
            tshell_arr[g_idx] = tsh
            nbands_arr[g_idx] = n_b

    # Frozen detection gate (FREEZE.md Section 3, Model B)
    model_b_pass = (
        w3_det
        & np.isfinite(dbic_arr)
        & (dbic_arr >= 20.0)
        & (gamma_arr >= 0.005)
        & (tshell_arr >= 150.0)
        & (tshell_arr <= 600.0)
        & (chi2_red_arr <= 5.0)
    )

    return pd.DataFrame(
        {
            "b_chi2_h0": chi2_h0_arr,
            "b_chi2_h1": chi2_h1_arr,
            "b_delta_bic": dbic_arr,
            "b_chi2_red_h1": chi2_red_arr,
            "b_tstar_k": tstar_arr,
            "b_gamma": gamma_arr,
            "b_tshell_k": tshell_arr,
            "b_n_bands": nbands_arr,
            "model_b_pass": model_b_pass,
        },
        index=df.index,
    )
