"""Physical constants, bandpasses, extinction law, and SED synthesis models."""

from __future__ import annotations

import numpy as np
import pandas as pd

# Physical constants (SI)
H_PLANCK = 6.62607015e-34      # J s
C_LIGHT = 2.99792458e8         # m / s
K_BOLTZ = 1.380649e-23         # J / K
R_SUN_M = 6.957e8              # m
PC_M = 3.0856775814913673e16   # m

# Frozen bandpass table (matches FREEZE.md Section 2)
BANDS = ("G", "BP", "RP", "J", "H", "Ks", "W1", "W2", "W3", "W4")
MAG_COLS = {
    "G": "phot_g_mean_mag",
    "BP": "phot_bp_mean_mag",
    "RP": "phot_rp_mean_mag",
    "J": "j_m",
    "H": "h_m",
    "Ks": "ks_m",
    "W1": "w1mpro",
    "W2": "w2mpro",
    "W3": "w3mpro",
    "W4": "w4mpro",
}
ERR_COLS = {
    "G": None,
    "BP": None,
    "RP": None,
    "J": "j_msigcom",
    "H": "h_msigcom",
    "Ks": "ks_msigcom",
    "W1": "w1mpro_error",
    "W2": "w2mpro_error",
    "W3": "w3mpro_error",
    "W4": "w4mpro_error",
}

LAMBDA_UM = np.array(
    [0.622, 0.511, 0.777, 1.235, 1.662, 2.159, 3.353, 4.603, 11.561, 22.088],
    dtype=float,
)
LAMBDA_M = LAMBDA_UM * 1e-6

F0_JY = np.array(
    [3228.75, 3552.01, 2554.95, 1594.00, 1024.00, 666.70, 309.54, 171.79, 31.674, 8.363],
    dtype=float,
)

# Wang & Chen (2019) / Cardelli extinction ratios A_lambda / A_G
A_OVER_AG = np.array(
    [1.000, 1.289, 0.745, 0.289, 0.179, 0.112, 0.056, 0.036, 0.050, 0.020],
    dtype=float,
)

# Systematic photometric calibration error floor (mag)
SYS_ERR_MAG = np.array(
    [0.020, 0.020, 0.020, 0.025, 0.025, 0.025, 0.030, 0.030, 0.050, 0.060],
    dtype=float,
)

BAND_INDEX = {b: i for i, b in enumerate(BANDS)}


def planck_bnu_jy_sr(lam_m: np.ndarray, temp_k: np.ndarray | float) -> np.ndarray:
    """Return Planck spectral radiance B_nu(lambda, T) in Jy / sr."""
    lam = np.asarray(lam_m, dtype=float)
    temp = np.asarray(temp_k, dtype=float)
    x = (H_PLANCK * C_LIGHT) / (lam * K_BOLTZ * temp)
    # Clip exponent to prevent overflow at short lambda / low T
    x_clipped = np.clip(x, 1e-12, 700.0)
    prefactor = (2.0 * H_PLANCK * C_LIGHT) / (lam ** 3) * 1e26  # Jy / sr
    # For x >= 700, exp(x) overflows and flux is identically 0
    denom = np.expm1(x_clipped)
    out = np.where(x >= 700.0, 0.0, prefactor / denom)
    return out


def solid_angle_star(radius_rsun: np.ndarray | float, dist_pc: np.ndarray | float) -> np.ndarray:
    """Solid angle Omega_star = pi * (R_star / d)^2 in sr."""
    r_m = np.asarray(radius_rsun, dtype=float) * R_SUN_M
    d_m = np.asarray(dist_pc, dtype=float) * PC_M
    return np.pi * (r_m / d_m) ** 2


def dyson_sed_jy(
    lam_m: np.ndarray,
    temp_star_k: float,
    omega_star: float,
    gamma: float,
    temp_shell_k: float,
    phot_corr: np.ndarray | None = None,
) -> np.ndarray:
    """Two-component blackbody flux density (Jy): star + partial Dyson shell.

    F_nu(lam) = Omega_star * [ (1 - gamma) * c_lam * B_nu(lam, T_star)
                               + gamma * (T_star / T_shell)^4 * B_nu(lam, T_shell) ]
    """
    b_star = planck_bnu_jy_sr(lam_m, temp_star_k)
    if phot_corr is not None:
        b_star = b_star * phot_corr
    if gamma <= 0.0:
        return omega_star * b_star
    b_shell = planck_bnu_jy_sr(lam_m, temp_shell_k)
    shell_weight = gamma * (temp_star_k / temp_shell_k) ** 4
    return omega_star * ((1.0 - gamma) * b_star + shell_weight * b_shell)


def modified_bb_disk_sed_jy(
    lam_m: np.ndarray,
    temp_star_k: float,
    omega_star: float,
    f_ir: float,
    temp_dust_k: float,
    lam0_um: float = 100.0,
    beta: float = 1.0,
) -> np.ndarray:
    """Star + optically thin warm debris disk with modified blackbody emissivity Q ~ (lam/lam0)^-beta."""
    b_star = planck_bnu_jy_sr(lam_m, temp_star_k)
    b_dust = planck_bnu_jy_sr(lam_m, temp_dust_k)
    lam_um = lam_m * 1e6
    q_em = np.where(lam_um <= lam0_um, 1.0, (lam_um / lam0_um) ** (-beta))
    # Normalize bolometric dust flux to f_ir * F_bol_star numerically on fine grid
    lam_grid_m = np.geomspace(0.1e-6, 1000e-6, 1500)
    nu_grid = C_LIGHT / lam_grid_m
    b_grid = planck_bnu_jy_sr(lam_grid_m, temp_dust_k)
    q_grid = np.where(lam_grid_m * 1e6 <= lam0_um, 1.0, (lam_grid_m * 1e6 / lam0_um) ** (-beta))
    # Integrate over nu (descending nu_grid -> negate trapezoid)
    bol_dust_norm = -np.trapezoid(q_grid * b_grid, nu_grid)
    bol_bb_norm = -np.trapezoid(planck_bnu_jy_sr(lam_grid_m, temp_dust_k), nu_grid)
    boost = bol_bb_norm / max(bol_dust_norm, 1e-30)
    dust_weight = f_ir * (temp_star_k / temp_dust_k) ** 4 * boost
    return omega_star * (b_star + dust_weight * q_em * b_dust)


def flux_jy_to_mag(flux_jy: np.ndarray, f0_jy: np.ndarray = F0_JY) -> np.ndarray:
    """Convert flux density in Jy to Vega magnitude."""
    f = np.maximum(np.asarray(flux_jy, dtype=float), 1e-30)
    return -2.5 * np.log10(f / f0_jy)


def mag_to_flux_jy(mag: np.ndarray, f0_jy: np.ndarray = F0_JY) -> np.ndarray:
    """Convert Vega magnitude to flux density in Jy."""
    return f0_jy * (10.0 ** (-0.4 * np.asarray(mag, dtype=float)))


def compute_dereddened_table(df: pd.DataFrame) -> pd.DataFrame:
    """Compute distance, dereddened magnitudes, colors, M_G0, and MS selection flag."""
    out = df.copy()
    out["dist_pc"] = 1000.0 / out["parallax"].astype(float)
    ag = pd.to_numeric(out.get("ag_gspphot", 0.0), errors="coerce").fillna(0.0).clip(0.0, 0.5)
    out["ag_used"] = ag

    for idx, band in enumerate(BANDS):
        col = MAG_COLS[band]
        if col in out.columns:
            out[f"{band}_0"] = pd.to_numeric(out[col], errors="coerce") - A_OVER_AG[idx] * ag
        else:
            out[f"{band}_0"] = np.nan

    out["bp_rp_0"] = out["BP_0"] - out["RP_0"]
    out["m_g_0"] = out["G_0"] + 5.0 * np.log10(out["parallax"].astype(float) / 100.0)
    out["w1_w3_0"] = out["W1_0"] - out["W3_0"]
    out["ks_w3_0"] = out["Ks_0"] - out["W3_0"]
    out["w1_w4_0"] = out["W1_0"] - out["W4_0"]
    out["w2_w3_0"] = out["W2_0"] - out["W3_0"]

    # Empirical MS ridge from FREEZE.md Section 1
    mg_ridge = 0.85 + 4.45 * out["bp_rp_0"]
    out["delta_mg_ms"] = out["m_g_0"] - mg_ridge
    out["in_fgk_ms"] = (
        (out["dist_pc"] <= 100.0)
        & (out["bp_rp_0"] >= 0.45)
        & (out["bp_rp_0"] <= 1.85)
        & (out["delta_mg_ms"].abs() <= 1.25)
    )

    # Parse AllWISE ph_qual flags safely
    phq = out["aw_ph_qual"].fillna("UUUU").astype(str).str.pad(4, side="right", fillchar="U")
    w3_err = pd.to_numeric(out["w3mpro_error"], errors="coerce")
    w4_err = pd.to_numeric(out["w4mpro_error"], errors="coerce")
    out["w3_ph_qual"] = phq.str[2]
    out["w4_ph_qual"] = phq.str[3]
    out["w3_detected"] = (
        out["w3_ph_qual"].isin(["A", "B", "C"])
        & np.isfinite(w3_err)
        & (w3_err > 0.0)
        & (w3_err <= 0.35)
    )
    out["w4_detected"] = (
        out["w4_ph_qual"].isin(["A", "B"])
        & np.isfinite(w4_err)
        & (w4_err > 0.0)
        & (w4_err <= 0.35)
    )
    return out
