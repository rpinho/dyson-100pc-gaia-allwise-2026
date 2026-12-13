"""Model A: Empirical Gaia (BP-RP)_0-to-WISE color-locus excess estimator."""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np
import pandas as pd


@dataclass(frozen=True)
class ColorLocus:
    """Empirical binned median and robust MAD scatter vs (BP-RP)_0."""

    bin_centers: np.ndarray
    med_w1_w3: np.ndarray
    sig_w1_w3: np.ndarray
    med_ks_w3: np.ndarray
    sig_ks_w3: np.ndarray
    med_w1_w4: np.ndarray
    sig_w1_w4: np.ndarray


def _clipped_median_mad(values: np.ndarray, n_iter: int = 3, sigma_clip: float = 3.0) -> tuple[float, float]:
    """Iterative sigma-clipped median and MAD-based standard deviation."""
    v = values[np.isfinite(values)]
    if v.size == 0:
        return np.nan, np.nan
    for _ in range(n_iter):
        med = float(np.median(v))
        mad = float(np.median(np.abs(v - med)))
        sig = 1.4826 * mad
        if sig <= 1e-6 or v.size < 5:
            return med, max(sig, 1e-4)
        keep = np.abs(v - med) <= sigma_clip * sig
        if keep.sum() < 5 or keep.all():
            return med, sig
        v = v[keep]
    med = float(np.median(v))
    sig = max(1.4826 * float(np.median(np.abs(v - med))), 1e-4)
    return med, sig


def _fill_nan_interp(x: np.ndarray, y: np.ndarray, default_val: float) -> np.ndarray:
    """Linearly interpolate missing bins; fall back to default_val if all NaN."""
    good = np.isfinite(y)
    if not np.any(good):
        return np.full_like(x, default_val, dtype=float)
    return np.interp(x, x[good], y[good])


def fit_color_locus(df: pd.DataFrame, n_bins: int = 28, c_min: float = 0.45, c_max: float = 1.85) -> ColorLocus:
    """Fit empirical photospheric color locus on clean, uncontaminated stars."""
    cc = df["cc_flags"].fillna("XXXX").astype(str)
    ext = pd.to_numeric(df["ext_flag"], errors="coerce").fillna(99)
    ruwe = pd.to_numeric(df["ruwe"], errors="coerce").fillna(99.0)

    clean = (
        df["w3_detected"].astype(bool)
        & (cc.str[:3] == "000")
        & (ext == 0)
        & (ruwe <= 1.4)
        & df["bp_rp_0"].between(c_min, c_max)
    )
    sub = df.loc[clean]
    if len(sub) < 50:
        sub = df.loc[df["w3_detected"].astype(bool) & df["bp_rp_0"].between(c_min, c_max)]

    edges = np.linspace(c_min, c_max, n_bins + 1)
    centers = 0.5 * (edges[:-1] + edges[1:])

    med_w13 = np.full(n_bins, np.nan)
    sig_w13 = np.full(n_bins, np.nan)
    med_k3 = np.full(n_bins, np.nan)
    sig_k3 = np.full(n_bins, np.nan)
    med_w14 = np.full(n_bins, np.nan)
    sig_w14 = np.full(n_bins, np.nan)

    c_vals = sub["bp_rp_0"].to_numpy(dtype=float)
    w13_vals = sub["w1_w3_0"].to_numpy(dtype=float)
    k3_vals = sub["ks_w3_0"].to_numpy(dtype=float)
    w14_vals = sub["w1_w4_0"].to_numpy(dtype=float)
    w4_det = sub["w4_detected"].to_numpy(dtype=bool)

    for i in range(n_bins):
        in_bin = (c_vals >= edges[i]) & (c_vals < edges[i + 1] if i < n_bins - 1 else c_vals <= edges[i + 1])
        if in_bin.sum() >= 5:
            med_w13[i], sig_w13[i] = _clipped_median_mad(w13_vals[in_bin])
            med_k3[i], sig_k3[i] = _clipped_median_mad(k3_vals[in_bin])
        in_bin_w4 = in_bin & w4_det
        if in_bin_w4.sum() >= 5:
            med_w14[i], sig_w14[i] = _clipped_median_mad(w14_vals[in_bin_w4])

    med_w13 = _fill_nan_interp(centers, med_w13, 0.0)
    sig_w13 = np.maximum(_fill_nan_interp(centers, sig_w13, 0.05), 0.02)
    med_k3 = _fill_nan_interp(centers, med_k3, 0.05)
    sig_k3 = np.maximum(_fill_nan_interp(centers, sig_k3, 0.05), 0.02)
    med_w14 = _fill_nan_interp(centers, med_w14, 0.05)
    sig_w14 = np.maximum(_fill_nan_interp(centers, sig_w14, 0.12), 0.05)

    return ColorLocus(
        bin_centers=centers,
        med_w1_w3=med_w13,
        sig_w1_w3=sig_w13,
        med_ks_w3=med_k3,
        sig_ks_w3=sig_k3,
        med_w1_w4=med_w14,
        sig_w1_w4=sig_w14,
    )


def score_model_a(df: pd.DataFrame, locus: ColorLocus) -> pd.DataFrame:
    """Evaluate Model A standardized mid-IR excess scores and frozen detection gates."""
    c = np.clip(df["bp_rp_0"].to_numpy(dtype=float), locus.bin_centers[0], locus.bin_centers[-1])

    mu_w13 = np.interp(c, locus.bin_centers, locus.med_w1_w3)
    s_w13 = np.interp(c, locus.bin_centers, locus.sig_w1_w3)
    mu_k3 = np.interp(c, locus.bin_centers, locus.med_ks_w3)
    s_k3 = np.interp(c, locus.bin_centers, locus.sig_ks_w3)
    mu_w14 = np.interp(c, locus.bin_centers, locus.med_w1_w4)
    s_w14 = np.interp(c, locus.bin_centers, locus.sig_w1_w4)

    e_w1 = pd.to_numeric(df["w1mpro_error"], errors="coerce").fillna(0.05).to_numpy(dtype=float)
    e_w3 = pd.to_numeric(df["w3mpro_error"], errors="coerce").to_numpy(dtype=float)
    e_w4 = pd.to_numeric(df["w4mpro_error"], errors="coerce").to_numpy(dtype=float)
    e_ks = pd.to_numeric(df["ks_msigcom"], errors="coerce").fillna(0.03).to_numpy(dtype=float)

    d_w13 = df["w1_w3_0"].to_numpy(dtype=float) - mu_w13
    d_k3 = df["ks_w3_0"].to_numpy(dtype=float) - mu_k3
    d_w14 = df["w1_w4_0"].to_numpy(dtype=float) - mu_w14

    w3_det = df["w3_detected"].to_numpy(dtype=bool)
    w4_det = df["w4_detected"].to_numpy(dtype=bool)

    denom_w3 = np.sqrt(s_w13 ** 2 + e_w1 ** 2 + np.where(np.isfinite(e_w3), e_w3, 1.0) ** 2)
    denom_k3 = np.sqrt(s_k3 ** 2 + e_ks ** 2 + np.where(np.isfinite(e_w3), e_w3, 1.0) ** 2)
    denom_w4 = np.sqrt(s_w14 ** 2 + e_w1 ** 2 + np.where(np.isfinite(e_w4), e_w4, 1.0) ** 2)

    z_w3 = np.where(w3_det, d_w13 / denom_w3, np.nan)
    z_k3 = np.where(w3_det, d_k3 / denom_k3, np.nan)
    z_w4 = np.where(w4_det, d_w14 / denom_w4, np.nan)

    # Frozen detection gates (FREEZE.md Section 3, Model A)
    trig_a1 = w3_det & (z_w3 >= 5.0) & (z_k3 >= 4.0) & (d_w13 >= 0.25)
    trig_a2 = (
        w3_det
        & w4_det
        & (z_w4 >= 5.0)
        & (d_w14 >= 0.80)
        & (z_w3 >= 2.5)
        & (d_w13 >= 0.12)
    )

    out = pd.DataFrame(
        {
            "a_delta_w1_w3": d_w13,
            "a_delta_ks_w3": d_k3,
            "a_delta_w1_w4": d_w14,
            "a_z_w3": z_w3,
            "a_z_ks_w3": z_k3,
            "a_z_w4": z_w4,
            "a_trig_w3": trig_a1,
            "a_trig_w4": trig_a2,
            "model_a_pass": trig_a1 | trig_a2,
        },
        index=df.index,
    )
    return out
