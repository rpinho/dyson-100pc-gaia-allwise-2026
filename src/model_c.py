"""Model C: Multi-layer astrometric, photometric, IRSA AllWISE, and SIMBAD contamination veto."""

from __future__ import annotations

import io
import numpy as np
import pandas as pd
import requests


IRSA_TAP_URL = "https://irsa.ipac.caltech.edu/TAP/sync"
SIMBAD_TAP_URL = "https://simbad.harvard.edu/simbad/sim-tap/sync"

# SIMBAD otype prefixes/codes that represent known astrophysical contaminants
SIMBAD_VETO_YSO = {"Y*O", "Y*?", "TT*", "TT?", "Or*", "Ae*", "Be*", "pr*", "pr?", "FU*", "EX*", "HH"}
SIMBAD_VETO_BINARY = {"**", "SB*", "EB*", "Al*", "bL*", "WU*", "RS*", "BY*", "El*", "CV*", "Sy*", "XB*", "LXB", "HXB"}
SIMBAD_VETO_EVOLVED = {"RG*", "AB*", "LP*", "Mi*", "S*", "C*", "OH*", "pA*", "WD*", "sd*", "HB*", "sg*"}
SIMBAD_VETO_EXTRAGAL_NEB = {"G", "GiG", "GiP", "BiC", "IG", "PaG", "GrG", "ClG", "AGN", "QSO", "Sy1", "Sy2", "BLL", "PN", "PN?", "HII", "RNe", "DNe", "Cld", "MoC", "ISM"}


def compute_riello_c_star(bp_rp: np.ndarray, excess_factor: np.ndarray, g_mag: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Riello et al. (2021) corrected BP/RP flux excess factor C* and 1-sigma scatter."""
    c = np.asarray(bp_rp, dtype=float)
    f_c = np.where(
        c < 0.5,
        1.154360 + 0.033772 * c + 0.032277 * (c ** 2),
        1.162004 + 0.011464 * c + 0.049255 * (c ** 2) - 0.005879 * (c ** 3),
    )
    c_star = np.asarray(excess_factor, dtype=float) - f_c
    g_safe = np.clip(np.asarray(g_mag, dtype=float), 3.0, 22.0)
    sig_c_star = 0.0059898 + 8.817481e-12 * (g_safe ** 7.618399)
    return c_star, sig_c_star


def score_model_c_catalog(df: pd.DataFrame) -> pd.DataFrame:
    """Apply Model C1 (astrometric) and C2 (photometric/artifact) catalog vetoes."""
    ruwe = pd.to_numeric(df["ruwe"], errors="coerce").fillna(99.0)
    nss = pd.to_numeric(df.get("non_single_star", 0), errors="coerce").fillna(0)
    ipd = pd.to_numeric(df.get("ipd_frac_multi_peak", 0), errors="coerce").fillna(99)
    dup = df.get("duplicated_source", False)
    if dup.dtype == object:
        dup_bool = dup.astype(str).str.lower().isin(["true", "1", "t"])
    else:
        dup_bool = dup.fillna(False).astype(bool)

    aen = pd.to_numeric(df.get("astrometric_excess_noise", 0.0), errors="coerce").fillna(0.0)
    aen_sig = pd.to_numeric(df.get("astrometric_excess_noise_sig", 0.0), errors="coerce").fillna(0.0)

    c1_ruwe = ruwe <= 1.4
    c1_nss = nss == 0
    c1_ipd = ipd <= 2
    c1_dup = ~dup_bool
    c1_aen = (aen <= 0.5) | (aen_sig <= 5.0)
    c1_pass = c1_ruwe & c1_nss & c1_ipd & c1_dup & c1_aen

    cc = df["cc_flags"].fillna("XXXX").astype(str).str.pad(4, side="right", fillchar="X")
    ext = pd.to_numeric(df["ext_flag"], errors="coerce").fillna(99)
    n_neigh = pd.to_numeric(df.get("aw_n_neighbours", 1), errors="coerce").fillna(1)
    n_mates = pd.to_numeric(df.get("aw_n_mates", 0), errors="coerce").fillna(0)
    w3_det = df["w3_detected"].astype(bool)
    w4_det = df["w4_detected"].astype(bool)

    c2_cc = (cc.str[:3] == "000") & ((~w4_det) | (cc.str[3] == "0"))
    c2_ext = ext == 0
    c2_w3det = w3_det
    c2_unique = (n_neigh == 1) & (n_mates == 0)

    bp_rp_raw = pd.to_numeric(df["bp_rp"], errors="coerce").to_numpy(dtype=float)
    exc = pd.to_numeric(df.get("phot_bp_rp_excess_factor", np.nan), errors="coerce").to_numpy(dtype=float)
    g_raw = pd.to_numeric(df["phot_g_mean_mag"], errors="coerce").to_numpy(dtype=float)
    c_star, sig_c_star = compute_riello_c_star(bp_rp_raw, exc, g_raw)
    c2_cstar = np.where(np.isfinite(c_star), np.abs(c_star) <= 5.0 * sig_c_star, True)

    tm_phq = df.get("tm_ph_qual", pd.Series("AAA", index=df.index)).fillna("UUU").astype(str).str.pad(3, side="right", fillchar="U")
    ks_err = pd.to_numeric(df.get("ks_msigcom", np.nan), errors="coerce")
    c2_tmass = tm_phq.str[2].isin(["A", "B"]) & np.isfinite(ks_err) & (ks_err > 0.0) & (ks_err <= 0.10)

    c2_pass = c2_cc & c2_ext & c2_w3det & c2_unique & pd.Series(c2_cstar, index=df.index) & c2_tmass

    gal_b = pd.to_numeric(df.get("b", 90.0), errors="coerce").fillna(90.0)
    low_gal_b = gal_b.abs() < 10.0

    return pd.DataFrame(
        {
            "c1_ruwe_pass": c1_ruwe,
            "c1_nss_pass": c1_nss,
            "c1_ipd_pass": c1_ipd,
            "c1_dup_pass": c1_dup,
            "c1_aen_pass": c1_aen,
            "c1_pass": c1_pass,
            "c2_cc_pass": c2_cc,
            "c2_ext_pass": c2_ext,
            "c2_w3det_pass": c2_w3det,
            "c2_unique_pass": c2_unique,
            "c2_cstar_val": c_star,
            "c2_cstar_pass": c2_cstar,
            "c2_tmass_pass": c2_tmass,
            "c2_pass": c2_pass,
            "c_low_gal_b": low_gal_b,
            "model_c_catalog_pass": c1_pass & c2_pass,
        },
        index=df.index,
    )


def score_irsa_c3_catalog(df: pd.DataFrame) -> pd.DataFrame:
    """Vectorized IRSA AllWISE PSF/blend C3 gate across the full catalog to compute N_clean."""
    nb = pd.to_numeric(df.get("nb", np.nan), errors="coerce")
    na = pd.to_numeric(df.get("na", np.nan), errors="coerce")
    w3rchi2 = pd.to_numeric(df.get("w3rchi2", np.nan), errors="coerce")
    w3snr = pd.to_numeric(df.get("w3snr", np.nan), errors="coerce")

    p_nb = np.isfinite(nb) & (nb <= 1)
    p_na = np.isfinite(na) & (na == 0)
    p_rchi2 = np.isfinite(w3rchi2) & (w3rchi2 <= 5.0)
    p_snr = np.isfinite(w3snr) & (w3snr >= 3.0)
    return pd.DataFrame(
        {
            "c3_irsa_nb_pass": p_nb,
            "c3_irsa_na_pass": p_na,
            "c3_irsa_rchi2_pass": p_rchi2,
            "c3_irsa_snr_pass": p_snr,
            "c3_irsa_catalog_pass": p_nb & p_na & p_rchi2 & p_snr,
        },
        index=df.index,
    )


def query_irsa_allwise_vetting(candidates: pd.DataFrame, timeout: int = 30) -> pd.DataFrame:
    """Apply IRSA AllWISE (allwise_p3as_psd) PSF/blend diagnostics on candidates.

    Uses already-fetched IRSA columns when present in candidates; otherwise queries IRSA TAP
    spatially around candidate coordinates.
    """
    if len(candidates) == 0:
        return pd.DataFrame(columns=["source_id", "irsa_designation", "w3snr", "w4snr", "w3rchi2", "w4rchi2", "nb", "na", "irsa_pass", "irsa_veto_reason"])

    has_embedded = all(c in candidates.columns for c in ["w3snr", "w4snr", "w3rchi2", "w4rchi2", "nb", "na"])
    rows = []

    for _, cand in candidates.iterrows():
        sid = cand["source_id"]
        des = str(cand.get("allwise_designation", "")).strip()
        if has_embedded:
            w3snr = float(cand.get("w3snr", np.nan))
            w4snr = float(cand.get("w4snr", np.nan))
            w3rchi2 = float(cand.get("w3rchi2", np.nan))
            w4rchi2 = float(cand.get("w4rchi2", np.nan))
            nb = float(cand.get("nb", np.nan))
            na = float(cand.get("na", np.nan))
        else:
            ra = float(cand["ra"])
            dec = float(cand["dec"])
            adql = (
                "SELECT designation, w3snr, w4snr, w3rchi2, w4rchi2, nb, na "
                "FROM allwise_p3as_psd "
                f"WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.8f}, {dec:.8f}, 5.0/3600.0))"
            )
            r = requests.post(
                IRSA_TAP_URL,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                timeout=timeout,
            )
            r.raise_for_status()
            sub = pd.read_csv(io.StringIO(r.text))
            sub_match = sub.loc[sub["designation"].astype(str).str.strip() == des]
            if len(sub_match) == 0:
                rows.append({
                    "source_id": sid,
                    "irsa_designation": des,
                    "w3snr": np.nan,
                    "w4snr": np.nan,
                    "w3rchi2": np.nan,
                    "w4rchi2": np.nan,
                    "nb": np.nan,
                    "na": np.nan,
                    "irsa_pass": False,
                    "irsa_veto_reason": "missing_irsa_match",
                })
                continue
            rec = sub_match.iloc[0]
            w3snr = float(rec.get("w3snr", np.nan))
            w4snr = float(rec.get("w4snr", np.nan))
            w3rchi2 = float(rec.get("w3rchi2", np.nan))
            w4rchi2 = float(rec.get("w4rchi2", np.nan))
            nb = float(rec.get("nb", np.nan))
            na = float(rec.get("na", np.nan))

        reasons = []
        if np.isfinite(nb) and nb > 1:
            reasons.append(f"blended_nb={int(nb)}")
        if np.isfinite(na) and na > 0:
            reasons.append(f"active_deblend_na={int(na)}")
        if np.isfinite(w3rchi2) and w3rchi2 > 5.0:
            reasons.append(f"poor_w3_psf_rchi2={w3rchi2:.2f}")
        if not np.isfinite(w3snr) or w3snr < 3.0:
            reasons.append(f"low_w3snr={w3snr:.2f}")

        rows.append({
            "source_id": sid,
            "irsa_designation": des,
            "w3snr": w3snr,
            "w4snr": w4snr,
            "w3rchi2": w3rchi2,
            "w4rchi2": w4rchi2,
            "nb": nb,
            "na": na,
            "irsa_pass": len(reasons) == 0,
            "irsa_veto_reason": ";".join(reasons) if reasons else "clean",
        })
    return pd.DataFrame(rows)


def classify_simbad_otype(otype: str) -> tuple[bool, str]:
    """Return (is_vetoed, category) for a SIMBAD object type string."""
    ot = str(otype).strip()
    if ot in SIMBAD_VETO_YSO:
        return True, f"YSO_preMS({ot})"
    if ot in SIMBAD_VETO_BINARY:
        return True, f"binary_active({ot})"
    if ot in SIMBAD_VETO_EVOLVED:
        return True, f"evolved_giant_WD({ot})"
    if ot in SIMBAD_VETO_EXTRAGAL_NEB:
        return True, f"galaxy_nebula({ot})"
    return False, f"star_or_other({ot})"


def query_simbad_vetting(candidates: pd.DataFrame, radius_arcsec: float = 10.0, timeout: int = 30) -> pd.DataFrame:
    """Query SIMBAD TAP within radius_arcsec around each candidate."""
    if len(candidates) == 0:
        return pd.DataFrame(columns=["source_id", "simbad_main_id", "simbad_otype", "simbad_sp_type", "simbad_sep_arcsec", "simbad_pass", "simbad_category"])

    rows = []
    rad_deg = radius_arcsec / 3600.0
    for _, cand in candidates.iterrows():
        sid = cand["source_id"]
        ra = float(cand["ra"])
        dec = float(cand["dec"])
        adql = (
            "SELECT main_id, otype, sp_type, ra, dec, "
            f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.8f}, {dec:.8f})) * 3600.0 AS sep_arcsec "
            "FROM basic "
            f"WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.8f}, {dec:.8f}, {rad_deg:.8f})) "
            "ORDER BY sep_arcsec ASC"
        )
        try:
            r = requests.post(
                SIMBAD_TAP_URL,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                timeout=timeout,
            )
            r.raise_for_status()
            sub = pd.read_csv(io.StringIO(r.text))
        except Exception as exc:
            rows.append({
                "source_id": sid,
                "simbad_main_id": "",
                "simbad_otype": "QUERY_ERR",
                "simbad_sp_type": "",
                "simbad_sep_arcsec": np.nan,
                "simbad_pass": False,
                "simbad_category": f"query_error_fail_closed({exc})",
            })
            continue

        if len(sub) == 0:
            rows.append({
                "source_id": sid,
                "simbad_main_id": "NONE",
                "simbad_otype": "NONE",
                "simbad_sp_type": "",
                "simbad_sep_arcsec": np.nan,
                "simbad_pass": True,
                "simbad_category": "unlisted_in_simbad",
            })
            continue

        # Check all matches within 10" for contaminating background galaxies/nebulae,
        # and inspect nearest match for stellar type
        nearest = sub.iloc[0]
        main_id = str(nearest["main_id"]).strip()
        otype = str(nearest["otype"]).strip()
        sp_type = str(nearest.get("sp_type", "")).strip()
        sep = float(nearest["sep_arcsec"])

        vetoed, cat = classify_simbad_otype(otype)
        # Also check if ANY other match within 10" is a galaxy/nebula/YSO
        if not vetoed and len(sub) > 1:
            for _, other in sub.iloc[1:].iterrows():
                v2, c2 = classify_simbad_otype(str(other["otype"]).strip())
                if v2 and ("galaxy_nebula" in c2 or "YSO" in c2):
                    vetoed = True
                    cat = f"nearby_contaminant_{c2}@{float(other['sep_arcsec']):.1f}arcsec"
                    break

        rows.append({
            "source_id": sid,
            "simbad_main_id": main_id,
            "simbad_otype": otype,
            "simbad_sp_type": sp_type,
            "simbad_sep_arcsec": sep,
            "simbad_pass": not vetoed,
            "simbad_category": cat,
        })
    return pd.DataFrame(rows)
