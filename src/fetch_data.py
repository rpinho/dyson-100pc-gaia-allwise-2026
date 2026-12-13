"""Fetch fresh public Gaia DR3 + AllWISE + 2MASS 100 pc FGK sample via IRSA TAP.

Uses Caltech/IPAC IRSA TAP (gaia_dr3_source + gaia_dr3_allwise_best_neighbour + allwise_p3as_psd)
to execute the exact frozen selection cuts from FREEZE.md Section 1 cleanly without ESAC 503 overload.
"""

from __future__ import annotations

import io
import time
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.table import Table


IRSA_TAP_SYNC_URL = "https://irsa.ipac.caltech.edu/TAP/sync"

# Stage 1: Exact frozen Gaia DR3 + AllWISE best-neighbour selection from FREEZE.md Section 1
GAIA_BASE_ADQL = """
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
    aw_bn.original_ext_source_id AS allwise_designation
FROM gaia_dr3_source AS g
JOIN gaia_dr3_allwise_best_neighbour AS aw_bn
    ON g.source_id = aw_bn.source_id
WHERE
    g.parallax >= 10.0
    AND g.parallax_over_error >= 10.0
    AND g.phot_g_mean_mag IS NOT NULL
    AND g.phot_bp_mean_mag IS NOT NULL
    AND g.phot_rp_mean_mag IS NOT NULL
    AND g.bp_rp BETWEEN 0.45 AND 1.85
    AND (g.phot_g_mean_mag + 5.0 * LOG(10, g.parallax / 100.0)) BETWEEN 2.0 AND 9.5
    AND aw_bn.angular_distance <= 3.0
""".strip()


def fetch_gaia_allwise_irsa(out_csv: Path, chunk_size: int = 10000) -> Path:
    """Fetch 100 pc FGK Gaia DR3 + AllWISE + 2MASS catalog via IRSA TAP."""
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    session = requests.Session()

    # Stage 1: Fetch Gaia DR3 + AllWISE best neighbour
    t0 = time.monotonic()
    print("[fetch] Stage 1: Querying IRSA gaia_dr3_source + gaia_dr3_allwise_best_neighbour...", flush=True)
    r = session.post(
        IRSA_TAP_SYNC_URL,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": GAIA_BASE_ADQL},
        timeout=180,
    )
    r.raise_for_status()
    if r.text.lstrip().startswith("<?xml"):
        raise RuntimeError(f"IRSA TAP error in Stage 1: {r.text[:400]}")
    df_gaia = pd.read_csv(io.StringIO(r.text), low_memory=False)
    df_gaia["allwise_designation"] = df_gaia["allwise_designation"].astype(str).str.strip()
    print(f"[fetch] Stage 1 complete: {len(df_gaia):,} rows in {time.monotonic() - t0:.1f}s", flush=True)

    # Propagate Gaia J2016.0 coordinates to AllWISE epoch J2010.5 for tight spatial cone lookup
    dt_yr = -5.5
    pmra = pd.to_numeric(df_gaia["pmra"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
    pmdec = pd.to_numeric(df_gaia["pmdec"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
    ra = df_gaia["ra"].to_numpy(dtype=float)
    dec = df_gaia["dec"].to_numpy(dtype=float)
    cos_dec = np.maximum(np.cos(np.radians(dec)), 1e-4)
    ra_2010 = (ra + (pmra / (3600.0 * 1000.0)) * dt_yr / cos_dec) % 360.0
    dec_2010 = np.clip(dec + (pmdec / (3600.0 * 1000.0)) * dt_yr, -90.0, 90.0)

    # Stage 2: Spatial TAP_UPLOAD to allwise_p3as_psd in chunks (exact designation match in Python)
    aw_frames = []
    n_total = len(df_gaia)
    for start in range(0, n_total, chunk_size):
        end = min(start + chunk_size, n_total)
        t1 = time.monotonic()
        tbl = Table({
            "sid": df_gaia["source_id"].iloc[start:end].to_numpy(dtype=np.int64),
            "ra_ep": ra_2010[start:end],
            "dec_ep": dec_2010[start:end],
        })
        buf = io.BytesIO()
        tbl.write(buf, format="votable")

        adql = (
            "SELECT u.sid AS source_id, aw.designation AS aw_desig_psd, "
            "aw.w1mpro, aw.w1sigmpro AS w1mpro_error, "
            "aw.w2mpro, aw.w2sigmpro AS w2mpro_error, "
            "aw.w3mpro, aw.w3sigmpro AS w3mpro_error, "
            "aw.w4mpro, aw.w4sigmpro AS w4mpro_error, "
            "aw.cc_flags, aw.ext_flg AS ext_flag, aw.var_flg AS var_flag, aw.ph_qual AS aw_ph_qual, "
            "aw.j_m_2mass AS j_m, aw.j_msig_2mass AS j_msigcom, "
            "aw.h_m_2mass AS h_m, aw.h_msig_2mass AS h_msigcom, "
            "aw.k_m_2mass AS ks_m, aw.k_msig_2mass AS ks_msigcom, "
            "aw.r_2mass AS tm_dist_arcsec, "
            "aw.w3snr, aw.w4snr, aw.w3rchi2, aw.w4rchi2, aw.nb, aw.na "
            "FROM allwise_p3as_psd AS aw, TAP_UPLOAD.t1 AS u "
            "WHERE 1 = CONTAINS(POINT('ICRS', aw.ra, aw.dec), CIRCLE('ICRS', u.ra_ep, u.dec_ep, 5.0/3600.0))"
        )
        resp = session.post(
            IRSA_TAP_SYNC_URL,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "UPLOAD": "t1,param:u1", "QUERY": adql},
            files={"u1": ("t1.xml", buf.getvalue(), "application/x-votable+xml")},
            timeout=180,
        )
        resp.raise_for_status()
        if resp.text.lstrip().startswith("<?xml"):
            raise RuntimeError(f"IRSA TAP error in Stage 2 chunk {start}:{end}: {resp.text[:400]}")
        sub = pd.read_csv(io.StringIO(resp.text), low_memory=False)
        sub["aw_desig_psd"] = sub["aw_desig_psd"].astype(str).str.strip()
        aw_frames.append(sub)
        print(f"[fetch] Stage 2 chunk {start:,}-{end:,}: {len(sub):,} cone hits in {time.monotonic() - t1:.1f}s", flush=True)

    df_aw = pd.concat(aw_frames, ignore_index=True)

    # Exact 1-to-1 join on (source_id, allwise_designation == aw_desig_psd)
    merged = df_gaia.merge(
        df_aw,
        left_on=["source_id", "allwise_designation"],
        right_on=["source_id", "aw_desig_psd"],
        how="inner",
    ).drop(columns=["aw_desig_psd"])

    # Derive 2MASS photometric quality proxy from actual uncertainties (allwise_p3as_psd lacks 2MASS ph_qual)
    def _band_q(mag_s: pd.Series, err_s: pd.Series) -> pd.Series:
        e = pd.to_numeric(err_s, errors="coerce")
        valid = mag_s.notna() & np.isfinite(e) & (e > 0.0)
        return pd.Series(
            np.where(~valid, "U", np.where(e <= 0.10, "A", np.where(e <= 0.15, "B", "C"))),
            index=mag_s.index,
        )

    merged["tm_ph_qual"] = (
        _band_q(merged["j_m"], merged["j_msigcom"])
        + _band_q(merged["h_m"], merged["h_msigcom"])
        + _band_q(merged["ks_m"], merged["ks_msigcom"])
    )
    keep = (
        merged["w1mpro"].notna()
        & merged["w2mpro"].notna()
        & merged["w3mpro"].notna()
        & merged["j_m"].notna()
        & merged["h_m"].notna()
        & merged["ks_m"].notna()
        & (pd.to_numeric(merged["tm_dist_arcsec"], errors="coerce").fillna(99.0) <= 2.0)
    )
    merged = merged.loc[keep].reset_index(drop=True)
    merged.to_csv(out_csv, index=False)
    print(f"[fetch] Saved {len(merged):,} matched 100 pc FGK stars to {out_csv} ({out_csv.stat().st_size:,} bytes)", flush=True)
    return out_csv


if __name__ == "__main__":
    fetch_gaia_allwise_irsa(Path("data/gaia_100pc_fgk_raw.csv"))
