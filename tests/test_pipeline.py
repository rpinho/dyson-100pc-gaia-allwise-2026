"""Permanent pytest unit and regression tests for the 100 pc Dyson-sphere search pipeline."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from src.model_a import fit_color_locus, score_model_a
from src.model_b import score_model_b
from src.model_c import (
    classify_simbad_otype,
    compute_riello_c_star,
    query_irsa_allwise_vetting,
    score_model_c_catalog,
)
from src.physics import (
    C_LIGHT,
    F0_JY,
    LAMBDA_M,
    compute_dereddened_table,
    dyson_sed_jy,
    flux_jy_to_mag,
    planck_bnu_jy_sr,
    solid_angle_star,
)
from src.swarm_sim import _realistic_fgk_hosts, _synthesize_catalog_from_fluxes


def test_solar_flux_and_bolometric_energy_conservation():
    """Verify Sun at 10 pc has M_G ~ 4.65 and partial Dyson shell conserves bolometric flux."""
    om_sun = float(solid_angle_star(1.0, 10.0))
    f_sun = dyson_sed_jy(LAMBDA_M, 5772.0, om_sun, gamma=0.0, temp_shell_k=300.0)
    m_sun = flux_jy_to_mag(f_sun, F0_JY)
    assert 4.4 <= m_sun[0] <= 5.0, f"Unexpected solar M_G: {m_sun[0]:.3f}"

    # Bolometric integral conservation across 0.05 um - 500 um
    lam_grid = np.geomspace(0.05e-6, 500.0e-6, 4000)
    nu_grid = C_LIGHT / lam_grid
    f_star_only = dyson_sed_jy(lam_grid, 5772.0, om_sun, gamma=0.0, temp_shell_k=300.0)
    f_dyson = dyson_sed_jy(lam_grid, 5772.0, om_sun, gamma=0.25, temp_shell_k=300.0)
    bol_star = -np.trapezoid(f_star_only, nu_grid)
    bol_dyson = -np.trapezoid(f_dyson, nu_grid)
    rel_err = abs(bol_dyson - bol_star) / bol_star
    assert rel_err < 1e-3, f"Bolometric energy not conserved: rel_err={rel_err:.5f}"


def test_w3_upper_limit_never_triggers_any_model():
    """Regression test: a bright W3 upper limit ('U') with null error must NEVER trigger A, B, or C."""
    rng = np.random.default_rng(101)
    t, r, d, ag = _realistic_fgk_hosts(250, rng)
    f = solid_angle_star(r, d)[:, None] * planck_bnu_jy_sr(LAMBDA_M[None, :], t[:, None])
    df_ref = _synthesize_catalog_from_fluxes(f, d, ag, rng)
    locus = fit_color_locus(df_ref)

    # Construct a star with fake huge W1-W3 = 4.0 mag, but ph_qual = 'AAUU' and w3mpro_error = NaN
    bad = df_ref.iloc[[0]].copy()
    bad["w3mpro"] = bad["w1mpro"] - 4.0
    bad["w3mpro_error"] = np.nan
    bad["w4mpro"] = bad["w1mpro"] - 6.0
    bad["w4mpro_error"] = np.nan
    bad["aw_ph_qual"] = "AAUU"
    bad = compute_dereddened_table(bad)

    assert not bool(bad["w3_detected"].iloc[0])
    assert not bool(score_model_a(bad, locus)["model_a_pass"].iloc[0])
    assert not bool(score_model_b(bad, force_polish_all=True)["model_b_pass"].iloc[0])
    assert not bool(score_model_c_catalog(bad)["model_c_catalog_pass"].iloc[0])


def test_planted_dyson_shell_recovery_and_parameter_accuracy():
    """Planted G2V + partial Dyson shell (gamma=0.10, T=300 K) at 40 pc must pass A, B, C accurately."""
    rng = np.random.default_rng(202)
    t, r, d, ag = _realistic_fgk_hosts(300, rng)
    f_ref = solid_angle_star(r, d)[:, None] * planck_bnu_jy_sr(LAMBDA_M[None, :], t[:, None])
    df_ref = _synthesize_catalog_from_fluxes(f_ref, d, ag, rng)
    locus = fit_color_locus(df_ref)

    om = float(solid_angle_star(1.0, 40.0))
    f_inj = dyson_sed_jy(LAMBDA_M, 5772.0, om, gamma=0.10, temp_shell_k=300.0)[None, :]
    df_inj = _synthesize_catalog_from_fluxes(f_inj, np.array([40.0]), np.array([0.02]), rng)

    ra = score_model_a(df_inj, locus)
    rb = score_model_b(df_inj, force_polish_all=True)
    rc = score_model_c_catalog(df_inj)

    assert bool(ra["model_a_pass"].iloc[0]), "Model A missed planted gamma=0.10, T=300 K Dyson shell"
    assert bool(rb["model_b_pass"].iloc[0]), "Model B missed planted gamma=0.10, T=300 K Dyson shell"
    assert bool(rc["model_c_catalog_pass"].iloc[0]), "Model C falsely vetoed clean planted Dyson shell"
    assert abs(np.log10(rb["b_gamma"].iloc[0] / 0.10)) < 0.20
    assert abs(rb["b_tshell_k"].iloc[0] - 300.0) < 45.0


def test_unresolved_mdwarf_companion_does_not_mimic_dyson_shell():
    """Unresolved G2V + M3V companion must NOT trigger the joint Dyson detector."""
    rng = np.random.default_rng(303)
    t, r, d, ag = _realistic_fgk_hosts(300, rng)
    f_ref = solid_angle_star(r, d)[:, None] * planck_bnu_jy_sr(LAMBDA_M[None, :], t[:, None])
    df_ref = _synthesize_catalog_from_fluxes(f_ref, d, ag, rng)
    locus = fit_color_locus(df_ref)

    f_bin = (
        solid_angle_star(1.0, 40.0) * planck_bnu_jy_sr(LAMBDA_M, 5772.0)
        + solid_angle_star(0.35, 40.0) * planck_bnu_jy_sr(LAMBDA_M, 3200.0)
    )[None, :]
    df_bin = _synthesize_catalog_from_fluxes(
        f_bin, np.array([40.0]), np.array([0.01]), rng, ruwe_override=np.array([1.10])
    )
    ra = score_model_a(df_bin, locus)
    rb = score_model_b(df_bin, force_polish_all=True)
    assert not (bool(ra["model_a_pass"].iloc[0]) and bool(rb["model_b_pass"].iloc[0]))


def test_riello_c_star_and_simbad_vetoes():
    """Verify Riello C* vetoes blended sources and SIMBAD classifier vetoes known contaminants."""
    c_star_clean, sig = compute_riello_c_star(np.array([0.82]), np.array([1.201]), np.array([10.0]))
    assert abs(c_star_clean[0]) < 5.0 * sig[0]
    c_star_blend, sig_b = compute_riello_c_star(np.array([0.82]), np.array([1.45]), np.array([10.0]))
    assert abs(c_star_blend[0]) > 5.0 * sig_b[0]

    for bad_otype in ["Y*O", "TT*", "SB*", "EB*", "RG*", "G", "AGN", "PN"]:
        vetoed, _ = classify_simbad_otype(bad_otype)
        assert vetoed, f"Expected SIMBAD otype {bad_otype} to be vetoed"
    for ok_otype in ["*", "PM*", "HighPM*"]:
        vetoed, _ = classify_simbad_otype(ok_otype)
        assert not vetoed, f"Expected SIMBAD otype {ok_otype} not to be vetoed"


def test_irsa_embedded_vetting_rules():
    """Regression test: embedded IRSA AllWISE diagnostics veto blends/poor PSF/low SNR without remote timeout."""
    df = pd.DataFrame([
        {"source_id": 1, "allwise_designation": "J0000+0000", "w3snr": 25.0, "w4snr": 10.0, "w3rchi2": 1.2, "w4rchi2": 1.1, "nb": 1, "na": 0},
        {"source_id": 2, "allwise_designation": "J0000+0001", "w3snr": 25.0, "w4snr": 10.0, "w3rchi2": 1.2, "w4rchi2": 1.1, "nb": 2, "na": 0},
        {"source_id": 3, "allwise_designation": "J0000+0002", "w3snr": 25.0, "w4snr": 10.0, "w3rchi2": 8.5, "w4rchi2": 1.1, "nb": 1, "na": 0},
        {"source_id": 4, "allwise_designation": "J0000+0003", "w3snr": 2.1, "w4snr": 1.0, "w3rchi2": 1.2, "w4rchi2": 1.1, "nb": 1, "na": 0},
    ])
    out = query_irsa_allwise_vetting(df)
    assert list(out["irsa_pass"]) == [True, False, False, False]
    assert "blended_nb=2" in out.loc[1, "irsa_veto_reason"]
    assert "poor_w3_psf_rchi2" in out.loc[2, "irsa_veto_reason"]
    assert "low_w3snr" in out.loc[3, "irsa_veto_reason"]


def test_poisson_ul95_denominator_and_completeness_enforcement():
    """Regression test (FATAL #1): 95% Poisson UL must use N_eff = N_clean * completeness, never unvetoed N_ms."""
    from src.run_unblind import compute_poisson_ul95

    ul_full = compute_poisson_ul95(n_clean=19849, completeness=1.0, n_obs=0)
    assert abs(ul_full["n_eff"] - 19849.0) < 1e-9
    assert abs(ul_full["ul95"] - (-np.log(0.05) / 19849.0)) < 1e-10

    ul_boundary = compute_poisson_ul95(n_clean=19849, completeness=0.60, n_obs=0)
    assert abs(ul_boundary["n_eff"] - 19849.0 * 0.60) < 1e-6
    assert ul_boundary["ul95"] > ul_full["ul95"] * 1.65

    with pytest.raises(ValueError):
        compute_poisson_ul95(n_clean=0, completeness=1.0)
    with pytest.raises(ValueError):
        compute_poisson_ul95(n_clean=100, completeness=0.0)
    with pytest.raises(ValueError):
        compute_poisson_ul95(n_clean=100, completeness=1.2)


def test_2mass_ks_uncertainty_veto_overrides_hardcoded_aaa():
    """Regression test (MINOR #2): NaN or >0.10 mag ks_msigcom must fail c2_tmass_pass even if tm_ph_qual=='AAA'."""
    rng = np.random.default_rng(404)
    t, r, d, ag = _realistic_fgk_hosts(3, rng)
    f = solid_angle_star(r, d)[:, None] * planck_bnu_jy_sr(LAMBDA_M[None, :], t[:, None])
    df = _synthesize_catalog_from_fluxes(f, d, ag, rng)
    df["tm_ph_qual"] = "AAA"
    df.loc[0, "ks_msigcom"] = 0.025
    df.loc[1, "ks_msigcom"] = np.nan
    df.loc[2, "ks_msigcom"] = 0.22
    rc = score_model_c_catalog(df)
    assert list(rc["c2_tmass_pass"]) == [True, False, False]


def test_simbad_network_error_fails_closed(monkeypatch):
    """Regression test (MINOR #3): SIMBAD TAP network errors must fail closed (simbad_pass == False)."""
    import requests
    from src.model_c import query_simbad_vetting

    def _boom(*args, **kwargs):
        raise requests.ConnectionError("simulated outage")

    monkeypatch.setattr(requests, "post", _boom)
    cands = pd.DataFrame([{"source_id": 12345, "ra": 10.0, "dec": -10.0}])
    out = query_simbad_vetting(cands)
    assert not bool(out.loc[0, "simbad_pass"])
    assert "query_error_fail_closed" in out.loc[0, "simbad_category"]
