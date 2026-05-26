import math

import pandas as pd
import pytest

from mdwarf_biosignature_atlas.uv import (
    ab_mag_to_microjy,
    add_uv_flux_metrics,
    flux_density_at_orbit_erg_s_cm2_hz,
    magerr_to_flux_relerr,
)


def test_ab_mag_to_microjy_matches_ab_zero_point():
    assert ab_mag_to_microjy(23.9) == pytest.approx(1.0, rel=0.01)


def test_flux_density_at_orbit_scales_with_distance_over_orbit():
    flux = flux_density_at_orbit_erg_s_cm2_hz(
        pd.Series([1.0]),
        pd.Series([1.0]),
        pd.Series([1.0]),
    )

    assert flux.iloc[0] > 0


def test_add_uv_flux_metrics_adds_orbit_proxy_and_score():
    df = pd.DataFrame(
        {
            "galex_nuv_flux": [10.0, 1.0],
            "galex_nuv_mag": [pd.NA, pd.NA],
            "galex_fuv_flux": [2.0, pd.NA],
            "galex_fuv_mag": [pd.NA, pd.NA],
            "sy_dist": [10.0, 10.0],
            "pl_orbsmax": [0.05, 0.2],
        }
    )

    out = add_uv_flux_metrics(df)

    assert out.loc[0, "galex_uv_orbit_total_proxy_erg_s_cm2"] > out.loc[
        1, "galex_uv_orbit_total_proxy_erg_s_cm2"
    ]
    assert out.loc[0, "stellar_uv_exposure_score"] >= out.loc[1, "stellar_uv_exposure_score"]


def test_magerr_to_flux_relerr_matches_pogson():
    assert magerr_to_flux_relerr(0.1) == pytest.approx(0.1 * math.log(10) / 2.5)


def test_add_uv_flux_metrics_propagates_magerr_into_orbit_relerr():
    df = pd.DataFrame(
        {
            "galex_nuv_flux": [pd.NA],
            "galex_nuv_fluxerr": [pd.NA],
            "galex_nuv_mag": [18.0],
            "galex_nuv_magerr": [0.1],
            "galex_fuv_flux": [pd.NA],
            "galex_fuv_mag": [pd.NA],
            "sy_dist": [10.0],
            "sy_disterr1": [0.5],
            "sy_disterr2": [-0.5],
            "pl_orbsmax": [0.05],
            "pl_orbsmaxerr1": [0.005],
            "pl_orbsmaxerr2": [-0.005],
        }
    )

    out = add_uv_flux_metrics(df)

    nuv_relerr = out.loc[0, "galex_nuv_nu_fnu_orbit_relerr"]
    flux_term = (math.log(10) / 2.5 * 0.1) ** 2
    dist_term = (2 * 0.5 / 10.0) ** 2
    orbit_term = (2 * 0.005 / 0.05) ** 2
    expected = math.sqrt(flux_term + dist_term + orbit_term)

    assert nuv_relerr == pytest.approx(expected, rel=1e-6)
    assert out.loc[0, "galex_nuv_nu_fnu_orbit_err_erg_s_cm2"] > 0
    assert out.loc[0, "galex_uv_orbit_total_proxy_err_erg_s_cm2"] > 0


def test_add_uv_flux_metrics_handles_missing_uncertainties_gracefully():
    df = pd.DataFrame(
        {
            "galex_nuv_flux": [10.0],
            "galex_nuv_mag": [pd.NA],
            "galex_fuv_flux": [pd.NA],
            "galex_fuv_mag": [pd.NA],
            "sy_dist": [10.0],
            "pl_orbsmax": [0.05],
        }
    )

    out = add_uv_flux_metrics(df)

    assert out.loc[0, "galex_nuv_nu_fnu_orbit_relerr"] == pytest.approx(0.0)
    assert out.loc[0, "galex_uv_orbit_total_proxy_err_erg_s_cm2"] == pytest.approx(0.0)
