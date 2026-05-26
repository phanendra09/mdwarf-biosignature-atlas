import pytest
import pandas as pd
from unittest.mock import patch
from astropy.table import Table

from mdwarf_biosignature_atlas.galex import (
    propagate_position,
    select_best_galex_match,
    build_unique_host_table,
    empty_match,
    query_galex_host,
    fetch_galex_matches,
)


def test_select_best_galex_match_uses_nearest_source():
    host = pd.Series(
        {
            "host_key": "gaia_dr3:1",
            "hostname": "Demo",
            "gaia_source_id": "1",
            "ra": 1.0,
            "dec": 2.0,
            "galex_query_ra": 1.1,
            "galex_query_dec": 2.1,
            "galex_query_epoch": 2010.0,
            "galex_pm_correction_arcsec": 1.5,
        }
    )
    matches = pd.DataFrame(
        {
            "distance_arcmin": [0.10, 0.01],
            "objID": [10, 20],
            "ra": [1.0, 1.2],
            "dec": [2.0, 2.2],
            "nuv_mag": [18.0, 19.0],
        }
    )

    out = select_best_galex_match(host, matches)

    assert out["galex_objid"] == 20
    assert out["galex_ra"] == 1.2
    assert out["galex_dec"] == 2.2
    assert out["galex_best_sep_arcsec"] == 0.6
    assert out["galex_query_ra"] == 1.1


def test_propagate_position_applies_pmra_cosdec_and_pmdec():
    ra, dec, correction = propagate_position(
        ra_deg=10.0,
        dec_deg=0.0,
        pmra_masyr=1000.0,
        pmdec_masyr=-500.0,
        from_epoch=2016.0,
        to_epoch=2010.0,
    )

    assert ra == pytest.approx(9.9983333333)
    assert dec == pytest.approx(0.0008333333)
    assert correction == pytest.approx(6.7082039)


def test_build_unique_host_table_applies_proper_motion():
    targets = pd.DataFrame({
        "host_key": ["GJ_1234", "GJ_1234"],
        "hostname": ["GJ 1234", "GJ 1234"],
        "gaia_source_id": ["12345", "12345"],
        "ra": [10.0, 10.0],
        "dec": [20.0, 20.0],
        "sy_kmag": [6.5, 6.5],
        "atlas_priority_seed": [1, 1],
        "sy_dist": [10.0, 10.0]
    })
    gaia = pd.DataFrame({
        "host_key": ["GJ_1234"],
        "gaia_source_id": ["12345"],
        "ra": [10.0],
        "dec": [20.0],
        "pmra": [1000.0],
        "pmdec": [-500.0],
        "ref_epoch": [2016.0]
    })

    hosts = build_unique_host_table(targets, gaia=gaia, galex_query_epoch=2010.0)
    assert len(hosts) == 1
    assert hosts.iloc[0]["galex_query_ra"] == pytest.approx(9.998226, abs=1e-5)
    assert hosts.iloc[0]["galex_query_dec"] == pytest.approx(20.000833, abs=1e-5)


def test_empty_match_populates_nas():
    host = pd.Series({
        "host_key": "GJ_1234",
        "hostname": "GJ 1234",
        "gaia_source_id": "12345",
        "ra": 10.0,
        "dec": 20.0
    })
    out = empty_match(host)
    assert out["host_key"] == "GJ_1234"
    assert out["galex_match_count"] == 0
    assert pd.isna(out["galex_objid"])


@patch("astroquery.mast.Catalogs.query_region")
def test_query_galex_host_success(mock_query):
    mock_table = Table({
        "distance_arcmin": [0.05],
        "objID": ["GALEX_1"],
        "ra": [10.001],
        "dec": [20.001],
        "survey": ["AIS"],
        "band": ["NUV"],
        "nuv_mag": [18.0]
    })
    mock_query.return_value = mock_table

    host = pd.Series({
        "host_key": "GJ_1234",
        "hostname": "GJ 1234",
        "gaia_source_id": "12345",
        "ra": 10.0,
        "dec": 20.0,
        "galex_query_ra": 10.0,
        "galex_query_dec": 20.0
    })

    out = query_galex_host(host, radius_arcsec=10.0)
    assert out["galex_match_count"] == 1
    assert out["galex_objid"] == "GALEX_1"
    assert out["galex_best_sep_arcsec"] == pytest.approx(3.0)


@patch("astroquery.mast.Catalogs.query_region")
def test_query_galex_host_no_matches(mock_query):
    mock_query.return_value = Table()

    host = pd.Series({
        "host_key": "GJ_1234",
        "hostname": "GJ 1234",
        "gaia_source_id": "12345",
        "ra": 10.0,
        "dec": 20.0
    })

    out = query_galex_host(host)
    assert out["galex_match_count"] == 0


@patch("mdwarf_biosignature_atlas.galex.query_galex_host")
def test_fetch_galex_matches_processes_pending(mock_query_single):
    mock_query_single.return_value = {"host_key": "GJ_2", "galex_match_count": 1}
    hosts = pd.DataFrame({
        "host_key": ["GJ_1", "GJ_2"],
        "hostname": ["GJ 1", "GJ 2"],
        "gaia_source_id": ["1", "2"],
        "ra": [10.0, 20.0],
        "dec": [10.0, 20.0]
    })
    existing = pd.DataFrame({
        "host_key": ["GJ_1"],
        "galex_match_count": [0]
    })

    res = fetch_galex_matches(hosts, existing=existing, sleep_seconds=0.0)
    assert len(res) == 2
    mock_query_single.assert_called_once()
