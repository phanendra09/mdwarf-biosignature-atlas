import pandas as pd
import pytest
from unittest.mock import MagicMock, patch

from mdwarf_biosignature_atlas.gaia import (
    _angular_separation_arcsec,
    _clean_source_ids,
    fetch_gaia_sources,
    build_gaia_host_table,
    fetch_gaia_neighbors_for_host,
    fetch_gaia_neighbors,
)


def test_angular_separation_arcsec_small_offset():
    sep = _angular_separation_arcsec(
        pd.Series([10.0, 10.0 + 1 / 3600]),
        pd.Series([0.0, 0.0]),
        10.0,
        0.0,
    )
    assert sep.iloc[0] == pytest.approx(0)
    assert sep.iloc[1] == pytest.approx(1, rel=1e-5)


def test_clean_source_ids_removes_nans_and_duplicates():
    input_ids = [12345, pd.NA, 12345, None, " 67890 ", float("nan")]
    cleaned = _clean_source_ids(pd.Series(input_ids))
    assert cleaned == ["12345", "67890"]


@patch("requests.get")
def test_fetch_gaia_sources_queries_correctly(mock_get):
    mock_resp = MagicMock()
    mock_resp.ok = True
    mock_resp.text = "source_id,ra,dec,parallax,ruwe\n12345,10.0,20.0,15.5,1.1\n"
    mock_get.return_value = mock_resp

    res = fetch_gaia_sources(["12345"], chunk_size=200, sleep_seconds=0.0)
    assert len(res) == 1
    assert res.iloc[0]["source_id"] == "12345"
    assert res.iloc[0]["ra"] == 10.0
    mock_get.assert_called_once()


@patch("requests.get")
def test_fetch_gaia_sources_raises_on_error(mock_get):
    mock_resp = MagicMock()
    mock_resp.ok = False
    mock_resp.text = "Internal Server Error"
    mock_get.return_value = mock_resp

    with pytest.raises(RuntimeError, match="Gaia TAP failed"):
        fetch_gaia_sources(["12345"], sleep_seconds=0.0)


def test_fetch_gaia_sources_empty():
    res = fetch_gaia_sources([], sleep_seconds=0.0)
    assert res.empty


@patch("mdwarf_biosignature_atlas.gaia.fetch_gaia_sources")
def test_build_gaia_host_table_merges(mock_fetch):
    mock_fetch.return_value = pd.DataFrame({
        "source_id": ["12345"],
        "ra": [10.0],
        "dec": [20.0]
    })
    targets = pd.DataFrame({
        "host_key": ["GJ_1234"],
        "hostname": ["GJ 1234"],
        "gaia_source_id": ["12345"]
    })
    res = build_gaia_host_table(targets)
    assert "host_key" in res.columns
    assert "ra" in res.columns
    assert res.iloc[0]["ra"] == 10.0


@patch("requests.get")
def test_fetch_gaia_neighbors_for_host(mock_get):
    mock_resp = MagicMock()
    mock_resp.ok = True
    mock_resp.text = "source_id,ra,dec,phot_g_mean_mag\n67890,10.001,20.0,12.0\n"
    mock_get.return_value = mock_resp

    host = pd.Series({
        "host_key": "GJ_1234",
        "hostname": "GJ 1234",
        "gaia_source_id": "12345",
        "ra": 10.0,
        "dec": 20.0,
        "phot_g_mean_mag": 10.0
    })

    neighbors = fetch_gaia_neighbors_for_host(host, radius_arcsec=30.0, mag_limit=21.0)
    assert len(neighbors) == 1
    assert neighbors.iloc[0]["host_key"] == "GJ_1234"
    assert neighbors.iloc[0]["hostname"] == "GJ 1234"
    assert neighbors.iloc[0]["neighbor_sep_arcsec"] == pytest.approx(3.38289, abs=1e-3)
    assert neighbors.iloc[0]["delta_g_mag"] == 2.0


@patch("requests.get")
def test_fetch_gaia_neighbors_for_host_empty(mock_get):
    mock_resp = MagicMock()
    mock_resp.ok = True
    mock_resp.text = "source_id,ra,dec,phot_g_mean_mag\n"
    mock_get.return_value = mock_resp

    host = pd.Series({
        "host_key": "GJ_1234",
        "hostname": "GJ 1234",
        "gaia_source_id": "12345",
        "ra": 10.0,
        "dec": 20.0,
    })

    neighbors = fetch_gaia_neighbors_for_host(host)
    assert neighbors.empty


@patch("mdwarf_biosignature_atlas.gaia.fetch_gaia_neighbors_for_host")
def test_fetch_gaia_neighbors_concatenates(mock_fetch_single):
    mock_fetch_single.return_value = pd.DataFrame({
        "host_key": ["GJ_1234"],
        "hostname": ["GJ 1234"],
        "source_id": ["67890"]
    })
    hosts = pd.DataFrame({
        "host_key": ["GJ_1234", "GJ_1234"],
        "hostname": ["GJ 1234", "GJ 1234"],
        "gaia_source_id": ["12345", "12345"]
    })
    res = fetch_gaia_neighbors(hosts, sleep_seconds=0.0)
    assert len(res) == 1
    assert mock_fetch_single.call_count == 1
