import numpy as np
import pandas as pd

from mdwarf_biosignature_atlas.tess import (
    _count_outlier_groups,
    _outlier_groups_mask,
    activity_score,
    build_tess_host_table,
    detrend_flux,
    extract_tic_number,
)


def test_extract_tic_number():
    assert extract_tic_number("TIC 188580272") == "188580272"
    assert extract_tic_number(pd.NA) is None


def test_count_outlier_groups():
    flags = np.array([False, True, True, False, True, False])
    assert _count_outlier_groups(flags, min_consecutive_points=1) == 2
    assert _count_outlier_groups(flags, min_consecutive_points=3) == 0


def test_outlier_groups_mask_keeps_only_sustained_events():
    flags = np.array([False, True, True, True, False, True, False])
    mask = _outlier_groups_mask(flags, min_consecutive_points=3)

    assert mask.tolist() == [False, True, True, True, False, False, False]


def test_activity_score_uses_flare_and_variability_thresholds():
    assert activity_score(3, 12_000.0, 6_000.0) == 4
    assert activity_score(0, 50_000.0, 50_000.0) == 0


def test_detrend_flux_removes_slow_trend():
    time = np.linspace(0, 2, 200)
    flux = 1.0 + 0.02 * time + 0.001 * np.sin(2 * np.pi * time * 10)
    trend = detrend_flux(time, flux, cadence_minutes=14.4, window_days=0.5)
    normalized = flux / trend - 1.0

    assert abs(np.nanmedian(normalized)) < 1e-3


def test_build_tess_host_table_filters_by_best_planet_score():
    targets = pd.DataFrame(
        {
            "host_key": ["a", "a", "b"],
            "hostname": ["A", "A", "B"],
            "gaia_source_id": ["1", "1", "2"],
            "tic_id": ["TIC 1", "TIC 1", "TIC 2"],
            "ra": [1.0, 1.0, 2.0],
            "dec": [1.0, 1.0, 2.0],
            "atlas_priority_seed": [4, 2, 1],
            "is_rocky_candidate": [True, False, False],
            "is_temperate_candidate": [True, False, False],
            "is_transiting": [True, False, False],
            "sy_dist": [10.0, 10.0, 20.0],
        }
    )

    hosts = build_tess_host_table(targets, min_planet_followup_score=4)

    assert hosts["hostname"].tolist() == ["A"]
    assert hosts["planet_followup_score"].tolist() == [5]
