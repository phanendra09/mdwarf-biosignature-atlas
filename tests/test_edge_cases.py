"""Edge-case tests for robustness against malformed or extreme inputs.

These tests verify that every pipeline stage handles degenerate data
(empty tables, all-NaN values, single rows, zero/negative parameters)
without crashing.
"""

import numpy as np
import pandas as pd

from mdwarf_biosignature_atlas.completeness import compute_sample_completeness
from mdwarf_biosignature_atlas.scoring import build_risk_atlas
from mdwarf_biosignature_atlas.sensitivity import Thresholds, reclassify_atlas
from mdwarf_biosignature_atlas.targets import (
    add_first_pass_flags,
    extract_gaia_source_id,
    make_host_key,
    prepare_targets,
)
from mdwarf_biosignature_atlas.tess import (
    _count_outlier_groups,
    _continuous_segments,
    _odd_window_length,
    _outlier_groups_mask,
    activity_score,
    detrend_flux,
)
from mdwarf_biosignature_atlas.uv import (
    add_uv_flux_metrics,
    flux_density_at_orbit_erg_s_cm2_hz,
)
from mdwarf_biosignature_atlas.validation import validate_against_literature


# --- targets.py edge cases ---

def test_extract_gaia_source_id_handles_empty_string():
    assert extract_gaia_source_id("") is None


def test_extract_gaia_source_id_handles_nonsense():
    assert extract_gaia_source_id("not_a_number") is None


def test_make_host_key_with_nan_gaia():
    assert make_host_key("Star X", pd.NA).startswith("name:")


def test_add_first_pass_flags_all_nan_temperatures():
    df = pd.DataFrame({
        "st_teff": [pd.NA, pd.NA],
        "pl_rade": [1.0, pd.NA],
        "pl_eqt": [pd.NA, pd.NA],
    })
    out = add_first_pass_flags(df)
    assert out["is_cool_host"].eq(False).all()
    # Row 0: rocky_candidate=True (+1), everything else NaN → seed=1
    # Row 1: all NaN → seed=0
    assert out.loc[0, "atlas_priority_seed"] == 1
    assert out.loc[1, "atlas_priority_seed"] == 0


def test_add_first_pass_flags_zero_radius():
    df = pd.DataFrame({
        "st_teff": [3200],
        "pl_rade": [0.0],
        "pl_eqt": [280],
        "tran_flag": [1],
    })
    out = add_first_pass_flags(df)
    assert not out.loc[0, "is_rocky_candidate"]


def test_add_first_pass_flags_negative_radius():
    df = pd.DataFrame({
        "st_teff": [3200],
        "pl_rade": [-1.0],
        "pl_eqt": [280],
        "tran_flag": [1],
    })
    out = add_first_pass_flags(df)
    assert not out.loc[0, "is_rocky_candidate"]


# --- tess.py edge cases ---

def test_count_outlier_groups_empty():
    assert _count_outlier_groups(np.array([]), min_consecutive_points=1) == 0


def test_count_outlier_groups_all_true():
    flags = np.ones(10, dtype=bool)
    assert _count_outlier_groups(flags, min_consecutive_points=5) == 1


def test_outlier_groups_mask_all_false():
    mask = _outlier_groups_mask(np.zeros(10, dtype=bool))
    assert not mask.any()


def test_continuous_segments_empty():
    assert _continuous_segments(np.array([]), 0.01) == []


def test_continuous_segments_single_point():
    segments = _continuous_segments(np.array([1.0]), 0.01)
    assert len(segments) == 1


def test_continuous_segments_detects_gap():
    time = np.array([0.0, 0.01, 0.02, 0.5, 0.51])  # gap at 0.5
    segments = _continuous_segments(time, cadence_days=0.01, max_gap_factor=5.0)
    assert len(segments) == 2


def test_odd_window_length_too_few_points():
    assert _odd_window_length(3, 51, minimum=5) is None


def test_odd_window_length_ensures_odd():
    w = _odd_window_length(100, 50)
    assert w is not None
    assert w % 2 == 1


def test_detrend_flux_constant_flux():
    """Constant flux should detrend to nearly zero residual."""
    time = np.linspace(0, 2, 200)
    flux = np.ones_like(time)
    trend = detrend_flux(time, flux, cadence_minutes=14.4)
    normalized = flux / trend - 1.0
    assert np.abs(normalized).max() < 1e-10


def test_detrend_flux_very_short_lightcurve():
    """Short lightcurve should fall back to median detrending."""
    time = np.linspace(0, 0.1, 10)
    flux = np.ones_like(time) * 100
    trend = detrend_flux(time, flux, cadence_minutes=14.4)
    assert np.all(np.isfinite(trend))


def test_activity_score_zero_flares():
    assert activity_score(0, 50000.0, 50000.0) == 0


def test_activity_score_handles_nan_metrics():
    assert activity_score(1, pd.NA, pd.NA) == 1


# --- uv.py edge cases ---

def test_flux_density_at_orbit_handles_nan_inputs():
    result = flux_density_at_orbit_erg_s_cm2_hz(
        pd.Series([pd.NA]), pd.Series([10.0]), pd.Series([0.05])
    )
    assert pd.isna(result.iloc[0])


def test_flux_density_at_orbit_handles_zero_orbit():
    result = flux_density_at_orbit_erg_s_cm2_hz(
        pd.Series([1.0]), pd.Series([10.0]), pd.Series([0.0])
    )
    # Division by zero → inf
    assert result.iloc[0] == float("inf") or pd.isna(result.iloc[0])


def test_add_uv_flux_metrics_empty_dataframe():
    df = pd.DataFrame({
        "galex_nuv_flux": pd.Series(dtype=float),
        "galex_nuv_mag": pd.Series(dtype=float),
        "galex_fuv_flux": pd.Series(dtype=float),
        "galex_fuv_mag": pd.Series(dtype=float),
        "sy_dist": pd.Series(dtype=float),
        "pl_orbsmax": pd.Series(dtype=float),
    })
    out = add_uv_flux_metrics(df)
    assert len(out) == 0
    assert "stellar_uv_exposure_score" in out.columns


# --- scoring.py edge cases ---

def test_build_risk_atlas_empty_targets():
    targets = pd.DataFrame(columns=[
        "pl_name", "hostname", "gaia_source_id", "host_key",
        "st_teff", "pl_rade", "pl_eqt", "sy_kmag", "sy_snum",
        "is_cool_host", "is_very_cool_host", "is_rocky_core",
        "is_super_earth", "is_rocky_candidate", "is_strict_hz",
        "is_temperate_wide", "is_temperate_candidate", "is_transiting",
        "atlas_priority_seed", "tran_flag",
    ])
    atlas = build_risk_atlas(targets)
    assert len(atlas) == 0
    assert "atlas_class" in atlas.columns


def test_build_risk_atlas_all_nan_externals():
    """Atlas should handle a target table with no external data gracefully."""
    targets = prepare_targets(pd.DataFrame({
        "pl_name": ["X b"],
        "hostname": ["X"],
        "gaia_dr3_id": [pd.NA],
        "tic_id": [pd.NA],
        "ra": [1.0],
        "dec": [1.0],
        "sy_dist": [pd.NA],
        "sy_kmag": [pd.NA],
        "sy_snum": [pd.NA],
        "st_teff": [3200.0],
        "pl_rade": [pd.NA],
        "pl_eqt": [pd.NA],
    }))
    atlas = build_risk_atlas(targets)
    assert len(atlas) == 1
    assert atlas.iloc[0]["atlas_class"] != ""


# --- sensitivity.py edge cases ---

def test_reclassify_atlas_empty():
    empty = pd.DataFrame()
    result = reclassify_atlas(empty, Thresholds())
    assert result.empty


# --- validation.py edge cases ---

def test_validate_against_literature_empty_atlas():
    result = validate_against_literature(pd.DataFrame())
    assert not result.empty
    # Stars with known planets should be "missing_from_atlas"
    # Stars without known planets should be "no_known_planet"
    valid_agreements = {"missing_from_atlas", "no_known_planet"}
    assert result["agreement"].isin(valid_agreements).all()
    # At least one should be "no_known_planet" (GJ 1243, EV Lac, AD Leo, YZ CMi)
    assert (result["agreement"] == "no_known_planet").sum() >= 4


# --- completeness.py edge cases ---

def test_compute_sample_completeness_empty():
    result = compute_sample_completeness(pd.DataFrame())
    assert result.empty
