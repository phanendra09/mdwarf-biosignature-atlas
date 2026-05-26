import pandas as pd
import numpy as np

from mdwarf_biosignature_atlas.bootstrap import (
    _symmetric_error,
    _uncertainty_coverage,
    _perturb_targets,
    bootstrap_classifications,
    write_bootstrap_report,
)
from mdwarf_biosignature_atlas.targets import prepare_targets


def _make_targets(overrides: dict | None = None) -> pd.DataFrame:
    base = {
        "pl_name": ["Firm b"],
        "hostname": ["Firm"],
        "gaia_dr3_id": ["Gaia DR3 1"],
        "tic_id": ["TIC 1"],
        "ra": [1.0],
        "dec": [2.0],
        "sy_dist": [10.0],
        "sy_disterr1": [0.1],
        "sy_disterr2": [-0.1],
        "sy_kmag": [8.0],
        "sy_snum": [1],
        "st_teff": [3200.0],
        "st_tefferr1": [50.0],
        "st_tefferr2": [-50.0],
        "pl_rade": [1.0],
        "pl_radeerr1": [0.05],
        "pl_radeerr2": [-0.05],
        "pl_eqt": [280.0],
        "pl_eqterr1": [10.0],
        "pl_eqterr2": [-10.0],
        "pl_insol": [0.8],
        "pl_insolerr1": [0.05],
        "pl_insolerr2": [-0.05],
        "pl_orbsmax": [0.05],
        "pl_orbsmaxerr1": [0.001],
        "pl_orbsmaxerr2": [-0.001],
        "tran_flag": [1],
    }
    if overrides:
        base.update(overrides)
    return prepare_targets(pd.DataFrame(base))


def test_symmetric_error_uses_larger_absolute():
    row = pd.Series({"pl_radeerr1": 0.05, "pl_radeerr2": -0.08})
    assert _symmetric_error(row, "pl_rade") == 0.08


def test_symmetric_error_returns_zero_for_missing():
    row = pd.Series({"hostname": "X"})
    assert _symmetric_error(row, "pl_rade") == 0.0


def test_uncertainty_coverage_counts_available_error_bars():
    row = _make_targets().iloc[0]

    with_uncertainty, available, fraction = _uncertainty_coverage(row)

    assert with_uncertainty == 6
    assert available == 6
    assert fraction == 1.0


def test_perturb_targets_preserves_shape():
    targets = _make_targets()
    rng = np.random.default_rng(42)
    perturbed = _perturb_targets(targets, rng)
    assert perturbed.shape == targets.shape
    assert set(perturbed.columns) == set(targets.columns)


def test_perturb_targets_keeps_positive_values():
    targets = _make_targets()
    rng = np.random.default_rng(42)
    perturbed = _perturb_targets(targets, rng)
    assert perturbed["pl_rade"].iloc[0] > 0
    assert perturbed["st_teff"].iloc[0] > 0


def test_bootstrap_deep_interior_planet_has_high_confidence():
    """A planet well inside classification boundaries should have confidence ~1.0."""
    targets = _make_targets({
        "pl_rade": [1.0],
        "pl_radeerr1": [0.02],   # very small error
        "pl_radeerr2": [-0.02],
        "pl_eqt": [280.0],
        "pl_eqterr1": [5.0],    # very small error
        "pl_eqterr2": [-5.0],
    })

    result = bootstrap_classifications(targets, n_draws=50, seed=42)
    assert len(result) == 1
    assert result.loc[0, "class_confidence"] >= 0.8
    assert "baseline_class" in result.columns
    assert "boundary_flag" in result.columns


def test_bootstrap_boundary_planet_produces_valid_output():
    """A planet at a classification edge should produce valid bootstrap output."""
    # pl_eqt = 375 is exactly at the temperate_candidate boundary.
    # With large uncertainty, some draws will push it above 375K.
    targets = _make_targets({
        "pl_rade": [1.0],
        "pl_radeerr1": [0.02],
        "pl_radeerr2": [-0.02],
        "pl_eqt": [375.0],
        "pl_eqterr1": [80.0],
        "pl_eqterr2": [-80.0],
    })

    galex = pd.DataFrame({
        "host_key": targets["host_key"].tolist(),
        "galex_match_count": [1],
        "galex_nuv_mag": [16.0],
        "galex_nuv_flux": [10.0],
        "galex_fuv_mag": [17.0],
        "galex_fuv_flux": [5.0],
    })

    result = bootstrap_classifications(
        targets, galex=galex, n_draws=100, seed=42,
    )
    assert len(result) == 1
    assert 0 <= result.loc[0, "class_confidence"] <= 1.0
    assert result.loc[0, "second_class_fraction"] >= 0.0
    if result.loc[0, "second_class_fraction"] > 0:
        assert result.loc[0, "second_most_common_class"] != result.loc[0, "baseline_class"]


def test_bootstrap_output_columns():
    targets = _make_targets()
    result = bootstrap_classifications(targets, n_draws=10, seed=42)

    expected = {
        "pl_name", "host_key", "baseline_class", "class_confidence",
        "boundary_flag", "second_most_common_class", "second_class_fraction",
        "perturbed_parameter_count", "perturbable_parameter_count",
        "uncertainty_coverage_fraction",
    }
    assert expected.issubset(set(result.columns))


def test_write_bootstrap_report_writes_csv(tmp_path):
    targets = _make_targets()
    output = tmp_path / "bootstrap.csv"

    written = write_bootstrap_report(targets, n_draws=5, seed=42, output_path=output)
    result = pd.read_csv(written)

    assert written == output
    assert len(result) == 1
    assert "class_confidence" in result.columns
