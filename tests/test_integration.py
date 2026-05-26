"""End-to-end integration test for the full atlas pipeline.

Verifies that a synthetic target table can flow through:
    prepare_targets → build_risk_atlas → compute_sample_completeness
    → run_sensitivity_analysis → validate_against_literature
    → build_high_value_vetting_table → build_rule_based_vetting_recommendations
without errors, and that the output structure is self-consistent.
"""

import pandas as pd

from mdwarf_biosignature_atlas.completeness import compute_sample_completeness
from mdwarf_biosignature_atlas.reporting import (
    build_high_value_vetting_table,
    build_manual_vetting_template,
    render_results_summary,
)
from mdwarf_biosignature_atlas.scoring import build_risk_atlas
from mdwarf_biosignature_atlas.sensitivity import run_sensitivity_analysis
from mdwarf_biosignature_atlas.targets import prepare_targets
from mdwarf_biosignature_atlas.validation import validate_against_literature
from mdwarf_biosignature_atlas.vetting import (
    build_rule_based_vetting_recommendations,
    render_publication_readiness,
)


def _synthetic_targets() -> pd.DataFrame:
    """Create a minimal but realistic multi-planet target table."""
    return pd.DataFrame({
        "pl_name": [
            "SynthA b", "SynthA c", "SynthB b", "SynthC b",
            "SynthD b", "SynthE b",
        ],
        "hostname": [
            "SynthA", "SynthA", "SynthB", "SynthC",
            "SynthD", "SynthE",
        ],
        "gaia_dr3_id": [
            "Gaia DR3 100", "Gaia DR3 100", "Gaia DR3 200",
            "Gaia DR3 300", "Gaia DR3 400", "Gaia DR3 500",
        ],
        "tic_id": ["TIC 1", "TIC 1", "TIC 2", "TIC 3", "TIC 4", "TIC 5"],
        "ra": [10.0, 10.0, 20.0, 30.0, 40.0, 50.0],
        "dec": [1.0, 1.0, 2.0, 3.0, 4.0, 5.0],
        "sy_dist": [10.0, 10.0, 20.0, 5.0, 50.0, 30.0],
        "sy_disterr1": [0.5, 0.5, 1.0, 0.2, 2.5, 1.5],
        "sy_disterr2": [-0.5, -0.5, -1.0, -0.2, -2.5, -1.5],
        "sy_kmag": [8.0, 8.0, 9.0, 7.0, 10.0, 8.5],
        "sy_snum": [1, 1, 2, 1, 1, 1],
        "st_teff": [3200, 3200, 3800, 3000, 3500, 3300],
        "st_rad": [0.3, 0.3, 0.5, 0.15, 0.4, 0.25],
        "pl_rade": [1.1, 2.5, 1.6, 0.8, 1.0, 1.3],
        "pl_radeerr1": [0.1, 0.2, 0.15, 0.05, 0.1, 0.1],
        "pl_radeerr2": [-0.1, -0.2, -0.15, -0.05, -0.1, -0.1],
        "pl_eqt": [280, 600, 320, 250, 180, 290],
        "pl_eqterr1": [10, 20, 15, 8, 12, 10],
        "pl_eqterr2": [-10, -20, -15, -8, -12, -10],
        "pl_insol": [0.8, 5.0, 1.5, 0.5, 0.3, 0.9],
        "pl_orbsmax": [0.05, 0.01, 0.08, 0.03, 0.12, 0.04],
        "pl_orbsmaxerr1": [0.005, 0.001, 0.008, 0.003, 0.012, 0.004],
        "pl_orbsmaxerr2": [-0.005, -0.001, -0.008, -0.003, -0.012, -0.004],
        "pl_bmasse": [1.2, pd.NA, 5.0, 0.6, pd.NA, 2.0],
        "tran_flag": [1, 0, 1, 1, 1, 1],
    })


def _synthetic_gaia() -> pd.DataFrame:
    return pd.DataFrame({
        "host_key": [
            "gaia_dr3:100", "gaia_dr3:200", "gaia_dr3:300",
            "gaia_dr3:400", "gaia_dr3:500",
        ],
        "gaia_source_id": ["100", "200", "300", "400", "500"],
        "ruwe": [1.0, 1.8, 1.1, 1.5, 1.0],
        "non_single_star": [0, 1, 0, 0, 0],
        "duplicated_source": [False, False, True, False, False],
    })


def _synthetic_galex() -> pd.DataFrame:
    return pd.DataFrame({
        "host_key": [
            "gaia_dr3:100", "gaia_dr3:200", "gaia_dr3:300",
        ],
        "galex_match_count": [1, 0, 1],
        "galex_nuv_mag": [18.0, pd.NA, 16.0],
        "galex_nuv_flux": [5.0, pd.NA, 15.0],
        "galex_fuv_mag": [pd.NA, pd.NA, 17.0],
        "galex_fuv_flux": [pd.NA, pd.NA, 8.0],
    })


def _synthetic_tess() -> pd.DataFrame:
    return pd.DataFrame({
        "host_key": ["gaia_dr3:100", "gaia_dr3:300"],
        "tess_activity_status": ["ok", "ok"],
        "tess_activity_score": [0, 3],
        "tess_flare_candidate_count": [0, 5],
    })


def test_full_pipeline_produces_consistent_atlas():
    """End-to-end: targets → atlas → completeness → sensitivity → validation."""
    targets = prepare_targets(_synthetic_targets())
    gaia = _synthetic_gaia()
    galex = _synthetic_galex()
    tess = _synthetic_tess()

    atlas = build_risk_atlas(targets, gaia=gaia, galex=galex, tess=tess)

    # Structural checks
    assert len(atlas) == 6
    assert "atlas_class" in atlas.columns
    assert "biosignature_false_positive_risk_score" in atlas.columns
    assert "physical_activity_risk_score" in atlas.columns
    assert "observational_contamination_score" in atlas.columns
    assert "planet_tsm" in atlas.columns

    # Classification counts should sum to total
    class_counts = atlas["atlas_class"].value_counts()
    assert class_counts.sum() == 6

    # No NaN in critical scoring columns
    for col in ["biosignature_false_positive_risk_score", "planet_followup_score", "atlas_class"]:
        assert atlas[col].notna().all(), f"{col} has NaN"

    # Completeness
    completeness = compute_sample_completeness(atlas)
    assert not completeness.empty
    planet_rows = completeness[completeness["metric"] == "planet_rows"]
    assert int(planet_rows["count"].iloc[0]) == 6

    # Sensitivity
    sensitivity = run_sensitivity_analysis(atlas)
    assert not sensitivity.empty
    assert sensitivity.iloc[0]["host_jaccard_with_baseline"] == 1.0

    # Validation
    validation = validate_against_literature(atlas)
    assert not validation.empty
    assert "agreement" in validation.columns

    # Vetting
    vetting = build_high_value_vetting_table(atlas)
    assert "manual_vetting_status" in vetting.columns

    recommendations = build_rule_based_vetting_recommendations(vetting)

    manual = build_manual_vetting_template(vetting, recommendations=recommendations)
    assert "final_sample_decision" in manual.columns

    # Results summary
    summary_text = render_results_summary(atlas, vetting)
    assert "Planet rows: 6" in summary_text

    # Publication readiness
    readiness_text = render_publication_readiness(
        atlas, manual, recommendations, validation=validation, sensitivity=sensitivity,
    )
    assert "Backend Status" in readiness_text


def test_pipeline_with_no_external_data():
    """Pipeline should work with only targets (no Gaia/GALEX/TESS)."""
    targets = prepare_targets(_synthetic_targets())
    atlas = build_risk_atlas(targets)

    assert len(atlas) == 6
    assert atlas["atlas_class"].notna().all()
    assert atlas["galex_queried"].eq(False).all()


def test_pipeline_with_single_planet():
    """Pipeline handles a single-row target table without crash."""
    single = pd.DataFrame({
        "pl_name": ["Solo b"],
        "hostname": ["Solo"],
        "gaia_dr3_id": ["Gaia DR3 999"],
        "tic_id": ["TIC 99"],
        "ra": [100.0],
        "dec": [10.0],
        "sy_dist": [15.0],
        "sy_kmag": [9.0],
        "sy_snum": [1],
        "st_teff": [3400.0],
        "st_rad": [0.3],
        "pl_rade": [1.1],
        "pl_eqt": [290.0],
        "pl_insol": [0.7],
        "pl_orbsmax": [0.06],
        "tran_flag": [1],
    })
    targets = prepare_targets(single)
    atlas = build_risk_atlas(targets)

    assert len(atlas) == 1
    assert atlas.iloc[0]["atlas_class"] != ""
