import pandas as pd

from mdwarf_biosignature_atlas.validation import (
    benchmarks_table,
    validate_against_literature,
    validation_summary,
)


def _atlas_with_hosts(rows: list[dict]) -> pd.DataFrame:
    df = pd.DataFrame(rows)
    df["atlas_class"] = df.get("atlas_class", "moderate_or_low_first_pass_risk")
    return df


def test_benchmarks_table_lists_known_hosts():
    table = benchmarks_table()

    assert {"Proxima Cen", "TRAPPIST-1", "AU Mic", "GJ 1132", "LHS 1140",
            "TOI-700", "GJ 357", "GJ 486", "L 98-59", "Ross 128"}.issubset(
        set(table["literature_name"])
    )


def test_validate_against_literature_marks_active_host_as_agree():
    atlas = _atlas_with_hosts(
        [
            {
                "hostname": "TRAPPIST-1",
                "biosignature_false_positive_risk_score": 5,
                "stellar_uv_risk_score": 2,
                "stellar_activity_risk_score": 2,
                "atlas_class": "high_value_high_false_positive_risk",
            }
        ]
    )

    result = validate_against_literature(atlas)
    trappist = result[result["literature_name"] == "TRAPPIST-1"].iloc[0]

    assert bool(trappist["found_in_atlas"]) is True
    assert trappist["agreement"] == "agree"


def test_validate_against_literature_flags_quiet_host_with_low_risk():
    atlas = _atlas_with_hosts(
        [
            {
                "hostname": "LHS 1140",
                "biosignature_false_positive_risk_score": 1,
                "stellar_uv_risk_score": 0,
                "stellar_activity_risk_score": 0,
                "atlas_class": "moderate_or_low_first_pass_risk",
            }
        ]
    )

    result = validate_against_literature(atlas)
    row = result[result["literature_name"] == "LHS 1140"].iloc[0]

    assert row["agreement"] == "agree"


def test_validation_summary_counts():
    atlas = _atlas_with_hosts(
        [
            {
                "hostname": "Proxima Cen",
                "biosignature_false_positive_risk_score": 6,
                "stellar_uv_risk_score": 3,
                "stellar_activity_risk_score": 2,
                "atlas_class": "high_value_high_false_positive_risk",
            }
        ]
    )

    result = validate_against_literature(atlas)
    summary = validation_summary(result)

    assert summary["total"] == len(result)
    assert summary["found"] >= 1
    assert summary["agree"] >= 1
    assert "no_known_planet" in summary


def test_quiet_host_with_uv_detection_agrees():
    """Ross 128 is a quiet star at 3.4 pc with expected UV detection."""
    atlas = _atlas_with_hosts(
        [
            {
                "hostname": "Ross 128",
                "biosignature_false_positive_risk_score": 5,
                "stellar_uv_risk_score": 5,
                "stellar_activity_risk_score": 0,
                "contamination_risk_score": 0,
                "atlas_class": "high_value_high_false_positive_risk",
            }
        ]
    )

    result = validate_against_literature(atlas)
    row = result[result["literature_name"] == "Ross 128"].iloc[0]

    # UV detection alone should NOT cause disagreement for a quiet star
    assert row["agreement"] == "agree"


def test_stars_without_planets_marked_as_no_known_planet():
    """GJ 1243 has no known planet and should be marked appropriately."""
    atlas = _atlas_with_hosts([])  # Empty atlas

    result = validate_against_literature(atlas)
    gj1243 = result[result["literature_name"] == "GJ 1243"].iloc[0]

    assert gj1243["agreement"] == "no_known_planet"


def test_contaminated_quiet_host_agrees_with_caveat():
    """A quiet star with contamination flag is not an activity disagreement."""
    atlas = _atlas_with_hosts(
        [
            {
                "hostname": "TOI-1452",
                "biosignature_false_positive_risk_score": 3,
                "stellar_uv_risk_score": 0,
                "stellar_activity_risk_score": 0,
                "contamination_risk_score": 3,
                "atlas_class": "high_value_contaminated_target",
            }
        ]
    )

    result = validate_against_literature(atlas)
    row = result[result["literature_name"] == "TOI-1452"].iloc[0]

    # Contamination is not an activity disagreement
    assert row["agreement"] in ("agree", "agree_contamination_only")
