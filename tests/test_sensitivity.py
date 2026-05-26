import pandas as pd

from mdwarf_biosignature_atlas.sensitivity import (
    Thresholds,
    reclassify_atlas,
    run_sensitivity_analysis,
    sensitivity_summary,
)


def _atlas() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "host_key": ["a", "b"],
            "pl_rade": [1.1, 1.7],
            "pl_eqt": [280.0, 360.0],
            "tran_flag": [1, 1],
            "ruwe": [1.5, 1.0],
            "nuv_k_color": [8.0, 12.0],
            "nuv_detected": [True, False],
            "fuv_detected": [True, False],
            "is_very_cool_host": [True, False],
            "non_single_star": [1, 0],
            "gaia_duplicated": [False, False],
            "sy_snum": [1, 1],
            "galex_queried": [True, True],
            "tess_activity_score": [2, 0],
            "stellar_uv_exposure_score": [3, 0],
        }
    )


def test_reclassify_atlas_marks_high_risk_when_thresholds_default():
    out = reclassify_atlas(_atlas(), Thresholds())
    assert out.loc[0, "sensitivity_atlas_class"] == "high_value_high_false_positive_risk"


def test_reclassify_atlas_drops_high_value_when_radius_tightens():
    out = reclassify_atlas(_atlas(), Thresholds(rocky_radius_max=1.0))
    # planet 0 has radius 1.1, now outside rocky => no high-value
    assert "high_value" not in out.loc[0, "sensitivity_atlas_class"]


def test_run_sensitivity_analysis_includes_baseline_jaccard_one():
    table = run_sensitivity_analysis(_atlas())
    baseline_row = table.iloc[0]
    assert baseline_row["host_jaccard_with_baseline"] == 1.0
    assert baseline_row["high_value_high_risk_hosts"] >= 0


def test_sensitivity_summary_reports_min_median_max():
    table = run_sensitivity_analysis(_atlas())
    summary = sensitivity_summary(table)

    assert "min_jaccard" in summary
    assert "median_jaccard" in summary
    assert "max_jaccard" in summary
    assert "stability_pass" in summary
    assert summary["min_jaccard"] <= summary["median_jaccard"] <= summary["max_jaccard"]
