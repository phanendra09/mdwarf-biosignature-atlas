import pytest
import pandas as pd

from mdwarf_biosignature_atlas.reporting import (
    build_manual_vetting_template,
    build_high_value_vetting_table,
    dataframe_to_markdown,
    render_results_summary,
    sky_offsets_arcsec,
    summarize_gaia_neighbors,
)


def test_build_high_value_vetting_table_adds_manual_checks():
    atlas = pd.DataFrame(
        {
            "pl_name": ["A b", "B b"],
            "host_key": ["a", "b"],
            "hostname": ["A", "B"],
            "atlas_class": [
                "high_value_high_false_positive_risk",
                "cleaner_high_value_target",
            ],
            "sy_dist": [1.0, 2.0],
            "st_teff": [3200.0, 3500.0],
            "pl_rade": [1.1, 1.2],
            "pl_eqt": [280.0, 290.0],
            "planet_followup_score": [5, 5],
            "stellar_uv_risk_score": [2, 0],
            "stellar_uv_detection_score": [2, 0],
            "stellar_uv_exposure_score": [3, 0],
            "stellar_activity_risk_score": [1, 0],
            "contamination_risk_score": [2, 0],
            "biosignature_false_positive_risk_score": [5, 0],
            "risk_notes": ["NUV detected", "none"],
        }
    )
    neighbors = pd.DataFrame(
        {
            "host_key": ["a"],
            "neighbor_sep_arcsec": [4.5],
            "delta_g_mag": [3.0],
        }
    )

    table = build_high_value_vetting_table(atlas, neighbors=neighbors)

    assert table["pl_name"].tolist() == ["A b"]
    assert table.loc[0, "manual_vetting_status"] == "pending"
    assert table.loc[0, "galex_manual_check"] == "verify UV source and offset"
    assert table.loc[0, "gaia_neighbor_count_5arcsec"] == 1


def test_build_manual_vetting_template_adds_status_fields():
    vetting = pd.DataFrame({"pl_name": ["A b"], "hostname": ["A"], "paper_role": ["case"]})

    template = build_manual_vetting_template(vetting)

    assert template.loc[0, "uv_match_status"] == "pending"
    assert template.loc[0, "final_sample_decision"] == "pending"


def test_summarize_gaia_neighbors_counts_radius_bins():
    neighbors = pd.DataFrame(
        {
            "host_key": ["a", "a", "a"],
            "neighbor_sep_arcsec": [3.0, 12.0, 25.0],
            "delta_g_mag": [5.0, 1.5, 3.0],
        }
    )

    summary = summarize_gaia_neighbors(neighbors)

    assert summary.loc[0, "gaia_neighbor_count_5arcsec"] == 1
    assert summary.loc[0, "gaia_neighbor_count_10arcsec"] == 1
    assert summary.loc[0, "gaia_neighbor_count_30arcsec"] == 3
    assert summary.loc[0, "gaia_brightest_neighbor_delta_g"] == 1.5


def test_render_results_summary_includes_counts():
    atlas = pd.DataFrame(
        {
            "host_key": ["a", "b"],
            "atlas_class": ["high_false_positive_risk", "cleaner_high_value_target"],
            "planet_followup_score": [4, 5],
            "nuv_detected": [True, False],
            "fuv_detected": [False, False],
            "tess_activity_status": ["ok", "no_lightcurve_product"],
        }
    )
    vetting = pd.DataFrame(
        {
            "pl_name": ["A b"],
            "hostname": ["A"],
            "biosignature_false_positive_risk_score": [5],
            "stellar_uv_risk_score": [2],
            "stellar_activity_risk_score": [1],
            "contamination_risk_score": [2],
            "risk_notes": ["NUV detected"],
        }
    )

    text = render_results_summary(atlas, vetting)

    assert "Planet rows: 2" in text
    assert "high_false_positive_risk: 1" in text
    assert "A b" in text


def test_dataframe_to_markdown_does_not_need_optional_tabulate():
    text = dataframe_to_markdown(pd.DataFrame({"a": ["x|y"], "b": [1]}))

    assert "| a | b |" in text
    assert "x\\|y" in text


def test_sky_offsets_arcsec_wraps_ra():
    x, y = sky_offsets_arcsec(pd.Series([359.999]), pd.Series([1.001]), 0.0, 1.0)

    assert x.iloc[0] < 0
    assert y.iloc[0] == pytest.approx(3.6)
