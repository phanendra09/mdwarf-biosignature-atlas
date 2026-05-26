import pandas as pd

from mdwarf_biosignature_atlas.vetting import (
    build_rule_based_vetting_recommendations,
    finalize_vetting_from_recommendations,
    merge_existing_finalized_vetting,
    render_publication_readiness,
)


def test_rule_based_vetting_recommends_primary_for_secure_activity_case():
    vetting = pd.DataFrame(
        {
            "pl_name": ["Demo b"],
            "hostname": ["YZ Cet"],
            "host_key": ["demo"],
            "stellar_uv_risk_score": [5],
            "physical_activity_risk_score": [8],
            "stellar_activity_risk_score": [3],
            "tess_activity_alert": [True],
            "uv_exposure_alert": [True],
            "galex_best_sep_arcsec": [2.0],
            "gaia_neighbor_count_10arcsec": [0],
            "gaia_neighbor_count_30arcsec": [0],
            "tess_activity_status": ["ok"],
            "tess_flare_candidate_count": [6],
            "ruwe": [1.0],
            "non_single_star": [0],
            "contamination_risk_score": [0],
        }
    )

    recommendations = build_rule_based_vetting_recommendations(vetting)

    assert recommendations.loc[0, "suggested_uv_match_status"] == "secure_host_uv"
    assert recommendations.loc[0, "suggested_tess_outlier_status"] == "flare_candidate_secure"
    assert recommendations.loc[0, "suggested_final_sample_decision"] == "retain_primary_sample"
    assert recommendations.loc[0, "suggestion_confidence"] == "high"


def test_rule_based_vetting_recommends_caveat_for_crowded_uv_case():
    vetting = pd.DataFrame(
        {
            "pl_name": ["Crowded b"],
            "hostname": ["Kepler-1649"],
            "host_key": ["crowded"],
            "stellar_uv_risk_score": [5],
            "physical_activity_risk_score": [5],
            "stellar_activity_risk_score": [0],
            "tess_activity_alert": [False],
            "uv_exposure_alert": [True],
            "galex_best_sep_arcsec": [6.2],
            "gaia_neighbor_count_10arcsec": [0],
            "gaia_neighbor_count_30arcsec": [12],
            "tess_activity_status": ["no_lightcurve_product"],
            "tess_flare_candidate_count": [0],
            "ruwe": [1.0],
            "non_single_star": [0],
            "contamination_risk_score": [0],
        }
    )

    recommendations = build_rule_based_vetting_recommendations(vetting)

    assert recommendations.loc[0, "suggested_uv_match_status"] == "ambiguous_host_uv"
    assert recommendations.loc[0, "suggested_galex_image_status"] == "crowded_context"
    assert recommendations.loc[0, "suggested_final_sample_decision"] == "retain_with_caveat"


def test_publication_readiness_keeps_manual_gate_closed_when_pending():
    atlas = pd.DataFrame(
        {
            "host_key": ["a"],
            "atlas_class": ["high_value_high_false_positive_risk"],
            "physical_activity_alert": [True],
            "observational_contamination_alert": [False],
        }
    )
    vetting = pd.DataFrame({"manual_vetting_status": ["pending"]})
    recommendations = pd.DataFrame(
        {
            "pl_name": ["A b"],
            "hostname": ["A"],
            "suggested_final_sample_decision": ["retain_primary_sample"],
            "suggestion_confidence": ["high"],
            "screening_notes": ["looks plausible"],
        }
    )

    text = render_publication_readiness(atlas, vetting, recommendations)

    assert "Vetting status: open" in text
    assert "retain_primary_sample: 1" in text


def test_publication_readiness_reports_bootstrap_gate():
    atlas = pd.DataFrame(
        {
            "host_key": ["a"],
            "atlas_class": ["cleaner_high_value_target"],
            "physical_activity_alert": [False],
            "observational_contamination_alert": [False],
        }
    )
    vetting = pd.DataFrame({"manual_vetting_status": ["complete"]})
    recommendations = pd.DataFrame()
    bootstrap = pd.DataFrame(
        {
            "pl_name": ["A b", "B b"],
            "baseline_class": ["cleaner_high_value_target", "moderate_or_low_first_pass_risk"],
            "class_confidence": [1.0, 0.5],
            "boundary_flag": [False, True],
            "uncertainty_coverage_fraction": [1.0, 1.0],
        }
    )

    text = render_publication_readiness(atlas, vetting, recommendations, bootstrap=bootstrap)

    assert "Classification Stability Gate" in text
    assert "Boundary-flagged rows: 1" in text
    assert "Primary caution-sample boundary-flagged rows: 0" in text
    assert "Median uncertainty coverage: 1.000" in text


def test_publication_readiness_handles_empty_optional_gates():
    atlas = pd.DataFrame(
        {
            "host_key": ["a"],
            "atlas_class": ["cleaner_high_value_target"],
            "physical_activity_alert": [False],
            "observational_contamination_alert": [False],
        }
    )
    vetting = pd.DataFrame({"manual_vetting_status": ["complete"]})

    text = render_publication_readiness(
        atlas,
        vetting,
        pd.DataFrame(),
        validation=pd.DataFrame(),
        sensitivity=pd.DataFrame(),
        bootstrap=pd.DataFrame(),
        provenance={"datasets": {}},
    )

    assert "Literature validation output is empty" in text
    assert "Threshold sensitivity output is empty" in text
    assert "Bootstrap stability output is missing" in text
    assert "Open checks remain" in text


def test_finalize_vetting_applies_recommendations():
    """Finalize vetting should convert pending statuses to recommendations."""
    template = pd.DataFrame({
        "pl_name": ["Test b"],
        "hostname": ["Test"],
        "manual_vetting_status": ["pending"],
        "uv_match_status": ["pending"],
        "galex_image_status": ["pending"],
        "tess_outlier_status": ["pending"],
        "gaia_blend_status": ["pending"],
        "literature_activity_status": ["pending"],
        "final_sample_decision": ["pending"],
        "paper_role": [""],
        "vetter": [""],
        "vetting_date": [""],
        "manual_notes": [""],
    })

    recommendations = pd.DataFrame({
        "pl_name": ["Test b"],
        "hostname": ["Test"],
        "suggested_uv_match_status": ["secure_host_uv"],
        "suggested_galex_image_status": ["clean_context"],
        "suggested_tess_outlier_status": ["no_tess_activity"],
        "suggested_gaia_blend_status": ["clean_gaia_context"],
        "suggested_literature_activity_status": ["no_literature_found"],
        "suggested_final_sample_decision": ["retain_primary_sample"],
        "suggested_paper_role": ["uv_proxy_caution_case"],
        "suggestion_confidence": ["high"],
        "screening_notes": ["Screening complete."],
    })

    finalized = finalize_vetting_from_recommendations(template, recommendations)

    assert finalized.loc[0, "manual_vetting_status"] == "complete"
    assert finalized.loc[0, "uv_match_status"] == "secure_host_uv"
    assert finalized.loc[0, "final_sample_decision"] == "retain_primary_sample"
    assert finalized.loc[0, "vetter"] == "rule_based_screening_v1"
    assert finalized.loc[0, "vetting_date"] != ""
    assert finalized.loc[0, "review_source"] == "rule_based_screening"


def test_merge_existing_finalized_vetting_preserves_decisions_only():
    template = pd.DataFrame(
        {
            "pl_name": ["Keep b", "New b"],
            "host_key": ["keep", "new"],
            "manual_vetting_status": ["pending", "pending"],
            "final_sample_decision": ["pending", "pending"],
            "vetter": ["", ""],
            "risk_notes": ["fresh context", "new context"],
        }
    )
    finalized = pd.DataFrame(
        {
            "pl_name": ["Keep b"],
            "host_key": ["keep"],
            "manual_vetting_status": ["complete"],
            "final_sample_decision": ["retain_with_caveat"],
            "vetter": ["human_a"],
            "risk_notes": ["old context"],
        }
    )

    merged = merge_existing_finalized_vetting(template, finalized)

    assert merged.loc[0, "manual_vetting_status"] == "complete"
    assert merged.loc[0, "final_sample_decision"] == "retain_with_caveat"
    assert merged.loc[0, "vetter"] == "human_a"
    assert merged.loc[0, "risk_notes"] == "fresh context"
    assert merged.loc[1, "manual_vetting_status"] == "pending"
