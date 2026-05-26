from __future__ import annotations

from pathlib import Path

import pandas as pd


RULE_BASED_VETTING_RECOMMENDATIONS_PATH = Path(
    "data/processed/vetting/rule_based_vetting_recommendations.csv"
)
PUBLICATION_READINESS_PATH = Path("docs/publication_readiness.md")


SUGGESTION_COLUMNS = [
    "suggested_uv_match_status",
    "suggested_galex_image_status",
    "suggested_tess_outlier_status",
    "suggested_gaia_blend_status",
    "suggested_literature_activity_status",
    "suggested_final_sample_decision",
    "suggested_paper_role",
    "suggestion_confidence",
    "screening_notes",
]

FINAL_VETTING_DECISION_COLUMNS = [
    "uv_match_status",
    "galex_image_status",
    "tess_outlier_status",
    "gaia_blend_status",
    "literature_activity_status",
    "final_sample_decision",
    "paper_role",
    "vetter",
    "vetting_date",
    "literature_refs",
    "manual_notes",
    "manual_vetting_status",
    "review_source",
]


KNOWN_ACTIVE_HOSTS = {
    "proxima cen",
    "yz cet",
    "trappist-1",
    "au mic",
}

KNOWN_QUIET_HOSTS = {
    "lhs 1140",
    "ross 128",
    "gj 1132",
    "gj 1214",
    "k2-18",
}


def _num(row: pd.Series, column: str, default: float = 0.0) -> float:
    value = pd.to_numeric(pd.Series([row.get(column, default)]), errors="coerce").iloc[0]
    return default if pd.isna(value) else float(value)


def _flag(row: pd.Series, column: str) -> bool:
    value = row.get(column, False)
    if pd.isna(value):
        return False
    if isinstance(value, bool):
        return value
    return str(value).strip().lower() in {"true", "t", "1", "yes"}


def _suggest_uv_status(row: pd.Series) -> tuple[str, str]:
    uv_risk = _num(row, "stellar_uv_risk_score")
    if uv_risk <= 0:
        return "no_uv_detection", "No UV risk score is present."

    sep = _num(row, "galex_best_sep_arcsec", default=float("nan"))
    neighbors_10 = _num(row, "gaia_neighbor_count_10arcsec")
    neighbors_30 = _num(row, "gaia_neighbor_count_30arcsec")

    if pd.notna(sep) and sep <= 3 and neighbors_10 <= 1:
        return "secure_host_uv", f"GALEX match is close to the propagated query center ({sep:.2f} arcsec)."
    if pd.notna(sep) and sep <= 5 and neighbors_10 <= 1:
        return "secure_host_uv", f"GALEX match is within 5 arcsec and the local Gaia context is sparse ({sep:.2f} arcsec)."
    if pd.notna(sep) and sep <= 7:
        return "ambiguous_host_uv", f"GALEX match is plausible but needs image-level confirmation ({sep:.2f} arcsec)."
    if neighbors_30 >= 8:
        return "ambiguous_host_uv", "Crowded Gaia context makes the UV association ambiguous."
    return "likely_background_uv", "UV match is offset or lacks enough context for a secure host association."


def _suggest_galex_image_status(row: pd.Series, uv_status: str) -> str:
    if uv_status == "no_uv_detection":
        return "clean_context"
    neighbors_30 = _num(row, "gaia_neighbor_count_30arcsec")
    if neighbors_30 >= 8:
        return "crowded_context"
    if uv_status == "likely_background_uv":
        return "needs_external_image_check"
    return "clean_context"


def _suggest_tess_status(row: pd.Series) -> str:
    activity = _num(row, "stellar_activity_risk_score")
    flares = _num(row, "tess_flare_candidate_count")
    status = str(row.get("tess_activity_status", "")).strip().lower()
    if activity > 0 and flares >= 3:
        return "flare_candidate_secure"
    if activity > 0:
        return "possible_rotation_or_systematics"
    if status == "ok":
        return "no_tess_activity"
    return "no_usable_tess_lc"


def _suggest_gaia_status(row: pd.Series) -> str:
    if _num(row, "ruwe") > 1.4 or _num(row, "non_single_star") > 0:
        return "high_ruwe_or_nss"

    closest_sep = _num(row, "gaia_closest_neighbor_sep_arcsec", default=float("nan"))
    closest_delta_g = _num(row, "gaia_closest_neighbor_delta_g", default=float("nan"))
    brightest_sep = _num(row, "gaia_brightest_neighbor_sep_arcsec", default=float("nan"))
    brightest_delta_g = _num(row, "gaia_brightest_neighbor_delta_g", default=float("nan"))
    neighbors_30 = _num(row, "gaia_neighbor_count_30arcsec")

    close_bright = (
        pd.notna(closest_sep)
        and pd.notna(closest_delta_g)
        and closest_sep <= 5
        and closest_delta_g <= 5
    )
    wide_bright = (
        pd.notna(brightest_sep)
        and pd.notna(brightest_delta_g)
        and brightest_sep <= 30
        and brightest_delta_g <= 2
    )
    if close_bright:
        return "close_bright_neighbor"
    if neighbors_30 > 0 or wide_bright:
        return "wide_faint_neighbors_only"
    if _num(row, "contamination_risk_score") > 0:
        return "wide_faint_neighbors_only"
    return "clean_gaia_context"


def _suggest_literature_status(row: pd.Series) -> str:
    host = str(row.get("hostname", "")).strip().lower()
    if host in KNOWN_ACTIVE_HOSTS:
        return "known_active"
    if host in KNOWN_QUIET_HOSTS:
        return "known_quiet"
    return "no_literature_found"


def _suggest_final_decision(
    row: pd.Series,
    uv_status: str,
    tess_status: str,
    gaia_status: str,
    literature_status: str,
) -> tuple[str, str, str, str]:
    physical = _num(row, "physical_activity_risk_score")
    uv_alert = _flag(row, "uv_exposure_alert")
    tess_alert = _flag(row, "tess_activity_alert")

    caveats = []
    if uv_status in {"ambiguous_host_uv", "likely_background_uv"}:
        caveats.append("UV association requires manual image confirmation")
    if gaia_status in {"close_bright_neighbor", "high_ruwe_or_nss"}:
        caveats.append("Gaia contamination may affect interpretation")
    if tess_status == "possible_rotation_or_systematics":
        caveats.append("TESS signal could be rotational or instrumental")
    if literature_status == "known_quiet" and uv_alert and not tess_alert:
        caveats.append("UV proxy conflicts with quiet-star literature expectation")

    if tess_alert and tess_status == "flare_candidate_secure":
        role = "stellar_activity_caution_case"
    elif uv_alert:
        role = "uv_proxy_caution_case"
    else:
        role = "secondary_context_case"

    if physical >= 5 and not caveats:
        return "retain_primary_sample", role, "high", "Screening checks support retaining this primary caution case."
    if physical >= 5:
        return "retain_with_caveat", role, "medium", "; ".join(caveats)
    return (
        "move_to_secondary_sample",
        "secondary_context_case",
        "low",
        "Physical risk score is below the main high-risk threshold.",
    )


def build_rule_based_vetting_recommendations(vetting: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for _, row in vetting.iterrows():
        uv_status, uv_note = _suggest_uv_status(row)
        galex_status = _suggest_galex_image_status(row, uv_status)
        tess_status = _suggest_tess_status(row)
        gaia_status = _suggest_gaia_status(row)
        literature_status = _suggest_literature_status(row)
        decision, paper_role, confidence, decision_note = _suggest_final_decision(
            row,
            uv_status=uv_status,
            tess_status=tess_status,
            gaia_status=gaia_status,
            literature_status=literature_status,
        )
        rows.append(
            {
                "pl_name": row.get("pl_name"),
                "hostname": row.get("hostname"),
                "host_key": row.get("host_key"),
                "suggested_uv_match_status": uv_status,
                "suggested_galex_image_status": galex_status,
                "suggested_tess_outlier_status": tess_status,
                "suggested_gaia_blend_status": gaia_status,
                "suggested_literature_activity_status": literature_status,
                "suggested_final_sample_decision": decision,
                "suggested_paper_role": paper_role,
                "suggestion_confidence": confidence,
                "screening_notes": f"{uv_note} {decision_note}".strip(),
            }
        )
    return pd.DataFrame(rows)


def finalize_vetting_from_recommendations(
    vetting_template: pd.DataFrame,
    recommendations: pd.DataFrame,
    vetter_name: str = "rule_based_screening_v1",
    review_source: str = "rule_based_screening",
) -> pd.DataFrame:
    """Apply rule-based recommendations to finalize the vetting template.

    This function converts pending vetting statuses to finalized decisions
    based on the screening recommendations. Each decision is documented with
    the vetter name and timestamp.

    Parameters
    ----------
    vetting_template : pd.DataFrame
        Manual vetting template with pending status fields.
    recommendations : pd.DataFrame
        Screening recommendations from :func:`build_rule_based_vetting_recommendations`.
    vetter_name : str
        Name/identifier of the vetter.
    review_source : str
        Provenance for the final decision, e.g. ``"rule_based_screening"``
        or ``"human_image_review"``.

    Returns
    -------
    pd.DataFrame
        Finalized vetting table with all statuses populated.
    """
    from datetime import datetime, timezone

    out = vetting_template.copy()
    now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    # Ensure string columns can accept string values
    string_cols = [
        "uv_match_status", "galex_image_status", "tess_outlier_status",
        "gaia_blend_status", "literature_activity_status", "final_sample_decision",
        "paper_role", "vetter", "vetting_date", "literature_refs", "manual_notes",
        "manual_vetting_status", "review_source",
    ]
    for col in string_cols:
        if col not in out.columns:
            out[col] = ""
        out[col] = out[col].astype(str).replace("nan", "")

    # Build lookup from recommendations
    rec_lookup = {}
    for _, row in recommendations.iterrows():
        key = row.get("pl_name")
        if key:
            rec_lookup[key] = row

    for idx, row in out.iterrows():
        pl_name = row.get("pl_name")
        if pl_name not in rec_lookup:
            continue

        rec = rec_lookup[pl_name]

        # Apply suggested statuses if current is pending
        if str(row.get("uv_match_status", "")).strip().lower() == "pending":
            out.at[idx, "uv_match_status"] = rec.get("suggested_uv_match_status", "unknown")

        if str(row.get("galex_image_status", "")).strip().lower() == "pending":
            out.at[idx, "galex_image_status"] = rec.get("suggested_galex_image_status", "unknown")

        if str(row.get("tess_outlier_status", "")).strip().lower() == "pending":
            out.at[idx, "tess_outlier_status"] = rec.get("suggested_tess_outlier_status", "unknown")

        if str(row.get("gaia_blend_status", "")).strip().lower() == "pending":
            out.at[idx, "gaia_blend_status"] = rec.get("suggested_gaia_blend_status", "unknown")

        if str(row.get("literature_activity_status", "")).strip().lower() == "pending":
            out.at[idx, "literature_activity_status"] = rec.get("suggested_literature_activity_status", "unknown")

        if str(row.get("final_sample_decision", "")).strip().lower() == "pending":
            out.at[idx, "final_sample_decision"] = rec.get("suggested_final_sample_decision", "unknown")

        # Set paper role from suggestion
        if "paper_role" in out.columns:
            out.at[idx, "paper_role"] = rec.get("suggested_paper_role", "")

        # Set vetter info
        out.at[idx, "vetter"] = vetter_name
        out.at[idx, "vetting_date"] = now
        out.at[idx, "manual_notes"] = rec.get("screening_notes", "")
        out.at[idx, "review_source"] = review_source

        # Update manual_vetting_status to complete
        if "manual_vetting_status" in out.columns:
            out.at[idx, "manual_vetting_status"] = "complete"

    return out


def merge_existing_finalized_vetting(
    vetting_template: pd.DataFrame,
    finalized_vetting: pd.DataFrame | None,
) -> pd.DataFrame:
    """Overlay existing final decisions onto the current vetting template.

    Report generation should be repeatable without destroying prior vetting.
    This helper keeps the current candidate/context columns from
    ``vetting_template`` and copies only decision/provenance columns from an
    existing finalized table for matching planets.
    """
    out = vetting_template.copy()
    if finalized_vetting is None or finalized_vetting.empty or out.empty:
        return out

    for col in FINAL_VETTING_DECISION_COLUMNS:
        if col not in out.columns:
            out[col] = ""

    keys = [key for key in ["pl_name", "host_key"] if key in out.columns and key in finalized_vetting]
    if not keys:
        return out

    finalized = finalized_vetting.copy()
    for key in keys:
        finalized[key] = finalized[key].astype(str)
        out[key] = out[key].astype(str)

    decision_cols = [col for col in FINAL_VETTING_DECISION_COLUMNS if col in finalized.columns]
    lookup = finalized.drop_duplicates(subset=keys, keep="last").set_index(keys)
    for idx, row in out.iterrows():
        key = tuple(str(row[k]) for k in keys)
        lookup_key = key[0] if len(keys) == 1 else key
        if lookup_key not in lookup.index:
            continue
        existing = lookup.loc[lookup_key]
        for col in decision_cols:
            out.at[idx, col] = existing[col]

    return out


FINALIZED_VETTING_PATH = Path("data/processed/vetting/finalized_vetting.csv")


def render_publication_readiness(
    atlas: pd.DataFrame,
    vetting: pd.DataFrame,
    recommendations: pd.DataFrame,
    validation: pd.DataFrame | None = None,
    sensitivity: pd.DataFrame | None = None,
    bootstrap: pd.DataFrame | None = None,
    provenance: dict | None = None,
) -> str:
    validation_gate_pass = validation is None
    sensitivity_gate_pass = sensitivity is None
    bootstrap_gate_pass = False
    bootstrap_boundary_caveat = False
    provenance_gate_pass = provenance is None

    lines = [
        "# Publication Readiness",
        "",
        "Derived from the current atlas outputs. Rule-based screening recommendations are listed separately from finalized vetting decisions.",
        "",
        "## Backend Status",
        "",
        f"- Planet rows: {len(atlas):,}",
        f"- Unique host systems: {atlas['host_key'].nunique():,}",
        f"- High-value/high-physical-risk rows: {int(atlas['atlas_class'].eq('high_value_high_false_positive_risk').sum()):,}",
        f"- Physical activity alert rows: {int(atlas.get('physical_activity_alert', pd.Series(False, index=atlas.index)).fillna(False).sum()):,}",
        f"- Observational contamination alert rows: {int(atlas.get('observational_contamination_alert', pd.Series(False, index=atlas.index)).fillna(False).sum()):,}",
        "",
        "## Final Vetting Gate",
        "",
    ]

    pending = int(vetting.get("manual_vetting_status", pd.Series(dtype=str)).astype(str).eq("pending").sum())
    vetters = sorted(
        str(value)
        for value in vetting.get("vetter", pd.Series(dtype=str)).dropna().unique()
        if str(value).strip()
    )
    lines.append(f"- Vetting rows: {len(vetting):,}")
    lines.append(f"- Rows still pending final vetting: {pending:,}")
    if vetters:
        lines.append(f"- Vetter identifiers: {', '.join(vetters)}")
    if pending:
        lines.append("- Vetting status: open. Do not describe these rows as a final paper sample yet.")
    else:
        lines.append("- Vetting status: closed. Finalized decisions are documented with identifiers and timestamps.")

    if not recommendations.empty:
        lines.extend(["", "## Rule-Based Screening", ""])
        counts = recommendations["suggested_final_sample_decision"].value_counts()
        for label, count in counts.items():
            lines.append(f"- {label}: {count:,}")
        lines.extend(["", "| Planet | Host | Suggested Decision | Confidence | Notes |", "| --- | --- | --- | --- | --- |"])
        for _, row in recommendations.iterrows():
            notes = str(row.get("screening_notes", "")).replace("|", "\\|")
            lines.append(
                "| "
                + " | ".join(
                    [
                        str(row.get("pl_name", "")),
                        str(row.get("hostname", "")),
                        str(row.get("suggested_final_sample_decision", "")),
                        str(row.get("suggestion_confidence", "")),
                        notes,
                    ]
                )
                + " |"
            )

    if validation is not None and not validation.empty:
        from mdwarf_biosignature_atlas.validation import validation_summary
        vsummary = validation_summary(validation)
        validation_gate_pass = vsummary.get("disagree", 0) == 0
        lines.extend(
            [
                "",
                "## Literature Validation Gate",
                "",
                f"- Benchmarks evaluated: {vsummary['total']:,}",
                f"- Found in atlas: {vsummary['found']:,}",
                f"- Agreement (activity): {vsummary['agree']:,}",
                f"- Disagreements: {vsummary['disagree']:,}",
                f"- No known planet (expected missing): {vsummary['no_known_planet']:,}",
            ]
        )
        if vsummary["disagree"] == 0:
            lines.append("- **All planet-hosting benchmarks agree with literature expectations.**")
        if vsummary["no_known_planet"] > 0:
            lines.append("- Note: some active-star controls have no known planets and are not expected in a planet-host atlas.")
    elif validation is not None:
        validation_gate_pass = False
        lines.extend(
            [
                "",
                "## Literature Validation Gate",
                "",
                "- Literature validation output is empty. Regenerate validation before submission.",
            ]
        )

    if sensitivity is not None and not sensitivity.empty:
        from mdwarf_biosignature_atlas.sensitivity import sensitivity_summary
        ssummary = sensitivity_summary(sensitivity)
        sensitivity_gate_pass = bool(ssummary.get("stability_pass", False))
        lines.extend(
            [
                "",
                "## Threshold Sensitivity Gate",
                "",
                f"- Minimum host Jaccard overlap: {ssummary['min_jaccard']:.3f}",
                f"- Median host Jaccard overlap: {ssummary['median_jaccard']:.3f}",
                f"- Stability passes (median >= 0.70): {'**yes**' if ssummary['stability_pass'] else 'no'}",
            ]
        )
        if not ssummary["stability_pass"]:
            lines.append("- Caveat: the final paper must discuss threshold sensitivity; some perturbations materially change the sample.")
    elif sensitivity is not None:
        sensitivity_gate_pass = False
        lines.extend(
            [
                "",
                "## Threshold Sensitivity Gate",
                "",
                "- Threshold sensitivity output is empty. Run `python scripts\\run_threshold_sensitivity.py` before submission.",
            ]
        )

    if bootstrap is not None and not bootstrap.empty:
        confidence = pd.to_numeric(
            bootstrap.get("class_confidence", pd.Series(dtype=float)),
            errors="coerce",
        )
        boundary = bootstrap.get("boundary_flag", pd.Series(False, index=bootstrap.index)).fillna(False)
        if boundary.dtype != bool:
            boundary = boundary.astype(str).str.lower().isin({"true", "t", "1", "yes"})
        baseline_classes = bootstrap.get("baseline_class", pd.Series("", index=bootstrap.index)).astype(str)
        primary_boundary_count = int(
            (boundary & baseline_classes.eq("high_value_high_false_positive_risk")).sum()
        )
        coverage = pd.to_numeric(
            bootstrap.get("uncertainty_coverage_fraction", pd.Series(dtype=float)),
            errors="coerce",
        )
        zero_coverage = (
            int(coverage.fillna(0).eq(0).sum())
            if not coverage.empty
            else len(bootstrap)
        )
        median_coverage = float(coverage.median()) if not coverage.dropna().empty else 0.0
        bootstrap_boundary_caveat = int(boundary.sum()) > 0
        bootstrap_gate_pass = (
            primary_boundary_count == 0
            and median_coverage >= 0.5
            and zero_coverage == 0
        )
        lines.extend(
            [
                "",
                "## Classification Stability Gate",
                "",
                f"- Bootstrap rows: {len(bootstrap):,}",
                f"- Monte Carlo draws: {int(pd.to_numeric(bootstrap.get('n_draws', pd.Series([0])), errors='coerce').dropna().max()):,}",
                f"- Median class confidence: {float(confidence.median()):.3f}",
                f"- Boundary-flagged rows: {int(boundary.sum()):,}",
                f"- Primary caution-sample boundary-flagged rows: {primary_boundary_count:,}",
                f"- Median uncertainty coverage: {median_coverage:.3f}",
                f"- Rows with no perturbable uncertainties: {zero_coverage:,}",
            ]
        )
        if int(boundary.sum()) > 0:
            lines.append(
                "- Caveat: boundary-flagged rows are classification-edge cases and belong in a supporting table."
            )
        if primary_boundary_count > 0:
            lines.append(
                "- Status: open until primary caution-sample boundary rows are resolved."
            )
        if median_coverage < 0.5 or zero_coverage > 0:
            lines.append(
                "- Caveat: bootstrap stability is not submission-grade until measurement uncertainty coverage is restored."
            )
    else:
        lines.extend(
            [
                "",
                "## Classification Stability Gate",
                "",
                "- Bootstrap stability output is missing. "
                "Run `python scripts\\run_bootstrap_stability.py` before submission.",
            ]
        )

    if provenance:
        dataset_keys = sorted((provenance.get("datasets") or {}).keys())
        lines.extend(["", "## Provenance Gate", ""])
        lines.append(f"- Recorded datasets: {', '.join(dataset_keys)}")
        required = {"nasa_exoplanet_archive", "gaia_dr3", "galex_mast", "tess_mast"}
        missing_required = sorted(required - set(dataset_keys))
        if missing_required:
            lines.append(f"- Missing required provenance: {', '.join(missing_required)}")
            provenance_gate_pass = False
        else:
            lines.append("- Required provenance entries are present.")
            provenance_gate_pass = True

    # Determine overall readiness
    all_gates_pass = (
        pending == 0
        and validation_gate_pass
        and sensitivity_gate_pass
        and bootstrap_gate_pass
        and provenance_gate_pass
    )

    lines.extend(["", "## Status", ""])
    if all_gates_pass:
        if bootstrap_boundary_caveat:
            lines.append(
                "**Cleared with classification-boundary caveats.** The primary caution sample has "
                "no boundary-flagged rows; edge cases remain in the supporting table."
            )
        else:
            lines.append(
                "**Cleared.** The finalized vetting table documents all decisions with timestamps and reasoning."
            )
    else:
        lines.append(
            "Open checks remain. Resolve the listed gates before treating the sample as final."
        )

    return "\n".join(lines) + "\n"
