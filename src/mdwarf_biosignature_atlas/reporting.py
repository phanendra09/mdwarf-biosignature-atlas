from __future__ import annotations

import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from mdwarf_biosignature_atlas.completeness import (
    COMPLETENESS_PATH,
    compute_sample_completeness,
    render_completeness_markdown,
)
from mdwarf_biosignature_atlas.bootstrap import BOOTSTRAP_PATH
from mdwarf_biosignature_atlas.galex import GALEX_MATCHES_PATH
from mdwarf_biosignature_atlas.gaia import GAIA_NEIGHBORS_PATH
from mdwarf_biosignature_atlas.plot_style import apply_publication_style
from mdwarf_biosignature_atlas.provenance import load_provenance
from mdwarf_biosignature_atlas.scoring import RISK_ATLAS_PATH
from mdwarf_biosignature_atlas.tess import TESS_LIGHTCURVE_DIR, load_detrended_lightcurve
from mdwarf_biosignature_atlas.validation import (
    LITERATURE_BENCHMARKS_PATH,
    validate_against_literature,
    validation_summary,
)
from mdwarf_biosignature_atlas.sensitivity import SENSITIVITY_PATH
from mdwarf_biosignature_atlas.vetting import (
    FINALIZED_VETTING_PATH,
    PUBLICATION_READINESS_PATH,
    RULE_BASED_VETTING_RECOMMENDATIONS_PATH,
    SUGGESTION_COLUMNS,
    build_rule_based_vetting_recommendations,
    merge_existing_finalized_vetting,
    render_publication_readiness,
)


FIGURE_DIR = Path("figures")
TESS_DIAGNOSTIC_DIR = FIGURE_DIR / "tess_diagnostics"
GALEX_CONTEXT_DIR = FIGURE_DIR / "galex_context"
VETTING_DIR = Path("data/processed/vetting")
HIGH_VALUE_VETTING_PATH = VETTING_DIR / "high_value_high_risk_vetting.csv"
MANUAL_VETTING_TEMPLATE_PATH = VETTING_DIR / "manual_vetting_template.csv"
RESULTS_SUMMARY_PATH = Path("docs/results_summary.md")


VETTING_COLUMNS = [
    "pl_name",
    "host_key",
    "hostname",
    "gaia_source_id",
    "tic_id",
    "sy_dist",
    "st_teff",
    "pl_rade",
    "pl_eqt",
    "planet_followup_score",
    "stellar_uv_risk_score",
    "stellar_uv_detection_score",
    "stellar_uv_exposure_score",
    "stellar_activity_risk_score",
    "contamination_risk_score",
    "physical_activity_risk_score",
    "observational_contamination_score",
    "physical_activity_alert",
    "tess_activity_alert",
    "uv_exposure_alert",
    "observational_contamination_alert",
    "biosignature_false_positive_risk_score",
    "galex_nuv_nu_fnu_orbit_erg_s_cm2",
    "galex_fuv_nu_fnu_orbit_erg_s_cm2",
    "galex_uv_orbit_total_proxy_erg_s_cm2",
    "galex_uv_orbit_total_proxy_err_erg_s_cm2",
    "galex_fuv_to_nuv_orbit_proxy_ratio",
    "galex_fuv_to_nuv_orbit_proxy_ratio_err",
    "galex_best_sep_arcsec",
    "galex_ra",
    "galex_dec",
    "nuv_k_color",
    "tess_activity_status",
    "tess_flare_candidate_count",
    "tess_activity_score",
    "ruwe",
    "non_single_star",
    "risk_notes",
]


def summarize_gaia_neighbors(neighbors: pd.DataFrame) -> pd.DataFrame:
    """Per-host Gaia DR3 neighbor counts and closest/brightest neighbor metrics.

    Parameters
    ----------
    neighbors : pd.DataFrame
        Raw Gaia neighbor cone-search results (from `fetch_gaia_neighbors`).

    Returns
    -------
    pd.DataFrame
        One row per `host_key` with neighbor counts within 5/10/30 arcsec
        and the separation and delta-G of the closest and brightest neighbors.
    """
    if neighbors.empty:
        return pd.DataFrame(
            columns=[
                "host_key",
                "gaia_neighbor_count_5arcsec",
                "gaia_neighbor_count_10arcsec",
                "gaia_neighbor_count_30arcsec",
                "gaia_brightest_neighbor_sep_arcsec",
                "gaia_brightest_neighbor_delta_g",
                "gaia_closest_neighbor_sep_arcsec",
                "gaia_closest_neighbor_delta_g",
            ]
        )

    neighbors = neighbors.copy()
    neighbors["neighbor_sep_arcsec"] = pd.to_numeric(
        neighbors["neighbor_sep_arcsec"], errors="coerce"
    )
    neighbors["delta_g_mag"] = pd.to_numeric(neighbors["delta_g_mag"], errors="coerce")

    summaries = []
    for host_key, group in neighbors.groupby("host_key"):
        closest = group.sort_values("neighbor_sep_arcsec").iloc[0]
        brightest = group.sort_values("delta_g_mag").iloc[0]
        summaries.append(
            {
                "host_key": host_key,
                "gaia_neighbor_count_5arcsec": int(group["neighbor_sep_arcsec"].le(5).sum()),
                "gaia_neighbor_count_10arcsec": int(group["neighbor_sep_arcsec"].le(10).sum()),
                "gaia_neighbor_count_30arcsec": int(group["neighbor_sep_arcsec"].le(30).sum()),
                "gaia_brightest_neighbor_sep_arcsec": brightest["neighbor_sep_arcsec"],
                "gaia_brightest_neighbor_delta_g": brightest["delta_g_mag"],
                "gaia_closest_neighbor_sep_arcsec": closest["neighbor_sep_arcsec"],
                "gaia_closest_neighbor_delta_g": closest["delta_g_mag"],
            }
        )
    return pd.DataFrame(summaries)


def build_high_value_vetting_table(
    atlas: pd.DataFrame,
    neighbors: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Build the high-value/high-risk candidate table for manual vetting.

    Selects rows with `atlas_class == "high_value_high_false_positive_risk"`
    and joins them with the Gaia neighbor summary if provided.

    Parameters
    ----------
    atlas : pd.DataFrame
        Risk atlas table.
    neighbors : pd.DataFrame or None
        Gaia neighbor cone-search results.

    Returns
    -------
    pd.DataFrame
        Candidate table with manual-check columns initialised.
    """
    rows = atlas[atlas["atlas_class"].eq("high_value_high_false_positive_risk")].copy()
    available = [column for column in VETTING_COLUMNS if column in rows.columns]
    rows = rows[available].copy()
    if neighbors is not None and not neighbors.empty:
        rows = rows.merge(summarize_gaia_neighbors(neighbors), on="host_key", how="left")

    neighbor_count = pd.to_numeric(
        rows.get("gaia_neighbor_count_30arcsec", pd.Series(0, index=rows.index)),
        errors="coerce",
    ).fillna(0)
    rows["manual_vetting_status"] = "pending"
    rows["galex_manual_check"] = rows["stellar_uv_risk_score"].gt(0).map(
        {True: "verify UV source and offset", False: "not required"}
    )
    rows["tess_manual_check"] = rows["stellar_activity_risk_score"].gt(0).map(
        {True: "inspect light curve and outlier groups", False: "not required"}
    )
    needs_gaia_check = rows["contamination_risk_score"].gt(0) | neighbor_count.gt(0)
    rows["gaia_manual_check"] = needs_gaia_check.map(
        {True: "inspect RUWE, NSS, and nearby Gaia sources", False: "not required"}
    )
    rows["paper_role"] = "biosignature interpretation caution case"
    return rows.sort_values(
        ["biosignature_false_positive_risk_score", "planet_followup_score", "sy_dist"],
        ascending=[False, False, True],
    )


def build_manual_vetting_template(
    vetting: pd.DataFrame,
    recommendations: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Manual vetting worksheet seeded with rule-based screening suggestions.

    Parameters
    ----------
    vetting : pd.DataFrame
        Output of :func:`build_high_value_vetting_table`.
    recommendations : pd.DataFrame or None
        Rule-based screening recommendations to merge in.

    Returns
    -------
    pd.DataFrame
        Vetting template with empty decision columns set to `"pending"`.
    """
    manual_cols = {
        "uv_match_status": "pending",
        "galex_image_status": "pending",
        "tess_outlier_status": "pending",
        "gaia_blend_status": "pending",
        "literature_activity_status": "pending",
        "final_sample_decision": "pending",
        "vetter": "",
        "vetting_date": "",
        "review_source": "pending",
        "literature_refs": "",
        "manual_notes": "",
    }
    out = vetting.copy()
    if recommendations is not None and not recommendations.empty:
        keys = [key for key in ["pl_name", "host_key"] if key in out.columns and key in recommendations]
        if keys:
            out = out.merge(
                recommendations[keys + SUGGESTION_COLUMNS],
                on=keys,
                how="left",
            )
    for column, default in manual_cols.items():
        out[column] = default
    front_cols = [
        "pl_name",
        "hostname",
        "manual_vetting_status",
        *manual_cols.keys(),
        "paper_role",
        *SUGGESTION_COLUMNS,
    ]
    remaining = [col for col in out.columns if col not in front_cols]
    return out[[col for col in front_cols if col in out.columns] + remaining]


def save_class_count_plot(atlas: pd.DataFrame, output: Path) -> None:
    """Horizontal bar chart of `atlas_class` counts."""
    counts = atlas["atlas_class"].value_counts().sort_values()
    fig, ax = plt.subplots(figsize=(8, 4.8))
    ax.barh(counts.index, counts.values, color="#4c78a8")
    ax.set_xlabel("Planet rows")
    ax.set_ylabel("Atlas class")
    ax.set_title("First-pass atlas class counts")
    ax.grid(axis="x", alpha=0.25)
    fig.tight_layout()
    fig.savefig(output, dpi=180)
    plt.close(fig)


def save_planet_risk_scatter(atlas: pd.DataFrame, output: Path) -> None:
    """Planet radius vs. equilibrium temperature, coloured by FP risk score.

    High-value/high-risk planets are overplotted with open red circles.
    """
    df = atlas.dropna(subset=["pl_eqt", "pl_rade"]).copy()
    high = df["atlas_class"].eq("high_value_high_false_positive_risk")

    fig, ax = plt.subplots(figsize=(7.2, 5.2))
    points = ax.scatter(
        df["pl_eqt"],
        df["pl_rade"],
        c=df["biosignature_false_positive_risk_score"],
        s=28,
        cmap="viridis",
        alpha=0.75,
        edgecolors="none",
    )
    ax.scatter(
        df.loc[high, "pl_eqt"],
        df.loc[high, "pl_rade"],
        facecolors="none",
        edgecolors="#d62728",
        linewidths=1.6,
        s=70,
        label="high-value high-risk",
    )
    ax.axhspan(0.5, 1.8, color="#72b7b2", alpha=0.10)
    ax.axvspan(175, 375, color="#f58518", alpha=0.08)
    ax.set_xlabel("Planet equilibrium temperature (K)")
    ax.set_ylabel("Planet radius (Earth radii)")
    ax.set_title("Rocky/temperate candidates versus false-positive risk")
    ax.legend(loc="upper right", frameon=False)
    fig.colorbar(points, ax=ax, label="False-positive risk score")
    fig.tight_layout()
    fig.savefig(output, dpi=180)
    plt.close(fig)


def save_uv_tess_scatter(atlas: pd.DataFrame, output: Path) -> None:
    """GALEX UV risk score vs. TESS activity risk score, coloured by Gaia contamination score."""
    df = atlas.drop_duplicates("host_key").copy()
    fig, ax = plt.subplots(figsize=(7.2, 5.2))
    points = ax.scatter(
        df["stellar_uv_risk_score"],
        df["stellar_activity_risk_score"],
        c=df["contamination_risk_score"],
        s=45,
        cmap="magma",
        alpha=0.75,
        edgecolors="white",
        linewidths=0.4,
    )
    ax.set_xlabel("GALEX UV risk score")
    ax.set_ylabel("TESS activity risk score")
    ax.set_title("Host-star activity and contamination triage")
    ax.grid(alpha=0.25)
    fig.colorbar(points, ax=ax, label="Contamination risk score")
    fig.tight_layout()
    fig.savefig(output, dpi=180)
    plt.close(fig)


def save_uv_orbit_flux_plot(atlas: pd.DataFrame, output: Path) -> None:
    """Total GALEX UV-at-orbit proxy vs. planet equilibrium temperature."""
    df = atlas.dropna(subset=["galex_uv_orbit_total_proxy_erg_s_cm2", "pl_eqt"]).copy()
    high = df["atlas_class"].eq("high_value_high_false_positive_risk")
    fig, ax = plt.subplots(figsize=(7.4, 5.2))
    points = ax.scatter(
        df["pl_eqt"],
        df["galex_uv_orbit_total_proxy_erg_s_cm2"],
        c=df["stellar_uv_exposure_score"],
        s=34,
        cmap="plasma",
        alpha=0.75,
        edgecolors="none",
    )
    ax.scatter(
        df.loc[high, "pl_eqt"],
        df.loc[high, "galex_uv_orbit_total_proxy_erg_s_cm2"],
        facecolors="none",
        edgecolors="#111111",
        linewidths=1.4,
        s=80,
        label="high-value high-risk",
    )
    ax.set_yscale("log")
    ax.set_xlabel("Planet equilibrium temperature (K)")
    ax.set_ylabel("GALEX UV orbit proxy, nu Fnu (erg s^-1 cm^-2)")
    ax.set_title("Planet-orbit UV exposure proxy")
    ax.grid(alpha=0.25, which="both")
    ax.legend(loc="upper right", frameon=False)
    fig.colorbar(points, ax=ax, label="UV exposure score")
    fig.tight_layout()
    fig.savefig(output, dpi=180)
    plt.close(fig)


def _tic_number(value: object) -> str | None:
    if pd.isna(value):
        return None
    match = re.search(r"(\d+)", str(value))
    return match.group(1) if match else None


def _safe_slug(value: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", value.lower()).strip("_")


def _find_tess_lightcurve(tic_id: object, lightcurve_dir: Path = TESS_LIGHTCURVE_DIR) -> Path | None:
    tic = _tic_number(tic_id)
    if not tic:
        return None
    pattern = f"*{int(tic):016d}*-lc.fits"
    candidates = sorted(lightcurve_dir.glob(pattern), key=lambda path: path.stat().st_mtime, reverse=True)
    return candidates[0] if candidates else None


def _clear_pngs(output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    for path in output_dir.glob("*.png"):
        path.unlink()


def _read_tess_plot_data(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    measured = load_detrended_lightcurve(path)
    return (
        measured["time"],
        measured["normalized"] * 1_000_000,
        measured["outlier_mask"],
    )


def save_tess_diagnostic_plots(
    atlas: pd.DataFrame,
    output_dir: Path = TESS_DIAGNOSTIC_DIR,
) -> list[Path]:
    """Per-host TESS light-curve diagnostic plots for the high-risk sample.

    Normalised relative flux with flagged outlier groups marked in red.

    Returns
    -------
    list[Path]
        Paths of the PNG files written.
    """
    _clear_pngs(output_dir)
    rows = atlas[
        atlas["atlas_class"].eq("high_value_high_false_positive_risk")
        & atlas["tess_activity_status"].eq("ok")
    ].drop_duplicates("host_key")
    outputs = []
    for _, row in rows.iterrows():
        lightcurve = _find_tess_lightcurve(row.get("tic_id"))
        if lightcurve is None:
            continue
        time_values, normalized_ppm, outliers = _read_tess_plot_data(lightcurve)
        if len(time_values) == 0:
            continue

        stride = max(1, len(time_values) // 7000)
        fig, ax = plt.subplots(figsize=(8.4, 3.8))
        ax.scatter(
            time_values[::stride],
            normalized_ppm[::stride],
            s=1.5,
            alpha=0.45,
            color="#4c78a8",
            linewidths=0,
        )
        if outliers.any():
            ax.scatter(
                time_values[outliers],
                normalized_ppm[outliers],
                s=8,
                alpha=0.85,
                color="#d62728",
                linewidths=0,
                label="positive outlier candidates",
            )
            ax.legend(loc="upper right", frameon=False)
        ax.set_xlabel("TESS time (BTJD)")
        ax.set_ylabel("Relative flux (ppm)")
        ax.set_title(f"{row['hostname']} TESS diagnostic")
        ax.grid(alpha=0.25)
        fig.tight_layout()
        output = output_dir / f"{_safe_slug(str(row['hostname']))}_tess_diagnostic.png"
        fig.savefig(output, dpi=170)
        plt.close(fig)
        outputs.append(output)
    return outputs


def sky_offsets_arcsec(
    ra_deg: pd.Series,
    dec_deg: pd.Series,
    center_ra_deg: float,
    center_dec_deg: float,
) -> tuple[pd.Series, pd.Series]:
    """Tangent-plane sky offsets in arcseconds relative to (`center_ra_deg`, `center_dec_deg`)."""
    delta_ra = ((pd.to_numeric(ra_deg, errors="coerce") - center_ra_deg + 180) % 360) - 180
    x_arcsec = delta_ra * np.cos(np.deg2rad(center_dec_deg)) * 3600
    y_arcsec = (pd.to_numeric(dec_deg, errors="coerce") - center_dec_deg) * 3600
    return x_arcsec, y_arcsec


def save_galex_context_plots(
    atlas: pd.DataFrame,
    neighbors: pd.DataFrame,
    galex: pd.DataFrame,
    output_dir: Path = GALEX_CONTEXT_DIR,
) -> list[Path]:
    """Per-host GALEX/Gaia spatial context plots for the high-risk sample.

    Each plot shows the host position, the proper-motion-corrected GALEX
    query centre, the 10 arcsec search radius, the selected GALEX source,
    and Gaia DR3 neighbours within 30 arcsec.

    Returns
    -------
    list[Path]
        Paths of the PNG files written.
    """
    _clear_pngs(output_dir)
    rows = atlas[atlas["atlas_class"].eq("high_value_high_false_positive_risk")].drop_duplicates(
        "host_key"
    )
    outputs = []

    for _, row in rows.iterrows():
        host_key = row["host_key"]
        center_ra = float(row["ra"])
        center_dec = float(row["dec"])
        host_neighbors = neighbors[neighbors["host_key"].eq(host_key)].copy()
        host_galex = galex[galex["host_key"].eq(host_key)].head(1)

        fig, ax = plt.subplots(figsize=(5.8, 5.4))
        ax.scatter(0, 0, marker="*", s=180, color="#111111", label="host")

        if not host_neighbors.empty:
            nx, ny = sky_offsets_arcsec(
                host_neighbors["ra"], host_neighbors["dec"], center_ra, center_dec
            )
            delta_g = pd.to_numeric(host_neighbors["delta_g_mag"], errors="coerce")
            sizes = (8 - delta_g.clip(lower=0, upper=7)).fillna(1) * 12
            ax.scatter(
                nx,
                ny,
                s=sizes,
                color="#8c8c8c",
                alpha=0.75,
                label="Gaia neighbors",
                edgecolors="white",
                linewidths=0.3,
            )

        if not host_galex.empty:
            gx, gy = sky_offsets_arcsec(
                host_galex["galex_query_ra"],
                host_galex["galex_query_dec"],
                center_ra,
                center_dec,
            )
            ax.scatter(gx, gy, marker="+", s=90, color="#4c78a8", label="GALEX query")
            search_circle = plt.Circle(
                (float(gx.iloc[0]), float(gy.iloc[0])),
                10,
                color="#4c78a8",
                fill=False,
                linestyle=":",
                linewidth=1.1,
                alpha=0.7,
            )
            ax.add_patch(search_circle)

            if pd.notna(host_galex.iloc[0].get("galex_ra")):
                mx, my = sky_offsets_arcsec(
                    host_galex["galex_ra"], host_galex["galex_dec"], center_ra, center_dec
                )
                ax.scatter(
                    mx,
                    my,
                    marker="D",
                    s=70,
                    color="#b279a2",
                    label="GALEX match",
                    edgecolors="white",
                    linewidths=0.4,
                )

        ax.axhline(0, color="#dddddd", linewidth=0.8)
        ax.axvline(0, color="#dddddd", linewidth=0.8)
        ax.set_xlim(35, -35)
        ax.set_ylim(-35, 35)
        ax.set_aspect("equal", adjustable="box")
        ax.set_xlabel("RA offset (arcsec)")
        ax.set_ylabel("Dec offset (arcsec)")
        ax.set_title(f"{row['hostname']} GALEX/Gaia context")
        ax.grid(alpha=0.18)
        ax.legend(loc="upper right", frameon=False, fontsize=8)
        fig.tight_layout()

        output = output_dir / f"{_safe_slug(str(row['hostname']))}_galex_context.png"
        fig.savefig(output, dpi=170)
        plt.close(fig)
        outputs.append(output)

    return outputs


def dataframe_to_markdown(df: pd.DataFrame) -> str:
    """Render `df` as a GitHub-flavoured Markdown table."""
    if df.empty:
        return "_No rows._"
    text = df.fillna("").astype(str)
    headers = list(text.columns)
    lines = [
        "| " + " | ".join(headers) + " |",
        "| " + " | ".join("---" for _ in headers) + " |",
    ]
    for _, row in text.iterrows():
        values = [str(row[col]).replace("|", "\\|") for col in headers]
        lines.append("| " + " | ".join(values) + " |")
    return "\n".join(lines)


def render_results_summary(
    atlas: pd.DataFrame,
    vetting: pd.DataFrame,
    completeness: pd.DataFrame | None = None,
    validation: pd.DataFrame | None = None,
    provenance: dict | None = None,
) -> str:
    """Render the results-summary Markdown document.

    Compiles sample statistics, atlas class counts, the caution-case table,
    sample completeness, literature-validation results, and data provenance.

    Parameters
    ----------
    atlas : pd.DataFrame
        The full risk atlas.
    vetting : pd.DataFrame
        Vetting/decision table.
    completeness : pd.DataFrame or None
        Product completeness counts.
    validation : pd.DataFrame or None
        Literature agreement benchmarks.
    provenance : dict or None
        Loaded data provenance dictionary.

    Returns
    -------
    str
        Formatted Markdown document ready for publication/supplementary use.
    """
    class_counts = atlas["atlas_class"].value_counts()
    high_value_hosts = atlas.loc[atlas["planet_followup_score"].ge(4), "host_key"].nunique()
    high_value_planets = int(atlas["planet_followup_score"].ge(4).sum())
    uv_detected_hosts = atlas.loc[
        atlas["nuv_detected"] | atlas["fuv_detected"], "host_key"
    ].nunique()
    tess_hosts = atlas.loc[atlas["tess_activity_status"].eq("ok"), "host_key"].nunique()
    activity_alert_hosts = atlas.loc[
        atlas.get("physical_activity_alert", pd.Series(False, index=atlas.index)).fillna(False),
        "host_key",
    ].nunique()

    lines = [
        "# Current Results Snapshot",
        "",
        "Snapshot derived from the current processed atlas and vetting table.",
        "",
        "## Sample",
        "",
        f"- Planet rows: {len(atlas):,}",
        f"- Unique host systems: {atlas['host_key'].nunique():,}",
        f"- High-value planet rows (`planet_followup_score >= 4`): {high_value_planets:,}",
        f"- High-value host systems: {high_value_hosts:,}",
        f"- Host systems with GALEX UV detections: {uv_detected_hosts:,}",
        f"- Host systems with usable TESS activity metrics: {tess_hosts:,}",
        f"- Host systems with physical activity alerts: {activity_alert_hosts:,}",
        "",
        "## Atlas Classes",
        "",
    ]
    for label, count in class_counts.items():
        lines.append(f"- {label}: {count:,}")

    table_cols = [
        "pl_name",
        "hostname",
        "biosignature_false_positive_risk_score",
        "stellar_uv_risk_score",
        "stellar_uv_exposure_score",
        "galex_uv_orbit_total_proxy_erg_s_cm2",
        "galex_uv_orbit_total_proxy_err_erg_s_cm2",
        "stellar_activity_risk_score",
        "contamination_risk_score",
        "physical_activity_alert",
        "observational_contamination_alert",
        "final_sample_decision",
        "vetter",
        "vetting_date",
        "review_source",
        "risk_notes",
    ]
    available = [col for col in table_cols if col in vetting.columns]
    lines.extend(["", "## Main Caution-Case Sample", ""])
    lines.append(dataframe_to_markdown(vetting[available]))

    if completeness is not None and not completeness.empty:
        lines.extend(["", "## Sample Completeness", ""])
        lines.append(render_completeness_markdown(completeness))

    if validation is not None and not validation.empty:
        summary = validation_summary(validation)
        lines.extend(
            [
                "",
                "## Literature Validation",
                "",
                f"- Benchmark M dwarfs evaluated: {summary['total']}",
                f"- Found in atlas: {summary['found']}",
                f"- Agree with literature expectation: {summary['agree']}",
                f"- Disagree with literature expectation: {summary['disagree']}",
                f"- No known planet (expected missing): {summary['no_known_planet']}",
                f"- Other missing from atlas: {summary['missing']}",
                "",
            ]
        )
        report_cols = [
            "literature_name",
            "literature_activity_class",
            "found_in_atlas",
            "atlas_class",
            "biosignature_false_positive_risk_score",
            "stellar_uv_risk_score",
            "stellar_activity_risk_score",
            "agreement",
            "reference",
        ]
        available_v = [col for col in report_cols if col in validation.columns]
        lines.append(dataframe_to_markdown(validation[available_v]))

    if provenance:
        lines.extend(["", "## Data Provenance", ""])
        lines.append(f"- Atlas package version: `{provenance.get('atlas_package_version', 'unknown')}`")
        if provenance.get("last_updated_utc"):
            lines.append(f"- Last updated (UTC): {provenance['last_updated_utc']}")
        for key, info in (provenance.get("datasets") or {}).items():
            timestamp = info.get("fetched_utc") or info.get("recorded_utc") or "?"
            rows = info.get("row_count")
            release = info.get("release_note", "")
            status = info.get("provenance_status", "fetched_from_archive")
            label = "fetched" if info.get("fetched_utc") else "recorded"
            row_part = f", rows: {rows:,}" if isinstance(rows, int) else ""
            lines.append(f"- `{key}` {label} {timestamp}{row_part}. {release} Status: {status}.")

    lines.extend(
        [
            "",
            "## Current Interpretation",
            "",
            "The high-value/high-risk systems are not biosignature detections or confirmed false positives. They are targets where atmospheric interpretation needs explicit checks for stellar UV emission and vetted TESS activity candidates. Contamination alerts are reported separately because Gaia astrometric quality and nearby sources affect observational interpretation rather than stellar photochemistry.",
        ]
    )
    pending = int(
        vetting.get("manual_vetting_status", pd.Series(dtype=str)).astype(str).eq("pending").sum()
    )
    if pending:
        lines.extend(
            [
                "",
                "## Next Vetting Checks",
                "",
                "- Inspect every GALEX match offset and image context for the high-risk sample.",
                "- Inspect TESS diagnostic plots before treating outlier groups as stellar flares.",
                "- Check Gaia neighbors and RUWE/NSS flags for blend or multiplicity risk.",
                "- Add literature notes for the final paper sample.",
            ]
        )
    else:
        decisions = vetting.get("final_sample_decision", pd.Series(dtype=str)).value_counts()
        lines.extend(["", "## Finalized Vetting Status", ""])
        lines.append(f"- Finalized rows: {len(vetting):,}")
        for decision, count in decisions.items():
            lines.append(f"- {decision}: {count:,}")
    return "\n".join(lines) + "\n"


def save_completeness_plot(completeness: pd.DataFrame, output: Path) -> None:
    """Horizontal bar plot of sample completeness fractions per data product."""
    if completeness.empty:
        return
    df = completeness[completeness["denominator"].gt(0)].copy()
    df = df.assign(label=df["category"] + ": " + df["metric"])
    df = df.sort_values("fraction", ascending=True)

    fig, ax = plt.subplots(figsize=(8.0, max(3.6, 0.32 * len(df))))
    ax.barh(df["label"], df["fraction"], color="#4c78a8")
    ax.set_xlim(0, 1.0)
    ax.set_xlabel("Fraction of denominator")
    ax.set_title("Sample completeness by data product")
    fig.tight_layout()
    fig.savefig(output)
    plt.close(fig)


def save_validation_plot(validation: pd.DataFrame, output: Path) -> None:
    """Benchmark stellar activity class vs. computed FP risk score."""
    if validation.empty:
        return
    df = validation.copy()
    df["risk"] = pd.to_numeric(df.get("biosignature_false_positive_risk_score"), errors="coerce")
    df = df.dropna(subset=["risk"])
    if df.empty:
        return
    color_map = {
        "very_active": "#d62728",
        "moderately_active": "#ff7f0e",
        "low_activity": "#2ca02c",
    }
    df["color"] = df["literature_activity_class"].map(color_map).fillna("#888888")

    df = df.sort_values("risk", ascending=True)
    fig, ax = plt.subplots(figsize=(8.0, max(3.6, 0.32 * len(df))))
    ax.barh(df["literature_name"], df["risk"], color=df["color"])
    ax.set_xlabel("biosignature_false_positive_risk_score")
    ax.set_title("Literature benchmarks vs. atlas risk score")
    fig.tight_layout()
    fig.savefig(output)
    plt.close(fig)


def write_report_assets(atlas_path: Path = RISK_ATLAS_PATH) -> list[Path]:
    """Build all report assets from the processed risk atlas.

    Writes vetting tables, the manual-vetting template, sample completeness,
    literature-validation table, threshold-sensitivity outputs, the
    Markdown summaries (`results_summary.md`, `publication_readiness.md`),
    and diagnostic figures.

    Parameters
    ----------
    atlas_path : Path
        Path to the processed risk-atlas CSV.

    Returns
    -------
    list[Path]
        Paths of every CSV, Markdown, and PNG written by this call.
    """
    apply_publication_style()
    atlas = pd.read_csv(atlas_path)
    neighbors = pd.read_csv(GAIA_NEIGHBORS_PATH) if GAIA_NEIGHBORS_PATH.exists() else pd.DataFrame()
    galex = pd.read_csv(GALEX_MATCHES_PATH) if GALEX_MATCHES_PATH.exists() else pd.DataFrame()
    sensitivity = pd.read_csv(SENSITIVITY_PATH) if SENSITIVITY_PATH.exists() else pd.DataFrame()
    bootstrap = pd.read_csv(BOOTSTRAP_PATH) if BOOTSTRAP_PATH.exists() else pd.DataFrame()
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    VETTING_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_SUMMARY_PATH.parent.mkdir(parents=True, exist_ok=True)
    PUBLICATION_READINESS_PATH.parent.mkdir(parents=True, exist_ok=True)

    vetting = build_high_value_vetting_table(atlas, neighbors=neighbors)
    vetting.to_csv(HIGH_VALUE_VETTING_PATH, index=False)
    recommendations = build_rule_based_vetting_recommendations(vetting)
    recommendations.to_csv(RULE_BASED_VETTING_RECOMMENDATIONS_PATH, index=False)
    manual_vetting = build_manual_vetting_template(vetting, recommendations=recommendations)
    manual_vetting.to_csv(MANUAL_VETTING_TEMPLATE_PATH, index=False)

    if FINALIZED_VETTING_PATH.exists():
        existing_finalized = pd.read_csv(FINALIZED_VETTING_PATH)
        finalized_vetting = merge_existing_finalized_vetting(manual_vetting, existing_finalized)
    else:
        finalized_vetting = manual_vetting

    completeness = compute_sample_completeness(atlas)
    COMPLETENESS_PATH.parent.mkdir(parents=True, exist_ok=True)
    completeness.to_csv(COMPLETENESS_PATH, index=False)

    validation = validate_against_literature(atlas)
    LITERATURE_BENCHMARKS_PATH.parent.mkdir(parents=True, exist_ok=True)
    validation.to_csv(LITERATURE_BENCHMARKS_PATH, index=False)

    provenance = load_provenance()
    PUBLICATION_READINESS_PATH.write_text(
        render_publication_readiness(
            atlas,
            finalized_vetting,
            recommendations,
            validation=validation,
            sensitivity=sensitivity,
            bootstrap=bootstrap,
            provenance=provenance,
        ),
        encoding="utf-8",
    )
    RESULTS_SUMMARY_PATH.write_text(
        render_results_summary(
            atlas,
            finalized_vetting,
            completeness=completeness,
            validation=validation,
            provenance=provenance,
        ),
        encoding="utf-8",
    )

    outputs = [
        HIGH_VALUE_VETTING_PATH,
        RULE_BASED_VETTING_RECOMMENDATIONS_PATH,
        MANUAL_VETTING_TEMPLATE_PATH,
        COMPLETENESS_PATH,
        LITERATURE_BENCHMARKS_PATH,
        RESULTS_SUMMARY_PATH,
        PUBLICATION_READINESS_PATH,
        FIGURE_DIR / "atlas_class_counts.png",
        FIGURE_DIR / "planet_risk_scatter.png",
        FIGURE_DIR / "uv_tess_activity_scatter.png",
        FIGURE_DIR / "uv_orbit_flux_scatter.png",
        FIGURE_DIR / "sample_completeness.png",
        FIGURE_DIR / "literature_validation.png",
    ]
    save_class_count_plot(atlas, FIGURE_DIR / "atlas_class_counts.png")
    save_planet_risk_scatter(atlas, FIGURE_DIR / "planet_risk_scatter.png")
    save_uv_tess_scatter(atlas, FIGURE_DIR / "uv_tess_activity_scatter.png")
    save_uv_orbit_flux_plot(atlas, FIGURE_DIR / "uv_orbit_flux_scatter.png")
    save_completeness_plot(completeness, FIGURE_DIR / "sample_completeness.png")
    save_validation_plot(validation, FIGURE_DIR / "literature_validation.png")
    outputs.extend(save_tess_diagnostic_plots(atlas))
    outputs.extend(save_galex_context_plots(atlas, neighbors=neighbors, galex=galex))
    return outputs
