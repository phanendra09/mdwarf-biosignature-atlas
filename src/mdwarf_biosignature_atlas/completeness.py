from __future__ import annotations

from pathlib import Path

import pandas as pd


COMPLETENESS_PATH = Path("data/processed/sample_completeness.csv")


def _safe_int(value: object) -> int:
    try:
        return int(value)
    except (TypeError, ValueError):
        return 0


def _fraction(numerator: int, denominator: int) -> float:
    if denominator <= 0:
        return 0.0
    return float(numerator) / float(denominator)


def compute_sample_completeness(atlas: pd.DataFrame) -> pd.DataFrame:
    """Compute per-data-product completeness fractions for the atlas.

    Reports the fraction of unique host systems with Gaia DR3 IDs,
    parallax distances, orbital parameters, GALEX queries, NUV/FUV
    detections, TESS queries, and usable light curves.

    Parameters
    ----------
    atlas : pd.DataFrame
        Risk atlas output from :func:`scoring.build_risk_atlas`.

    Returns
    -------
    pd.DataFrame
        Table with ``category``, ``metric``, ``count``, ``denominator``,
        and ``fraction`` columns.
    """
    if atlas.empty:
        return pd.DataFrame(columns=["category", "metric", "count", "denominator", "fraction"])

    hosts = atlas.drop_duplicates("host_key")
    n_planets = int(len(atlas))
    n_hosts = int(len(hosts))

    high_value_planets = int(atlas["planet_followup_score"].ge(4).sum())
    high_value_hosts = int(hosts["planet_followup_score"].ge(4).sum())

    galex_queried = int(hosts.get("galex_queried", pd.Series(False, index=hosts.index)).fillna(False).sum())
    nuv_detected = int(hosts.get("nuv_detected", pd.Series(False, index=hosts.index)).fillna(False).sum())
    fuv_detected = int(hosts.get("fuv_detected", pd.Series(False, index=hosts.index)).fillna(False).sum())

    tess_status = hosts.get("tess_activity_status", pd.Series("not_queried", index=hosts.index)).astype(str)
    tess_queried = int((tess_status != "not_queried").sum())
    tess_usable = int(tess_status.eq("ok").sum())
    tess_error = int(tess_status.str.startswith("error:").sum())

    has_gaia = int(hosts.get("gaia_source_id", pd.Series(pd.NA, index=hosts.index)).notna().sum())
    has_distance = int(pd.to_numeric(hosts.get("sy_dist"), errors="coerce").notna().sum())
    has_orbit = int(pd.to_numeric(hosts.get("pl_orbsmax"), errors="coerce").notna().sum())
    has_uv_orbit_proxy = int(
        pd.to_numeric(hosts.get("galex_uv_orbit_total_proxy_erg_s_cm2"), errors="coerce").notna().sum()
    )

    very_cool = int(hosts.get("is_very_cool_host", pd.Series(False, index=hosts.index)).fillna(False).sum())

    rows = [
        ("sample", "planet_rows", n_planets, n_planets, 1.0),
        ("sample", "unique_hosts", n_hosts, n_hosts, 1.0),
        ("sample", "very_cool_hosts (Teff<=3500K)", very_cool, n_hosts, _fraction(very_cool, n_hosts)),
        ("sample", "high_value_planets (score>=4)", high_value_planets, n_planets, _fraction(high_value_planets, n_planets)),
        ("sample", "high_value_hosts (score>=4)", high_value_hosts, n_hosts, _fraction(high_value_hosts, n_hosts)),
        ("gaia", "hosts_with_gaia_source_id", has_gaia, n_hosts, _fraction(has_gaia, n_hosts)),
        ("astrometry", "hosts_with_sy_dist", has_distance, n_hosts, _fraction(has_distance, n_hosts)),
        ("astrometry", "hosts_with_pl_orbsmax", has_orbit, n_hosts, _fraction(has_orbit, n_hosts)),
        ("galex", "hosts_queried", galex_queried, n_hosts, _fraction(galex_queried, n_hosts)),
        ("galex", "hosts_with_nuv_detection", nuv_detected, max(galex_queried, 1), _fraction(nuv_detected, galex_queried)),
        ("galex", "hosts_with_fuv_detection", fuv_detected, max(galex_queried, 1), _fraction(fuv_detected, galex_queried)),
        ("galex", "hosts_with_orbit_uv_proxy", has_uv_orbit_proxy, n_hosts, _fraction(has_uv_orbit_proxy, n_hosts)),
        ("tess", "hosts_queried", tess_queried, n_hosts, _fraction(tess_queried, n_hosts)),
        ("tess", "hosts_with_usable_lc", tess_usable, max(tess_queried, 1), _fraction(tess_usable, tess_queried)),
        ("tess", "hosts_with_query_error", tess_error, max(tess_queried, 1), _fraction(tess_error, tess_queried)),
    ]
    return pd.DataFrame(rows, columns=["category", "metric", "count", "denominator", "fraction"])


def render_completeness_markdown(table: pd.DataFrame) -> str:
    if table.empty:
        return "_No completeness metrics available._"
    lines = ["| Category | Metric | Count | Denominator | Fraction |", "| --- | --- | --- | --- | --- |"]
    for _, row in table.iterrows():
        lines.append(
            f"| {row['category']} | {row['metric']} | {int(row['count']):,} | "
            f"{int(row['denominator']):,} | {row['fraction']:.3f} |"
        )
    return "\n".join(lines)


def write_completeness_table(
    atlas: pd.DataFrame,
    output_path: Path = COMPLETENESS_PATH,
) -> Path:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    table = compute_sample_completeness(atlas)
    table.to_csv(output_path, index=False)
    return output_path
