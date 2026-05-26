from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from mdwarf_biosignature_atlas.galex import GALEX_MATCHES_PATH
from mdwarf_biosignature_atlas.gaia import GAIA_HOSTS_PATH
from mdwarf_biosignature_atlas.targets import TARGETS_PATH, load_targets
from mdwarf_biosignature_atlas.tess import TESS_ACTIVITY_PATH
from mdwarf_biosignature_atlas.uv import add_uv_flux_metrics


RISK_ATLAS_PATH = Path("data/processed/mdwarf_biosignature_risk_atlas.csv")

TARGET_UNCERTAINTY_COLUMNS = [
    "sy_disterr1",
    "sy_disterr2",
    "st_tefferr1",
    "st_tefferr2",
    "pl_orbsmaxerr1",
    "pl_orbsmaxerr2",
    "pl_radeerr1",
    "pl_radeerr2",
    "pl_eqterr1",
    "pl_eqterr2",
    "pl_insolerr1",
    "pl_insolerr2",
]


def _load_optional_csv(path: Path, dtype: dict[str, str] | None = None) -> pd.DataFrame:
    if not path.exists():
        return pd.DataFrame()
    return pd.read_csv(path, dtype=dtype)


def _boolish(series: pd.Series) -> pd.Series:
    if series.empty:
        return series.astype(bool)
    if series.dtype == bool:
        return series.fillna(False)
    return series.astype(str).str.lower().isin({"true", "t", "1", "yes"})


def _risk_notes(row: pd.Series) -> str:
    notes = []
    if row["nuv_detected"]:
        notes.append("NUV detected")
    if row["fuv_detected"]:
        notes.append("FUV detected")
    if row["uv_active_proxy"]:
        notes.append("blue NUV-K proxy")
    if row["stellar_uv_exposure_score"] >= 3:
        notes.append("high orbit UV proxy")
    if row["tess_activity_detected"]:
        notes.append("TESS activity candidate")
    if row["gaia_ruwe_high"]:
        notes.append("high RUWE")
    if row["gaia_non_single"]:
        notes.append("Gaia non-single-star flag")
    if row["gaia_duplicated"]:
        notes.append("Gaia duplicated source")
    if row["catalog_multiple_star"]:
        notes.append("catalog multiple-star system")
    if not row["galex_queried"]:
        notes.append("GALEX not queried yet")
    return "; ".join(notes) if notes else "no first-pass risk flag"


def build_risk_atlas(
    targets: pd.DataFrame,
    gaia: pd.DataFrame | None = None,
    galex: pd.DataFrame | None = None,
    tess: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Build the M-dwarf biosignature false-positive risk atlas.

    Merges target, Gaia DR3, GALEX, and TESS datasets and computes:

    - UV detection and exposure scores (GALEX NUV/FUV)
    - TESS stellar activity scores (flare candidates)
    - Gaia contamination scores (RUWE, NSS, duplicated_source)
    - Transmission Spectroscopy Metric (Kempton et al. 2018, PASP 130, 114401)
    - Composite risk classification (``atlas_class``)

    Parameters
    ----------
    targets : pd.DataFrame
        Prepared target table from :func:`targets.prepare_targets`.
    gaia : pd.DataFrame or None
        Gaia DR3 host sources with ``ruwe``, ``non_single_star``,
        ``duplicated_source`` columns.
    galex : pd.DataFrame or None
        GALEX UV host matches with NUV/FUV magnitudes and fluxes.
    tess : pd.DataFrame or None
        TESS activity metrics with ``tess_activity_score`` and
        ``tess_flare_candidate_count``.

    Returns
    -------
    pd.DataFrame
        Risk atlas sorted by follow-up priority, with columns for
        scores, alerts, TSM, and classification.

    References
    ----------
    Kempton et al. 2018, PASP 130, 114401 (TSM).
    Chen & Kipping 2017, ApJ 834, 17 (mass-radius relation).
    Lindegren et al. 2021, A&A 649, A4 (RUWE threshold).
    """
    out = targets.copy()

    if gaia is not None and not gaia.empty:
        gaia = gaia.copy()
        gaia["gaia_source_id"] = gaia["gaia_source_id"].astype("string")
        out["gaia_source_id"] = out["gaia_source_id"].astype("string")
        out = out.merge(
            gaia.drop(columns=["hostname"], errors="ignore"),
            on=["host_key", "gaia_source_id"],
            how="left",
            suffixes=("", "_gaia"),
        )

    if galex is not None and not galex.empty:
        out = out.merge(
            galex.drop(columns=["hostname", "gaia_source_id", "ra", "dec"], errors="ignore"),
            on="host_key",
            how="left",
        )

    if tess is not None and not tess.empty:
        out = out.merge(
            tess.drop(columns=["hostname", "gaia_source_id", "tic_id", "ra", "dec"], errors="ignore"),
            on="host_key",
            how="left",
        )

    # Defensively initialize standard columns from target and external datasets if they are missing
    # to prevent KeyErrors during mathematical processing in build_risk_atlas and add_uv_flux_metrics.
    required_cols = [
        "pl_rade",
        "pl_eqt",
        "pl_insol",
        "st_rad",
        "pl_bmasse",
        "sy_kmag",
        "pl_orbsmax",
        "sy_dist",
        *TARGET_UNCERTAINTY_COLUMNS,
        "ruwe",
        "non_single_star",
        "duplicated_source",
        "sy_snum",
        "galex_match_count",
        "galex_nuv_mag",
        "galex_nuv_flux",
        "galex_fuv_mag",
        "galex_fuv_flux",
        "galex_nuv_fluxerr",
        "galex_fuv_fluxerr",
        "galex_nuv_magerr",
        "galex_fuv_magerr",
        "stellar_uv_exposure_score",
        "tess_activity_status",
        "tess_flare_candidate_count",
        "tess_activity_score",
    ]
    for col in required_cols:
        if col not in out:
            out[col] = pd.Series(np.nan, index=out.index)

    out["galex_queried"] = out["galex_match_count"].notna()
    out["galex_match_count"] = out["galex_match_count"].fillna(0)
    out["nuv_detected"] = out["galex_nuv_mag"].notna() | out["galex_nuv_flux"].notna()
    out["fuv_detected"] = out["galex_fuv_mag"].notna() | out["galex_fuv_flux"].notna()
    out["nuv_k_color"] = pd.to_numeric(out["galex_nuv_mag"], errors="coerce") - pd.to_numeric(
        out["sy_kmag"], errors="coerce"
    )
    out = add_uv_flux_metrics(out)
    out["uv_active_proxy"] = out["nuv_k_color"].lt(10).fillna(False)
    out["tess_activity_status"] = out.get(
        "tess_activity_status", pd.Series("not_queried", index=out.index)
    ).fillna("not_queried")
    out["tess_flare_candidate_count"] = pd.to_numeric(
        out.get("tess_flare_candidate_count", pd.Series(0, index=out.index)), errors="coerce"
    ).fillna(0)
    out["tess_activity_score"] = pd.to_numeric(
        out.get("tess_activity_score", pd.Series(0, index=out.index)), errors="coerce"
    ).fillna(0)
    out["tess_activity_detected"] = out["tess_activity_score"].gt(0) | out[
        "tess_flare_candidate_count"
    ].gt(0)

    out["gaia_ruwe_high"] = pd.to_numeric(out.get("ruwe"), errors="coerce").gt(1.4).fillna(False)
    out["gaia_non_single"] = pd.to_numeric(out.get("non_single_star"), errors="coerce").fillna(0).gt(0)
    out["gaia_duplicated"] = _boolish(out.get("duplicated_source", pd.Series(False, index=out.index)))
    out["catalog_multiple_star"] = pd.to_numeric(out.get("sy_snum"), errors="coerce").fillna(1).gt(1)

    out["planet_followup_score"] = (
        out["is_rocky_candidate"].astype(int) * 2
        + out["is_temperate_candidate"].astype(int) * 2
        + out["is_transiting"].astype(int)
    )

    # --- Transmission Spectroscopy Metric (TSM) Upgrade (Kempton et al. 2018) ---
    # Coalesce measured planetary mass, fallback to Chen & Kipping (2017) relation: M = 0.97 * R^1.37
    mass = pd.to_numeric(out.get("pl_bmasse", pd.Series(np.nan, index=out.index)), errors="coerce")
    mass = mass.fillna(0.97 * np.power(out["pl_rade"], 1.37))

    # Establish TSM scale factors by planetary radius boundaries
    tsm_conditions = [
        out["pl_rade"].lt(1.5),
        out["pl_rade"].ge(1.5) & out["pl_rade"].lt(2.75),
    ]
    tsm_scale_factors = [1.15, 1.90]
    scale_factor = np.select(tsm_conditions, tsm_scale_factors, default=1.0)

    # M-dwarf J-mag proxy using K_s-band magnitude: J ≈ K + 0.85
    j_mag = pd.to_numeric(out["sy_kmag"], errors="coerce") + 0.85

    # Calculate Kempton TSM
    st_rad = pd.to_numeric(out["st_rad"], errors="coerce").fillna(1.0)
    tsm = scale_factor * np.power(10.0, -0.2 * j_mag) * (
        (np.power(out["pl_rade"], 3) * out["pl_eqt"]) / (mass * np.square(st_rad))
    )
    out["planet_tsm"] = pd.to_numeric(tsm, errors="coerce").fillna(0.0)
    out["stellar_uv_detection_score"] = (
        out["nuv_detected"].astype(int) * 2
        + out["fuv_detected"].astype(int) * 2
        + out["uv_active_proxy"].astype(int)
        + (out["is_very_cool_host"] & (out["nuv_detected"] | out["fuv_detected"])).astype(int)
    )
    out["stellar_uv_risk_score"] = pd.concat(
        [out["stellar_uv_detection_score"], out["stellar_uv_exposure_score"]],
        axis=1,
    ).max(axis=1)
    out["stellar_activity_risk_score"] = out["tess_activity_score"].clip(lower=0, upper=4)
    out["contamination_risk_score"] = (
        out["gaia_ruwe_high"].astype(int) * 2
        + out["gaia_non_single"].astype(int) * 2
        + out["gaia_duplicated"].astype(int)
        + out["catalog_multiple_star"].astype(int)
    )
    out["biosignature_false_positive_risk_score"] = (
        out["stellar_uv_risk_score"]
        + out["stellar_activity_risk_score"]
        + out["contamination_risk_score"]
    )
    # Keep physical activity and observational contamination separable for interpretation.
    out["physical_activity_risk_score"] = (
        out["stellar_uv_risk_score"] + out["stellar_activity_risk_score"]
    )
    out["observational_contamination_score"] = out["contamination_risk_score"]
    out["tess_activity_alert"] = out["stellar_activity_risk_score"].ge(3)
    out["uv_exposure_alert"] = out["stellar_uv_risk_score"].ge(5)
    out["physical_activity_alert"] = (
        out["physical_activity_risk_score"].ge(5) | out["tess_activity_alert"]
    )
    out["observational_contamination_alert"] = out["observational_contamination_score"].ge(2)

    conditions = [
        # 1. High value but high physical hazard (stellar activity or UV)
        out["planet_followup_score"].ge(4) & out["physical_activity_risk_score"].ge(5),

        # 2. General high physical hazard (all planet sizes)
        out["physical_activity_risk_score"].ge(5),

        # 3. High value but contaminated target (high RUWE / unresolved binary, but quiet star)
        out["planet_followup_score"].ge(4) & out["observational_contamination_score"].ge(2),

        # 4. Cleaner High Value Targets: High priority, low physical activity, low contamination, and GALEX queried
        out["planet_followup_score"].ge(4)
        & out["physical_activity_risk_score"].le(2)
        & out["observational_contamination_score"].le(1)
        & out["galex_queried"],

        # 5. Missing critical data
        ~out["galex_queried"],
    ]
    labels = [
        "high_value_high_false_positive_risk",
        "high_false_positive_risk",
        "high_value_contaminated_target",
        "cleaner_high_value_target",
        "needs_uv_crossmatch",
    ]
    out["atlas_class"] = np.select(conditions, labels, default="moderate_or_low_first_pass_risk")
    out["risk_notes"] = out.apply(_risk_notes, axis=1)

    sort_cols = [
        "planet_followup_score",
        "biosignature_false_positive_risk_score",
        "atlas_priority_seed",
        "sy_dist",
    ]
    return out.sort_values(sort_cols, ascending=[False, False, False, True])


def build_from_default_paths() -> pd.DataFrame:
    """Build the risk atlas from default on-disk CSV paths.

    Convenience entry point that loads targets, Gaia, GALEX, and TESS
    CSVs from their standard locations and calls :func:`build_risk_atlas`.

    Returns
    -------
    pd.DataFrame
        Complete risk atlas.
    """
    targets = load_targets(TARGETS_PATH)
    gaia = _load_optional_csv(GAIA_HOSTS_PATH, dtype={"source_id": "string", "gaia_source_id": "string"})
    galex = _load_optional_csv(GALEX_MATCHES_PATH, dtype={"gaia_source_id": "string"})
    tess = _load_optional_csv(TESS_ACTIVITY_PATH, dtype={"gaia_source_id": "string"})
    return build_risk_atlas(targets, gaia=gaia, galex=galex, tess=tess)
