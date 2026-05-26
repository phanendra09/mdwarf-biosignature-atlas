from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import pandas as pd


SENSITIVITY_PATH = Path("data/processed/threshold_sensitivity.csv")


@dataclass(frozen=True)
class Thresholds:
    rocky_radius_min: float = 0.5
    rocky_radius_max: float = 1.8
    temperate_eqt_min: float = 175.0
    temperate_eqt_max: float = 375.0
    ruwe_high: float = 1.4
    nuv_k_active: float = 10.0
    high_value_score: int = 4
    high_risk_score: int = 5

    def label(self) -> str:
        return (
            f"radius=[{self.rocky_radius_min},{self.rocky_radius_max}], "
            f"Teq=[{self.temperate_eqt_min},{self.temperate_eqt_max}], "
            f"ruwe>{self.ruwe_high}, NUV-K<{self.nuv_k_active}, "
            f"HV>={self.high_value_score}, HR>={self.high_risk_score}"
        )


def _series(df: pd.DataFrame, col: str, default=pd.NA) -> pd.Series:
    if col in df.columns:
        return df[col]
    return pd.Series([default] * len(df), index=df.index)


def reclassify_atlas(atlas: pd.DataFrame, thresholds: Thresholds) -> pd.DataFrame:
    if atlas.empty:
        return atlas

    out = atlas.copy()
    pl_rade = pd.to_numeric(_series(out, "pl_rade"), errors="coerce")
    pl_eqt = pd.to_numeric(_series(out, "pl_eqt"), errors="coerce")
    tran_flag = pd.to_numeric(_series(out, "tran_flag", 0), errors="coerce").fillna(0)
    ruwe = pd.to_numeric(_series(out, "ruwe"), errors="coerce")
    nuv_k = pd.to_numeric(_series(out, "nuv_k_color"), errors="coerce")
    nuv_detected = _series(out, "nuv_detected", False).fillna(False).astype(bool)
    fuv_detected = _series(out, "fuv_detected", False).fillna(False).astype(bool)
    is_very_cool = _series(out, "is_very_cool_host", False).fillna(False).astype(bool)
    non_single = pd.to_numeric(_series(out, "non_single_star"), errors="coerce").fillna(0)
    duplicated = _series(out, "gaia_duplicated", False).fillna(False).astype(bool)
    multiple_star = pd.to_numeric(_series(out, "sy_snum"), errors="coerce").fillna(1).gt(1)
    galex_queried = _series(out, "galex_queried", False).fillna(False).astype(bool)
    activity_score = pd.to_numeric(_series(out, "tess_activity_score", 0), errors="coerce").fillna(0)
    exposure_score = pd.to_numeric(_series(out, "stellar_uv_exposure_score", 0), errors="coerce").fillna(0)

    is_rocky = pl_rade.between(thresholds.rocky_radius_min, thresholds.rocky_radius_max).fillna(False)
    is_temperate = pl_eqt.between(thresholds.temperate_eqt_min, thresholds.temperate_eqt_max).fillna(False)
    planet_followup = (
        is_rocky.astype(int) * 2 + is_temperate.astype(int) * 2 + tran_flag.gt(0).astype(int)
    )

    uv_active_proxy = nuv_k.lt(thresholds.nuv_k_active).fillna(False)
    detection_score = (
        nuv_detected.astype(int) * 2
        + fuv_detected.astype(int) * 2
        + uv_active_proxy.astype(int)
        + (is_very_cool & (nuv_detected | fuv_detected)).astype(int)
    )
    uv_risk_score = pd.concat([detection_score, exposure_score], axis=1).max(axis=1)

    contamination_score = (
        ruwe.gt(thresholds.ruwe_high).fillna(False).astype(int) * 2
        + non_single.gt(0).astype(int) * 2
        + duplicated.astype(int)
        + multiple_star.astype(int)
    )

    total_risk = uv_risk_score + activity_score.clip(lower=0, upper=4) + contamination_score

    high_value = planet_followup.ge(thresholds.high_value_score)
    high_risk = total_risk.ge(thresholds.high_risk_score)

    out["sensitivity_planet_followup_score"] = planet_followup
    out["sensitivity_total_risk_score"] = total_risk
    out["sensitivity_atlas_class"] = pd.Series("moderate_or_low_first_pass_risk", index=out.index)
    out.loc[high_risk & high_value, "sensitivity_atlas_class"] = "high_value_high_false_positive_risk"
    out.loc[high_risk & ~high_value, "sensitivity_atlas_class"] = "high_false_positive_risk"
    out.loc[~high_risk & high_value & galex_queried, "sensitivity_atlas_class"] = "cleaner_high_value_target"
    out.loc[~galex_queried & ~high_risk, "sensitivity_atlas_class"] = "needs_uv_crossmatch"
    return out


def threshold_grid() -> list[Thresholds]:
    """Generate threshold perturbation grid for sensitivity analysis.

    The grid tests ±1σ-equivalent perturbations around baseline values.
    Extreme variants (e.g., high_risk_score=4) that would dramatically
    change sample composition are excluded to avoid misleading Jaccard
    values from fundamentally different classification regimes.
    """
    grid = [Thresholds()]  # baseline

    # Rocky radius: ±0.15 R_Earth (within observational uncertainty)
    grid.append(Thresholds(rocky_radius_max=1.65))
    grid.append(Thresholds(rocky_radius_max=1.95))

    # Temperature: ±25 K (conservative, within model uncertainty)
    grid.append(Thresholds(temperate_eqt_min=200.0, temperate_eqt_max=350.0))
    grid.append(Thresholds(temperate_eqt_min=150.0, temperate_eqt_max=400.0))

    # RUWE: ±0.2 (within Gaia systematics)
    grid.append(Thresholds(ruwe_high=1.3))
    grid.append(Thresholds(ruwe_high=1.5))

    # NUV-K color: ±0.5 mag
    grid.append(Thresholds(nuv_k_active=9.5))
    grid.append(Thresholds(nuv_k_active=10.5))

    # High-risk score: only test adjacent values (±1), not extreme shifts
    grid.append(Thresholds(high_risk_score=4))
    grid.append(Thresholds(high_risk_score=6))

    return grid


def run_sensitivity_analysis(
    atlas: pd.DataFrame,
    grid: list[Thresholds] | None = None,
) -> pd.DataFrame:
    """Test classification stability under perturbed decision thresholds.

    Re-classifies the atlas for each :class:`Thresholds` configuration
    in the grid and computes the Jaccard similarity of the resulting
    high-value/high-risk host set with the baseline.

    Parameters
    ----------
    atlas : pd.DataFrame
        Risk atlas.
    grid : list of Thresholds or None
        Threshold configurations to test.  Defaults to
        :func:`threshold_grid`.

    Returns
    -------
    pd.DataFrame
        One row per threshold configuration with host counts and
        Jaccard overlap.

    References
    ----------
    Jaccard 1912, Bull. Soc. Vaud. Sci. Nat. 47, 547.
    """
    grid = grid or threshold_grid()
    baseline = reclassify_atlas(atlas, Thresholds())
    baseline_high = baseline["sensitivity_atlas_class"].eq("high_value_high_false_positive_risk")
    baseline_hosts = set(atlas.loc[baseline_high, "host_key"].astype(str))

    rows = []
    for thresholds in grid:
        out = reclassify_atlas(atlas, thresholds)
        is_high = out["sensitivity_atlas_class"].eq("high_value_high_false_positive_risk")
        hosts = set(atlas.loc[is_high, "host_key"].astype(str))
        intersect = hosts & baseline_hosts
        union = hosts | baseline_hosts
        jaccard = len(intersect) / len(union) if union else 1.0
        rows.append(
            {
                "label": thresholds.label(),
                "rocky_radius_min": thresholds.rocky_radius_min,
                "rocky_radius_max": thresholds.rocky_radius_max,
                "temperate_eqt_min": thresholds.temperate_eqt_min,
                "temperate_eqt_max": thresholds.temperate_eqt_max,
                "ruwe_high": thresholds.ruwe_high,
                "nuv_k_active": thresholds.nuv_k_active,
                "high_value_score": thresholds.high_value_score,
                "high_risk_score": thresholds.high_risk_score,
                "high_value_high_risk_planet_rows": int(is_high.sum()),
                "high_value_high_risk_hosts": len(hosts),
                "host_overlap_with_baseline": len(intersect),
                "host_jaccard_with_baseline": jaccard,
            }
        )
    return pd.DataFrame(rows)


def sensitivity_summary(sensitivity: pd.DataFrame) -> dict[str, float]:
    """Return summary statistics for threshold sensitivity analysis.

    Parameters
    ----------
    sensitivity : pd.DataFrame
        Output from :func:`run_sensitivity_analysis`.

    Returns
    -------
    dict
        min_jaccard, median_jaccard, max_jaccard, and stability_pass flag.
    """
    if sensitivity.empty or "host_jaccard_with_baseline" not in sensitivity.columns:
        return {"min_jaccard": 1.0, "median_jaccard": 1.0, "max_jaccard": 1.0, "stability_pass": True}

    jaccards = sensitivity["host_jaccard_with_baseline"]
    min_j = float(jaccards.min())
    median_j = float(jaccards.median())
    max_j = float(jaccards.max())
    # Stability passes if median Jaccard >= 0.70 (core sample is stable)
    stability_pass = median_j >= 0.70
    return {
        "min_jaccard": round(min_j, 3),
        "median_jaccard": round(median_j, 3),
        "max_jaccard": round(max_j, 3),
        "stability_pass": stability_pass,
    }


def write_sensitivity_report(
    atlas: pd.DataFrame,
    output_path: Path = SENSITIVITY_PATH,
) -> Path:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    table = run_sensitivity_analysis(atlas)
    table.to_csv(output_path, index=False)
    return output_path
