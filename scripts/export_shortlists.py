from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import pandas as pd

from mdwarf_biosignature_atlas.scoring import RISK_ATLAS_PATH


OUT_DIR = Path("data/processed/shortlists")


SHORTLIST_COLUMNS = [
    "pl_name",
    "hostname",
    "sy_dist",
    "st_teff",
    "pl_rade",
    "pl_eqt",
    "planet_tsm",
    "is_rocky_core",
    "is_super_earth",
    "is_strict_hz",
    "planet_followup_score",
    "stellar_uv_risk_score",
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
    "galex_uv_orbit_total_proxy_erg_s_cm2",
    "galex_uv_orbit_total_proxy_err_erg_s_cm2",
    "galex_fuv_to_nuv_orbit_proxy_ratio",
    "galex_fuv_to_nuv_orbit_proxy_ratio_err",
    "atlas_class",
    "risk_notes",
]


def write_shortlist(
    df: pd.DataFrame,
    filename: str,
    mask: pd.Series,
    sort_columns: list[str] | None = None,
    ascending: list[bool] | None = None,
) -> Path:
    path = OUT_DIR / filename
    available = [col for col in SHORTLIST_COLUMNS if col in df.columns]
    rows = df.loc[mask, available].copy()
    if sort_columns:
        present = [column for column in sort_columns if column in rows.columns]
        if present:
            rows = rows.sort_values(
                present,
                ascending=ascending[: len(present)] if ascending else [False] * len(present),
            )
    rows.to_csv(path, index=False)
    return path


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    atlas = pd.read_csv(RISK_ATLAS_PATH)

    outputs = [
        write_shortlist(
            atlas,
            "high_value_high_false_positive_risk.csv",
            atlas["atlas_class"].eq("high_value_high_false_positive_risk"),
            sort_columns=["physical_activity_risk_score", "planet_tsm", "sy_dist"],
            ascending=[False, False, True],
        ),
        write_shortlist(
            atlas,
            "high_false_positive_risk.csv",
            atlas["atlas_class"].eq("high_false_positive_risk"),
            sort_columns=["physical_activity_risk_score", "planet_tsm", "sy_dist"],
            ascending=[False, False, True],
        ),
        write_shortlist(
            atlas,
            "high_value_contaminated_targets.csv",
            atlas["atlas_class"].eq("high_value_contaminated_target"),
            sort_columns=["planet_tsm", "observational_contamination_score", "sy_dist"],
            ascending=[False, False, True],
        ),
        write_shortlist(
            atlas,
            "cleaner_high_value_targets.csv",
            atlas["atlas_class"].eq("cleaner_high_value_target"),
            sort_columns=["planet_tsm", "sy_dist"],
            ascending=[False, True],
        ),
        write_shortlist(
            atlas,
            "tess_activity_candidates.csv",
            pd.to_numeric(atlas["stellar_activity_risk_score"], errors="coerce").fillna(0).gt(0),
            sort_columns=["stellar_activity_risk_score", "planet_tsm", "sy_dist"],
            ascending=[False, False, True],
        ),
    ]

    for path in outputs:
        print(f"Wrote {path}")


if __name__ == "__main__":
    main()
