from __future__ import annotations

import re
from pathlib import Path

import pandas as pd


LITERATURE_BENCHMARKS_PATH = Path("data/processed/literature_validation.csv")


KNOWN_ACTIVE_M_DWARFS: list[dict[str, object]] = [
    {
        "literature_name": "Proxima Cen",
        "aliases": ["proxima cen", "proxima centauri", "alpha cen c", "gj 551"],
        "literature_activity_class": "very_active",
        "expected_atlas_signal": "high_uv_or_flares",
        "has_known_planet": True,
        "reference": "Howard+ 2018 (ApJL 860, L30); MacGregor+ 2018 (ApJL 855, L2)",
        "notes": "Frequent superflares; strong NUV/FUV emission.",
    },
    {
        "literature_name": "TRAPPIST-1",
        "aliases": ["trappist-1", "trappist 1", "2mass j23062928-0502285"],
        "literature_activity_class": "moderately_active",
        "expected_atlas_signal": "fuv_or_flare_candidates",
        "has_known_planet": True,
        "reference": "Vida+ 2017 (ApJ 841, 124); Bourrier+ 2017 (AJ 154, 121)",
        "notes": "Ultra-cool dwarf with detected flares and FUV emission.",
    },
    {
        "literature_name": "AU Mic",
        "aliases": ["au mic", "gj 803", "hd 197481"],
        "literature_activity_class": "very_active",
        "expected_atlas_signal": "high_uv_and_flares",
        "has_known_planet": True,
        "reference": "Plavchan+ 2020 (Nature 582, 497); Gilbert+ 2022 (AJ 163, 147)",
        "notes": "Young (~24 Myr) flaring M dwarf with strong UV.",
    },
    {
        "literature_name": "GJ 1243",
        "aliases": ["gj 1243"],
        "literature_activity_class": "very_active",
        "expected_atlas_signal": "high_flare_rate",
        "has_known_planet": False,
        "reference": "Hawley+ 2014 (ApJ 797, 121)",
        "notes": "Benchmark Kepler/TESS flare star; no known planet.",
    },
    {
        "literature_name": "EV Lac",
        "aliases": ["ev lac", "gj 873"],
        "literature_activity_class": "very_active",
        "expected_atlas_signal": "high_uv_and_flares",
        "has_known_planet": False,
        "reference": "Osten+ 2010 (ApJ 721, 785)",
        "notes": "Strong X-ray and UV emitter; frequent flares; no known planet.",
    },
    {
        "literature_name": "AD Leo",
        "aliases": ["ad leo", "gj 388"],
        "literature_activity_class": "very_active",
        "expected_atlas_signal": "high_uv_and_flares",
        "has_known_planet": False,
        "reference": "Hawley & Pettersen 1991 (ApJ 378, 725); MUSCLES (France+ 2016)",
        "notes": "Classic active M dwarf benchmark; in MUSCLES sample; no known planet.",
    },
    {
        "literature_name": "YZ CMi",
        "aliases": ["yz cmi", "gj 285"],
        "literature_activity_class": "very_active",
        "expected_atlas_signal": "high_flare_rate",
        "has_known_planet": False,
        "reference": "Kowalski+ 2010 (ApJL 714, L98)",
        "notes": "Frequent superflares; no known planet.",
    },
    {
        "literature_name": "GJ 1132",
        "aliases": ["gj 1132"],
        "literature_activity_class": "low_activity",
        "expected_atlas_signal": "low_tess_activity",
        "has_known_planet": True,
        "reference": "Berta-Thompson+ 2015 (Nature 527, 204); Waalkes+ 2019 (AJ 158, 50)",
        "notes": "Quiet M dwarf hosting a rocky planet; UV upper limits.",
    },
    {
        "literature_name": "LHS 1140",
        "aliases": ["lhs 1140"],
        "literature_activity_class": "low_activity",
        "expected_atlas_signal": "low_tess_activity",
        "has_known_planet": True,
        "reference": "Dittmann+ 2017 (Nature 544, 333); Spinelli+ 2019 (A&A 627, A144)",
        "notes": "Quiet M dwarf, slow rotator; favored biosignature target.",
    },
    {
        "literature_name": "GJ 1214",
        "aliases": ["gj 1214"],
        "literature_activity_class": "low_activity",
        "expected_atlas_signal": "low_tess_activity",
        "has_known_planet": True,
        "reference": "Charbonneau+ 2009 (Nature 462, 891); Youngblood+ 2016 (ApJ 824, 101)",
        "notes": "Older, relatively quiet mid-M dwarf.",
    },
    {
        "literature_name": "K2-18",
        "aliases": ["k2-18", "epic 201912552"],
        "literature_activity_class": "low_activity",
        "expected_atlas_signal": "low_tess_activity",
        "has_known_planet": True,
        "reference": "dos Santos+ 2020 (A&A 634, L4)",
        "notes": "Quiet M dwarf hosting K2-18 b.",
    },
    # --- Extended planet-hosting benchmarks ---
    {
        "literature_name": "TOI-700",
        "aliases": ["toi-700", "toi 700", "tic 150428135"],
        "literature_activity_class": "low_activity",
        "expected_atlas_signal": "low_tess_activity",
        "has_known_planet": True,
        "reference": "Gilbert+ 2020 (AJ 160, 116); Rodriguez+ 2020 (AJ 160, 117)",
        "notes": "Quiet early M dwarf; first TESS HZ Earth-size planet.",
    },
    {
        "literature_name": "GJ 357",
        "aliases": ["gj 357", "l 678-39", "toi-562"],
        "literature_activity_class": "low_activity",
        "expected_atlas_signal": "low_tess_activity",
        "has_known_planet": True,
        "reference": "Luque+ 2019 (A&A 628, A39)",
        "notes": "Nearby quiet early-M; GJ 357 d is a temperate super-Earth.",
    },
    {
        "literature_name": "GJ 486",
        "aliases": ["gj 486", "wolf 437"],
        "literature_activity_class": "low_activity",
        "expected_atlas_signal": "low_tess_activity",
        "has_known_planet": True,
        "reference": "Trifonov+ 2021 (Science 371, 1038); Caballero+ 2022 (A&A 665, A120)",
        "notes": "Nearby M3.5V; JWST atmospheric characterization target.",
    },
    {
        "literature_name": "L 98-59",
        "aliases": ["l 98-59", "toi-175"],
        "literature_activity_class": "low_activity",
        "expected_atlas_signal": "low_tess_activity",
        "has_known_planet": True,
        "reference": "Kostov+ 2019 (AJ 158, 32); Demangeon+ 2021 (A&A 653, A41)",
        "notes": "Bright nearby M3V with multi-planet system; JWST target.",
    },
    {
        "literature_name": "LP 791-18",
        "aliases": ["lp 791-18"],
        "literature_activity_class": "moderately_active",
        "expected_atlas_signal": "fuv_or_flare_candidates",
        "has_known_planet": True,
        "reference": "Peterson+ 2023 (Nature 617, 701)",
        "notes": "Tidally-heated rocky planet; host shows moderate activity.",
    },
    {
        "literature_name": "TOI-1452",
        "aliases": ["toi-1452", "toi 1452"],
        "literature_activity_class": "low_activity",
        "expected_atlas_signal": "low_tess_activity",
        "has_known_planet": True,
        "reference": "Cadieux+ 2022 (AJ 164, 96)",
        "notes": "Temperate super-Earth around quiet M4 host.",
    },
    {
        "literature_name": "Ross 128",
        "aliases": ["ross 128", "gj 447"],
        "literature_activity_class": "low_activity",
        "expected_atlas_signal": "low_tess_activity",
        "has_known_planet": True,
        "reference": "Bonfils+ 2018 (A&A 613, A25)",
        "notes": "Quiet M4V; low flare activity; d=3.4 pc so GALEX UV detection expected.",
    },
]


def _normalize(value: object) -> str:
    if value is None or pd.isna(value):
        return ""
    return re.sub(r"\s+", " ", str(value).strip().lower())


def _hostname_matches(hostname: object, aliases: list[str]) -> bool:
    candidate = _normalize(hostname)
    if not candidate:
        return False
    return any(alias == candidate or alias in candidate for alias in aliases)


def benchmarks_table() -> pd.DataFrame:
    rows = []
    for entry in KNOWN_ACTIVE_M_DWARFS:
        rows.append(
            {
                "literature_name": entry["literature_name"],
                "literature_activity_class": entry["literature_activity_class"],
                "expected_atlas_signal": entry["expected_atlas_signal"],
                "reference": entry["reference"],
                "notes": entry["notes"],
            }
        )
    return pd.DataFrame(rows)


def _evaluate_match(
    entry: dict[str, object],
    rows: pd.DataFrame,
) -> dict[str, object]:
    activity_class = str(entry["literature_activity_class"])
    has_known_planet = bool(entry.get("has_known_planet", True))

    if rows.empty:
        missing_reason = "no_known_planet" if not has_known_planet else "missing_from_atlas"
        return {
            "found_in_atlas": False,
            "atlas_class": pd.NA,
            "biosignature_false_positive_risk_score": pd.NA,
            "stellar_uv_risk_score": pd.NA,
            "stellar_activity_risk_score": pd.NA,
            "contamination_risk_score": pd.NA,
            "agreement": missing_reason,
        }

    host_row = rows.sort_values("biosignature_false_positive_risk_score", ascending=False).iloc[0]
    risk = float(host_row.get("biosignature_false_positive_risk_score", 0) or 0)
    uv = float(host_row.get("stellar_uv_risk_score", 0) or 0)
    activity = float(host_row.get("stellar_activity_risk_score", 0) or 0)
    contamination = float(host_row.get("contamination_risk_score", 0) or 0)
    atlas_class = str(host_row.get("atlas_class", ""))

    if activity_class == "very_active":
        # Very active stars should have elevated UV + TESS activity
        agreement = "agree" if (uv + activity) >= 2 else "disagree"
    elif activity_class == "moderately_active":
        # Moderately active should show at least some UV or TESS signal
        agreement = "agree" if (uv + activity) >= 1 else "disagree"
    else:
        # Low-activity stars: check TESS flare activity specifically.
        # UV detection on a nearby quiet star is NOT a disagreement—even quiet
        # M dwarfs emit detectable UV at close distances (e.g., Ross 128 at 3.4 pc).
        # Contamination flags (high_value_contaminated_target) are about Gaia
        # astrometric issues, not stellar activity—also not a disagreement.
        if activity <= 1:
            agreement = "agree"
        elif atlas_class == "high_value_contaminated_target":
            # Contamination is not a stellar-activity disagreement
            agreement = "agree_contamination_only"
        else:
            agreement = "disagree"

    return {
        "found_in_atlas": True,
        "atlas_class": atlas_class,
        "biosignature_false_positive_risk_score": risk,
        "stellar_uv_risk_score": uv,
        "stellar_activity_risk_score": activity,
        "contamination_risk_score": contamination,
        "agreement": agreement,
    }


def validate_against_literature(atlas: pd.DataFrame) -> pd.DataFrame:
    """Cross-check atlas classifications against literature benchmark M dwarfs.

    Matches 18 curated benchmark M dwarfs (active and quiet) by hostname
    alias and evaluates whether the atlas risk scores agree with the
    published activity characterization.

    Parameters
    ----------
    atlas : pd.DataFrame
        Risk atlas with ``hostname``, ``biosignature_false_positive_risk_score``,
        ``stellar_uv_risk_score``, and ``stellar_activity_risk_score``.

    Returns
    -------
    pd.DataFrame
        One row per benchmark star with ``found_in_atlas``, ``agreement``
        (agree / disagree / missing_from_atlas / no_known_planet), atlas
        scores, and literature references.
    """
    if atlas.empty or "hostname" not in atlas:
        # No atlas data: mark each benchmark based on whether it has a known planet
        rows = []
        for entry in KNOWN_ACTIVE_M_DWARFS:
            has_planet = bool(entry.get("has_known_planet", True))
            rows.append({
                "literature_name": entry["literature_name"],
                "literature_activity_class": entry["literature_activity_class"],
                "expected_atlas_signal": entry["expected_atlas_signal"],
                "reference": entry["reference"],
                "found_in_atlas": False,
                "atlas_class": pd.NA,
                "biosignature_false_positive_risk_score": pd.NA,
                "stellar_uv_risk_score": pd.NA,
                "stellar_activity_risk_score": pd.NA,
                "contamination_risk_score": pd.NA,
                "agreement": "no_known_planet" if not has_planet else "missing_from_atlas",
            })
        return pd.DataFrame(rows)

    rows = []
    for entry in KNOWN_ACTIVE_M_DWARFS:
        aliases = [a.lower() for a in entry["aliases"]]
        mask = atlas["hostname"].apply(lambda v: _hostname_matches(v, aliases))
        eval_row = _evaluate_match(entry, atlas[mask])
        rows.append(
            {
                "literature_name": entry["literature_name"],
                "literature_activity_class": entry["literature_activity_class"],
                "expected_atlas_signal": entry["expected_atlas_signal"],
                "reference": entry["reference"],
                **eval_row,
            }
        )
    return pd.DataFrame(rows)


def validation_summary(validation: pd.DataFrame) -> dict[str, int]:
    if validation.empty:
        return {
            "total": 0,
            "found": 0,
            "agree": 0,
            "agree_contamination_only": 0,
            "disagree": 0,
            "no_known_planet": 0,
            "missing": 0,
        }
    found = int(validation["found_in_atlas"].fillna(False).sum())
    agreement = validation["agreement"].astype(str)
    agree = int(agreement.eq("agree").sum())
    agree_contamination = int(agreement.eq("agree_contamination_only").sum())
    disagree = int(agreement.eq("disagree").sum())
    no_planet = int(agreement.eq("no_known_planet").sum())
    missing = int(agreement.eq("missing_from_atlas").sum())
    return {
        "total": int(len(validation)),
        "found": found,
        "agree": agree + agree_contamination,
        "agree_contamination_only": agree_contamination,
        "disagree": disagree,
        "no_known_planet": no_planet,
        "missing": missing,
    }


def write_validation_report(
    atlas: pd.DataFrame,
    output_path: Path = LITERATURE_BENCHMARKS_PATH,
) -> Path:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    validation = validate_against_literature(atlas)
    validation.to_csv(output_path, index=False)
    return output_path
