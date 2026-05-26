from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from mdwarf_biosignature_atlas.galex import GALEX_MATCHES_PATH
from mdwarf_biosignature_atlas.gaia import GAIA_HOSTS_PATH, GAIA_NEIGHBORS_PATH
from mdwarf_biosignature_atlas.provenance import record_local_dataset
from mdwarf_biosignature_atlas.targets import TARGETS_PATH, TARGET_QUERY
from mdwarf_biosignature_atlas.tess import TESS_ACTIVITY_PATH


def _read_csv(path: Path, **kwargs) -> pd.DataFrame:
    if not path.exists():
        return pd.DataFrame()
    return pd.read_csv(path, **kwargs)


def _record_targets() -> Path | None:
    targets = _read_csv(TARGETS_PATH, dtype={"gaia_source_id": "string"})
    if targets.empty:
        return None
    record_local_dataset(
        "nasa_exoplanet_archive",
        TARGETS_PATH,
        row_count=len(targets),
        extra={
            "adql_query": TARGET_QUERY.strip(),
            "unique_hosts": int(targets["hostname"].nunique()) if "hostname" in targets else None,
        },
    )
    return TARGETS_PATH


def _record_gaia_hosts() -> Path | None:
    gaia = _read_csv(GAIA_HOSTS_PATH, dtype={"source_id": "string", "gaia_source_id": "string"})
    if gaia.empty:
        return None
    matched = gaia["source_id"].notna().sum() if "source_id" in gaia else 0
    record_local_dataset(
        "gaia_dr3",
        GAIA_HOSTS_PATH,
        row_count=len(gaia),
        extra={"matched_sources": int(matched)},
    )
    return GAIA_HOSTS_PATH


def _record_galex() -> Path | None:
    galex = _read_csv(GALEX_MATCHES_PATH, dtype={"gaia_source_id": "string"})
    if galex.empty:
        return None
    host_count = galex["host_key"].nunique() if "host_key" in galex else len(galex)
    detections = galex["galex_match_count"].gt(0).sum() if "galex_match_count" in galex else 0
    record_local_dataset(
        "galex_mast",
        GALEX_MATCHES_PATH,
        row_count=int(host_count),
        extra={
            "search_radius_arcsec": 10.0,
            "query_epoch": 2010.0,
            "hosts_with_matches": int(detections),
        },
    )
    return GALEX_MATCHES_PATH


def _record_tess() -> Path | None:
    tess = _read_csv(TESS_ACTIVITY_PATH, dtype={"gaia_source_id": "string"})
    if tess.empty:
        return None
    ok = tess["tess_activity_status"].astype(str).eq("ok").sum()
    flare_hosts = pd.to_numeric(
        tess.get("tess_flare_candidate_count", pd.Series(0, index=tess.index)),
        errors="coerce",
    ).fillna(0).gt(0).sum()
    record_local_dataset(
        "tess_mast",
        TESS_ACTIVITY_PATH,
        row_count=len(tess),
        extra={
            "max_products_per_host": 3,
            "min_planet_followup_score": 0,
            "hosts_with_usable_lc": int(ok),
            "hosts_with_flare_candidates": int(flare_hosts),
        },
    )
    return TESS_ACTIVITY_PATH


def _record_gaia_neighbors() -> Path | None:
    neighbors = _read_csv(GAIA_NEIGHBORS_PATH, dtype={"source_id": "string", "gaia_source_id": "string"})
    if neighbors.empty:
        return None
    host_count = neighbors["host_key"].nunique() if "host_key" in neighbors else None
    record_local_dataset(
        "gaia_dr3_neighbors",
        GAIA_NEIGHBORS_PATH,
        row_count=len(neighbors),
        extra={
            "queried_hosts": int(host_count) if host_count is not None else None,
            "search_radius_arcsec": 30.0,
            "g_mag_limit": 21.0,
        },
    )
    return GAIA_NEIGHBORS_PATH


def main() -> None:
    recorders = [
        _record_targets,
        _record_gaia_hosts,
        _record_galex,
        _record_tess,
        _record_gaia_neighbors,
    ]
    outputs = [path for recorder in recorders if (path := recorder()) is not None]
    for path in outputs:
        print(f"Recorded local provenance for {path}")


if __name__ == "__main__":
    main()
