from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from mdwarf_biosignature_atlas.galex import (
    GALEX_MATCHES_PATH,
    build_unique_host_table,
    fetch_galex_matches,
)
from mdwarf_biosignature_atlas.gaia import GAIA_HOSTS_PATH
from mdwarf_biosignature_atlas.provenance import record_dataset
from mdwarf_biosignature_atlas.targets import TARGETS_PATH, load_targets


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Cross-match host stars against the MAST GALEX catalog.")
    parser.add_argument("--targets", type=Path, default=TARGETS_PATH)
    parser.add_argument("--gaia", type=Path, default=GAIA_HOSTS_PATH)
    parser.add_argument("--output", type=Path, default=GALEX_MATCHES_PATH)
    parser.add_argument("--limit", type=int, default=None, help="Only query this many new hosts.")
    parser.add_argument("--radius-arcsec", type=float, default=10.0)
    parser.add_argument("--query-epoch", type=float, default=2010.0)
    parser.add_argument("--refresh", action="store_true", help="Ignore existing output and re-query hosts.")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    targets = load_targets(args.targets)
    gaia = (
        pd.read_csv(args.gaia, dtype={"source_id": "string", "gaia_source_id": "string"})
        if args.gaia.exists()
        else pd.DataFrame()
    )
    hosts = build_unique_host_table(targets, gaia=gaia, galex_query_epoch=args.query_epoch)
    existing = (
        pd.read_csv(args.output, dtype={"gaia_source_id": "string"})
        if args.output.exists() and not args.refresh
        else pd.DataFrame()
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    matches = fetch_galex_matches(
        hosts,
        existing=existing,
        limit=args.limit,
        radius_arcsec=args.radius_arcsec,
    )
    matches.to_csv(args.output, index=False)
    queried = matches["host_key"].nunique()
    detections = matches["galex_match_count"].gt(0).sum()
    record_dataset(
        "galex_mast",
        args.output,
        row_count=int(queried),
        extra={
            "search_radius_arcsec": float(args.radius_arcsec),
            "query_epoch": float(args.query_epoch),
            "hosts_with_matches": int(detections),
        },
    )
    print(f"Wrote {queried:,} queried hosts to {args.output} ({detections:,} with GALEX matches)")


if __name__ == "__main__":
    main()
