from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from mdwarf_biosignature_atlas.provenance import record_dataset
from mdwarf_biosignature_atlas.targets import TARGETS_PATH, load_targets
from mdwarf_biosignature_atlas.tess import (
    TESS_ACTIVITY_PATH,
    TESS_LIGHTCURVE_DIR,
    build_tess_host_table,
    fetch_tess_activity,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Fetch TESS light-curve activity metrics for host stars.")
    parser.add_argument("--targets", type=Path, default=TARGETS_PATH)
    parser.add_argument("--output", type=Path, default=TESS_ACTIVITY_PATH)
    parser.add_argument("--download-dir", type=Path, default=TESS_LIGHTCURVE_DIR)
    parser.add_argument("--limit", type=int, default=25, help="Only query this many new hosts.")
    parser.add_argument("--max-products-per-host", type=int, default=3)
    parser.add_argument("--min-planet-followup-score", type=int, default=0)
    parser.add_argument("--retry-errors", action="store_true")
    parser.add_argument("--refresh", action="store_true", help="Ignore existing output and re-query hosts.")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    targets = load_targets(args.targets)
    hosts = build_tess_host_table(
        targets,
        min_planet_followup_score=args.min_planet_followup_score,
    )
    existing = (
        pd.read_csv(args.output, dtype={"gaia_source_id": "string"})
        if args.output.exists() and not args.refresh
        else pd.DataFrame()
    )
    if args.retry_errors and not existing.empty and "tess_activity_status" in existing:
        existing = existing[
            ~existing["tess_activity_status"].astype(str).str.startswith("error:")
        ].copy()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    activity = fetch_tess_activity(
        hosts,
        existing=existing,
        limit=args.limit,
        max_products=args.max_products_per_host,
        download_dir=args.download_dir,
        checkpoint_path=args.output,
    )
    activity.to_csv(args.output, index=False)
    ok = activity["tess_activity_status"].astype(str).eq("ok").sum()
    flare_hosts = activity["tess_flare_candidate_count"].fillna(0).astype(int).gt(0).sum()
    record_dataset(
        "tess_mast",
        args.output,
        row_count=len(activity),
        extra={
            "max_products_per_host": int(args.max_products_per_host),
            "min_planet_followup_score": int(args.min_planet_followup_score),
            "hosts_with_usable_lc": int(ok),
            "hosts_with_flare_candidates": int(flare_hosts),
        },
    )
    print(f"Wrote {len(activity):,} queried hosts to {args.output} ({ok:,} with usable LC metrics)")
    print(f"Hosts with flare candidates: {flare_hosts:,}")


if __name__ == "__main__":
    main()
