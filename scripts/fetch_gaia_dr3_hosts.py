from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from mdwarf_biosignature_atlas.gaia import GAIA_HOSTS_PATH, build_gaia_host_table
from mdwarf_biosignature_atlas.provenance import record_dataset
from mdwarf_biosignature_atlas.targets import TARGETS_PATH, load_targets


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Fetch Gaia DR3 host-star diagnostics by source_id.")
    parser.add_argument("--targets", type=Path, default=TARGETS_PATH)
    parser.add_argument("--output", type=Path, default=GAIA_HOSTS_PATH)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    targets = load_targets(args.targets)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    gaia = build_gaia_host_table(targets)
    gaia.to_csv(args.output, index=False)
    matched = gaia["source_id"].notna().sum()
    record_dataset(
        "gaia_dr3",
        args.output,
        row_count=len(gaia),
        extra={"matched_sources": int(matched)},
    )
    print(f"Wrote {len(gaia):,} host rows to {args.output} ({matched:,} Gaia matches)")


if __name__ == "__main__":
    main()
