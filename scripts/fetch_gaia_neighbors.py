from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from mdwarf_biosignature_atlas.gaia import (
    GAIA_HOSTS_PATH,
    GAIA_NEIGHBORS_PATH,
    fetch_gaia_neighbors,
)
from mdwarf_biosignature_atlas.provenance import record_dataset
from mdwarf_biosignature_atlas.scoring import RISK_ATLAS_PATH


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Fetch Gaia DR3 neighbors around high-risk hosts.")
    parser.add_argument("--atlas", type=Path, default=RISK_ATLAS_PATH)
    parser.add_argument("--gaia-hosts", type=Path, default=GAIA_HOSTS_PATH)
    parser.add_argument("--output", type=Path, default=GAIA_NEIGHBORS_PATH)
    parser.add_argument("--radius-arcsec", type=float, default=30.0)
    parser.add_argument("--mag-limit", type=float, default=21.0)
    parser.add_argument("--class-name", default="high_value_high_false_positive_risk")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    atlas = pd.read_csv(args.atlas, dtype={"gaia_source_id": "string"})
    gaia_hosts = pd.read_csv(
        args.gaia_hosts,
        dtype={"source_id": "string", "gaia_source_id": "string"},
    )
    high_hosts = atlas.loc[atlas["atlas_class"].eq(args.class_name), ["host_key"]].drop_duplicates()
    hosts = high_hosts.merge(gaia_hosts, on="host_key", how="left")
    hosts = hosts.dropna(subset=["gaia_source_id", "ra", "dec"])

    args.output.parent.mkdir(parents=True, exist_ok=True)
    neighbors = fetch_gaia_neighbors(
        hosts,
        radius_arcsec=args.radius_arcsec,
        mag_limit=args.mag_limit,
    )
    neighbors.to_csv(args.output, index=False)
    host_count = hosts["host_key"].nunique()
    neighbor_count = len(neighbors)
    record_dataset(
        "gaia_dr3_neighbors",
        args.output,
        row_count=neighbor_count,
        extra={
            "queried_hosts": int(host_count),
            "search_radius_arcsec": float(args.radius_arcsec),
            "g_mag_limit": float(args.mag_limit),
            "class_name": args.class_name,
        },
    )
    print(f"Wrote {neighbor_count:,} Gaia neighbors around {host_count:,} hosts to {args.output}")


if __name__ == "__main__":
    main()
