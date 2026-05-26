from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from mdwarf_biosignature_atlas.scoring import RISK_ATLAS_PATH
from mdwarf_biosignature_atlas.sensitivity import (
    SENSITIVITY_PATH,
    run_sensitivity_analysis,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Vary atlas thresholds and report stability of the high-value/high-risk sample.",
    )
    parser.add_argument("--atlas", type=Path, default=RISK_ATLAS_PATH)
    parser.add_argument("--output", type=Path, default=SENSITIVITY_PATH)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    atlas = pd.read_csv(args.atlas)
    table = run_sensitivity_analysis(atlas)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.output, index=False)
    print(f"Wrote {len(table):,} threshold variants to {args.output}")
    summary_cols = [
        "label",
        "high_value_high_risk_hosts",
        "host_jaccard_with_baseline",
    ]
    print(table[summary_cols].to_string(index=False))


if __name__ == "__main__":
    main()
