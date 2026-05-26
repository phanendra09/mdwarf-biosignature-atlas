from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from mdwarf_biosignature_atlas.bootstrap import (
    BOOTSTRAP_BOUNDARY_PATH,
    BOOTSTRAP_PATH,
    write_bootstrap_report,
)
from mdwarf_biosignature_atlas.galex import GALEX_MATCHES_PATH
from mdwarf_biosignature_atlas.gaia import GAIA_HOSTS_PATH
from mdwarf_biosignature_atlas.targets import TARGETS_PATH, load_targets
from mdwarf_biosignature_atlas.tess import TESS_ACTIVITY_PATH


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run Monte Carlo classification-stability checks for the atlas.",
    )
    parser.add_argument("--targets", type=Path, default=TARGETS_PATH)
    parser.add_argument("--gaia", type=Path, default=GAIA_HOSTS_PATH)
    parser.add_argument("--galex", type=Path, default=GALEX_MATCHES_PATH)
    parser.add_argument("--tess", type=Path, default=TESS_ACTIVITY_PATH)
    parser.add_argument("--output", type=Path, default=BOOTSTRAP_PATH)
    parser.add_argument("--draws", type=int, default=200)
    parser.add_argument("--seed", type=int, default=42)
    return parser.parse_args()


def _optional_csv(path: Path, dtype: dict[str, str] | None = None) -> pd.DataFrame:
    if not path.exists():
        return pd.DataFrame()
    return pd.read_csv(path, dtype=dtype)


def main() -> None:
    args = parse_args()
    targets = load_targets(args.targets)
    gaia = _optional_csv(args.gaia, dtype={"source_id": "string", "gaia_source_id": "string"})
    galex = _optional_csv(args.galex, dtype={"gaia_source_id": "string"})
    tess = _optional_csv(args.tess, dtype={"gaia_source_id": "string"})
    output = write_bootstrap_report(
        targets,
        gaia=gaia,
        galex=galex,
        tess=tess,
        n_draws=args.draws,
        seed=args.seed,
        output_path=args.output,
    )
    result = pd.read_csv(output)
    boundary_cases = result[result["boundary_flag"].fillna(False)].copy()
    BOOTSTRAP_BOUNDARY_PATH.parent.mkdir(parents=True, exist_ok=True)
    boundary_cases.to_csv(BOOTSTRAP_BOUNDARY_PATH, index=False)
    boundary_count = int(result["boundary_flag"].fillna(False).sum())
    median_confidence = pd.to_numeric(result["class_confidence"], errors="coerce").median()
    print(f"Wrote {len(result):,} rows to {output}")
    print(f"Wrote {len(boundary_cases):,} boundary rows to {BOOTSTRAP_BOUNDARY_PATH}")
    print(f"Boundary-flagged rows: {boundary_count:,}")
    print(f"Median class confidence: {median_confidence:.3f}")


if __name__ == "__main__":
    main()
