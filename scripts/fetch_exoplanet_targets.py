from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from mdwarf_biosignature_atlas.provenance import record_dataset
from mdwarf_biosignature_atlas.targets import TARGETS_PATH, TARGET_QUERY, fetch_target_table


def main() -> None:
    TARGETS_PATH.parent.mkdir(parents=True, exist_ok=True)
    df = fetch_target_table()
    df.to_csv(TARGETS_PATH, index=False)
    record_dataset(
        "nasa_exoplanet_archive",
        TARGETS_PATH,
        row_count=len(df),
        extra={"adql_query": TARGET_QUERY.strip()},
    )
    print(f"Wrote {len(df):,} rows to {TARGETS_PATH}")


if __name__ == "__main__":
    main()
