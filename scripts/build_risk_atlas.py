from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from mdwarf_biosignature_atlas.scoring import RISK_ATLAS_PATH, build_from_default_paths


def main() -> None:
    RISK_ATLAS_PATH.parent.mkdir(parents=True, exist_ok=True)
    atlas = build_from_default_paths()
    atlas.to_csv(RISK_ATLAS_PATH, index=False)
    print(f"Wrote {len(atlas):,} planet rows to {RISK_ATLAS_PATH}")
    print(atlas["atlas_class"].value_counts().to_string())


if __name__ == "__main__":
    main()
