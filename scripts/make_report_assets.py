from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from mdwarf_biosignature_atlas.reporting import write_report_assets


def main() -> None:
    for path in write_report_assets():
        print(f"Wrote {path}")


if __name__ == "__main__":
    main()
