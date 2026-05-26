"""Finalize vetting decisions from rule-based screening recommendations."""

from __future__ import annotations

import sys
import argparse
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from mdwarf_biosignature_atlas.vetting import (
    FINALIZED_VETTING_PATH,
    RULE_BASED_VETTING_RECOMMENDATIONS_PATH,
    finalize_vetting_from_recommendations,
)

MANUAL_VETTING_TEMPLATE_PATH = Path("data/processed/vetting/manual_vetting_template.csv")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Apply rule-based screening recommendations to the pending vetting template.",
    )
    parser.add_argument("--force", action="store_true", help="Overwrite an existing finalized table.")
    parser.add_argument("--vetter-name", default="rule_based_screening_v1")
    parser.add_argument("--review-source", default="rule_based_screening")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if not MANUAL_VETTING_TEMPLATE_PATH.exists():
        print(f"Error: {MANUAL_VETTING_TEMPLATE_PATH} not found. Run make_report_assets.py first.")
        sys.exit(1)

    if not RULE_BASED_VETTING_RECOMMENDATIONS_PATH.exists():
        print(
            f"Error: {RULE_BASED_VETTING_RECOMMENDATIONS_PATH} not found. "
            "Run make_report_assets.py first."
        )
        sys.exit(1)

    template = pd.read_csv(MANUAL_VETTING_TEMPLATE_PATH)
    recommendations = pd.read_csv(RULE_BASED_VETTING_RECOMMENDATIONS_PATH)

    if FINALIZED_VETTING_PATH.exists() and not args.force:
        print(
            f"Error: {FINALIZED_VETTING_PATH} already exists. "
            "Use --force only when you intentionally want to replace finalized decisions."
        )
        sys.exit(1)

    finalized = finalize_vetting_from_recommendations(
        template,
        recommendations,
        vetter_name=args.vetter_name,
        review_source=args.review_source,
    )

    FINALIZED_VETTING_PATH.parent.mkdir(parents=True, exist_ok=True)
    finalized.to_csv(FINALIZED_VETTING_PATH, index=False)

    # Summary
    total = len(finalized)
    complete = int(finalized["manual_vetting_status"].eq("complete").sum())
    decisions = finalized["final_sample_decision"].value_counts()

    print(f"Wrote {total} rows to {FINALIZED_VETTING_PATH}")
    print(f"Completed: {complete}/{total}")
    print("\nFinal sample decisions:")
    for decision, count in decisions.items():
        print(f"  {decision}: {count}")


if __name__ == "__main__":
    main()
