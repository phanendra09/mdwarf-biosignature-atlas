# M-Dwarf Biosignature False-Positive Atlas

An archive-driven astrobiology pipeline for screening nearby M-dwarf planet
systems where stellar activity, ultraviolet irradiation, or unresolved stellar
contamination may complicate atmospheric biosignature interpretation.

The project is designed as a reproducible triage atlas. It does not claim
biosignature detections or confirmed false positives; it identifies systems
where follow-up interpretation should explicitly account for stellar UV
emission, TESS activity indicators, and Gaia contamination diagnostics.

## Scientific Motivation

M dwarfs dominate the nearby small-planet sample, but their stellar environments
are often difficult for atmospheric interpretation. UV emission and flaring can
alter O2/O3 chemistry, while unresolved companions or nearby sources can bias
photometry, spectroscopy, and host-star parameters.

This repository combines public archive products into a target-level screening
table for questions such as:

- Which rocky or temperate M-dwarf planets are high-priority but require extra
  activity or contamination checks?
- Which apparently attractive atmospheric targets are quiet in TESS but
  contaminated in Gaia?
- Which high-risk classifications are stable to measurement uncertainty and
  threshold perturbations?

## Data Sources

The pipeline uses public archive tables and local derived products:

- NASA Exoplanet Archive `pscomppars` for planet and host-star parameters.
- Gaia DR3 for astrometric quality, multiplicity flags, and local neighbor
  context.
- GALEX/MAST for UV detections and UV-at-orbit proxy estimates.
- TESS/MAST for light-curve variability and positive-outlier diagnostics.

The archive products are fetched by scripts in `scripts/`. Large raw files and
derived CSV products are ignored by Git; the repository keeps the code,
documentation, workflow, and small provenance metadata needed to regenerate
them.

## What The Pipeline Produces

Main derived products include:

- `mdwarf_biosignature_risk_atlas.csv`: planet-level atlas with follow-up score,
  physical activity risk, observational contamination score, and final class.
- `shortlists/*.csv`: target lists for cleaner high-value systems, high-risk
  systems, contaminated targets, and TESS activity candidates.
- `high_value_high_risk_vetting.csv`: context table for the primary caution-case
  sample.
- `rule_based_vetting_recommendations.csv`: controlled screening suggestions for
  UV, TESS, Gaia, and literature checks.
- `bootstrap_classification_stability.csv`: Monte Carlo classification
  confidence under measurement-error perturbations.
- `bootstrap_boundary_cases.csv`: classification-edge rows that should be
  treated as supporting-table cases.
- `docs/results_summary.md` and `docs/publication_readiness.md`: regenerated
  text summaries of the current atlas state.
- `figures/*.png`: diagnostic plots for class counts, planet risk, UV/TESS
  activity, sample completeness, literature validation, and context checks.

## Method Summary

The atlas keeps three ideas separate:

1. **Planet follow-up value**: small, temperate, transiting planets receive
   higher priority.
2. **Physical stellar risk**: GALEX UV detections, UV-at-orbit proxies, and TESS
   activity indicators contribute to physical activity risk.
3. **Observational contamination**: Gaia RUWE, non-single-star flags,
   duplicated-source flags, catalog multiplicity, and neighbor context are
   reported separately from physical activity.

This separation matters because a quiet but blended system should not be treated
as an active-star false-positive case.

Detailed scoring rules are documented in `docs/methodology.md` and
`docs/scoring_justification.md`.

## Quick Start

```powershell
cd D:\mdwarf-biosignature-atlas
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -e .[dev]
python scripts\fetch_exoplanet_targets.py
python scripts\fetch_gaia_dr3_hosts.py
python scripts\fetch_galex_uv_hosts.py
python scripts\fetch_tess_activity.py --limit 25 --min-planet-followup-score 4
python scripts\fetch_tess_activity.py --limit 25 --min-planet-followup-score 4 --retry-errors
python scripts\fetch_gaia_neighbors.py
python scripts\refresh_local_provenance.py
python scripts\build_risk_atlas.py
python scripts\export_shortlists.py
python scripts\run_threshold_sensitivity.py
python scripts\run_bootstrap_stability.py
python scripts\make_report_assets.py
```

For a longer stability run:

```powershell
python scripts\run_bootstrap_stability.py --draws 1000
python scripts\make_report_assets.py
```

To finalize the controlled vetting table from the rule-based screening output:

```powershell
python scripts\finalize_vetting.py --force
python scripts\make_report_assets.py
```

## Repository Layout

```text
src/mdwarf_biosignature_atlas/   Core package
scripts/                        Fetch, build, validation, and reporting scripts
tests/                          Unit and integration tests
docs/                           Method notes, vetting protocol, generated summaries
figures/                        Regenerated diagnostic figures
data/                           Ignored raw and processed archive products
.github/workflows/test.yml       Continuous integration workflow
```

## Reproducibility Notes

- `data/raw/`, `data/interim/`, and `data/processed/` are ignored except for
  `.gitkeep` placeholders.
- `data/provenance.json` records archive queries, row counts, timestamps, and
  local provenance status.
- TESS light curves can be large; keep them outside Git unless a separate data
  release is prepared.
- The figures and Markdown summaries are reproducible from the scripts and
  current local data products.

## Quality Checks

```powershell
python -m ruff check .
python -m pytest -q
```

The GitHub Actions workflow runs linting and tests on Python 3.10 through 3.13.

## Important Caveats

- The atlas is a screening product, not a physical atmosphere model.
- GALEX detections are UV photometry, not flare detections.
- TESS positive-outlier groups require diagnostic inspection before being
  described as stellar flares.
- Boundary-flagged bootstrap cases should be interpreted as classification-edge
  systems and kept distinct from the primary caution sample.

## License

This project is released under the MIT License. See `LICENSE`.
