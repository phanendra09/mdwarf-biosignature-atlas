# M-Dwarf Biosignature False-Positive Atlas

[![tests](https://github.com/phanendra09/mdwarf-biosignature-atlas/actions/workflows/test.yml/badge.svg)](https://github.com/phanendra09/mdwarf-biosignature-atlas/actions/workflows/test.yml)
![Python](https://img.shields.io/badge/python-3.10--3.13-3776AB)
[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)

A reproducible astrobiology pipeline for screening nearby M-dwarf planet systems
where stellar activity, ultraviolet irradiation, or unresolved stellar
contamination may complicate atmospheric biosignature interpretation.

This repository builds a triage atlas from public archives. It does not claim
biosignature detections or confirmed false positives. Its purpose is to identify
systems where atmospheric follow-up should explicitly account for stellar UV
emission, TESS activity indicators, and Gaia contamination diagnostics.

<p align="center">
  <img src="figures/planet_risk_scatter.png" alt="Planet radius and equilibrium temperature colored by false-positive risk" width="48%">
  <img src="figures/uv_tess_activity_scatter.png" alt="GALEX UV risk versus TESS activity risk" width="48%">
</p>

## Current Snapshot

| Quantity | Current value |
| --- | ---: |
| Planet rows | 644 |
| Unique host systems | 457 |
| High-value / high-physical-risk rows | 6 |
| Physical activity alert rows | 30 |
| Observational contamination alert rows | 68 |
| Literature validation disagreements | 0 |
| Bootstrap boundary rows | 25 |
| Primary caution-sample boundary rows | 0 |

The primary caution sample is stable under the current 200-draw bootstrap run.
The 25 boundary rows are kept as classification-edge cases for supporting
analysis.

## Scientific Motivation

M dwarfs dominate the nearby small-planet sample, but their stellar
environments are challenging for atmospheric interpretation. UV emission and
flaring can alter O2/O3 chemistry, while unresolved companions or nearby
sources can bias photometry, spectroscopy, and host-star parameters.

This project asks three practical questions:

| Question | Why it matters |
| --- | --- |
| Which rocky or temperate M-dwarf planets are high-value but need activity checks? | Helps prioritize cautious atmospheric follow-up. |
| Which targets look quiet but have Gaia contamination risk? | Keeps physical stellar activity separate from observational blending. |
| Which classifications move under uncertainty? | Identifies boundary cases before they enter a paper sample. |

## Data Sources

| Archive | Role in the atlas |
| --- | --- |
| NASA Exoplanet Archive `pscomppars` | Planet and host-star parameters for cool-star systems. |
| Gaia DR3 | Distances, astrometric quality, multiplicity flags, and neighbor context. |
| GALEX / MAST | NUV/FUV detections and UV-at-orbit proxy estimates. |
| TESS / MAST | Light-curve variability and positive-outlier diagnostics. |

Large raw products and derived CSV tables are ignored by Git. The scripts and
`data/provenance.json` provide the archive queries, timestamps, and row counts
needed to rebuild the local products.

## Method Overview

The atlas keeps three concepts separate:

| Component | Main inputs | Output |
| --- | --- | --- |
| Planet follow-up value | Radius, equilibrium temperature, transit flag | `planet_followup_score` |
| Physical stellar risk | GALEX UV detections, UV-at-orbit proxy, TESS activity score | `physical_activity_risk_score` |
| Observational contamination | Gaia RUWE, NSS, duplicated source flag, catalog multiplicity, neighbor context | `observational_contamination_score` |

This separation prevents a quiet but blended system from being treated as an
active-star false-positive case. The scoring rules are described in
[`docs/methodology.md`](docs/methodology.md), with supporting references in
[`docs/scoring_justification.md`](docs/scoring_justification.md).

```mermaid
flowchart LR
    A[NASA Exoplanet Archive] --> E[Risk atlas]
    B[Gaia DR3] --> E
    C[GALEX / MAST] --> E
    D[TESS / MAST] --> E
    E --> F[Shortlists]
    E --> G[Vetting tables]
    E --> H[Validation reports]
    E --> I[Figures]
```

## Figure Gallery

| Planet risk map | UV and TESS activity |
| --- | --- |
| ![Planet risk scatter](figures/planet_risk_scatter.png) | ![UV and TESS activity scatter](figures/uv_tess_activity_scatter.png) |

| UV-at-orbit proxy | Literature validation |
| --- | --- |
| ![UV orbit flux scatter](figures/uv_orbit_flux_scatter.png) | ![Literature validation](figures/literature_validation.png) |

| Sample completeness | GALEX/Gaia context example |
| --- | --- |
| ![Sample completeness](figures/sample_completeness.png) | ![GALEX context for YZ Cet](figures/galex_context/yz_cet_galex_context.png) |

## Main Outputs

| Path | Description |
| --- | --- |
| `data/processed/mdwarf_biosignature_risk_atlas.csv` | Planet-level atlas with follow-up score, activity risk, contamination score, and class. |
| `data/processed/shortlists/*.csv` | Target lists for clean high-value systems, high-risk systems, contaminated targets, and TESS activity candidates. |
| `data/processed/vetting/high_value_high_risk_vetting.csv` | Context table for the primary caution-case sample. |
| `data/processed/vetting/rule_based_vetting_recommendations.csv` | Controlled screening suggestions for UV, TESS, Gaia, and literature checks. |
| `data/processed/bootstrap_classification_stability.csv` | Monte Carlo classification confidence under measurement-error perturbations. |
| `data/processed/bootstrap_boundary_cases.csv` | Classification-edge rows for supporting analysis. |
| `docs/results_summary.md` | Current counts, sample completeness, validation table, and provenance summary. |
| `docs/publication_readiness.md` | Status of vetting, literature validation, threshold sensitivity, bootstrap stability, and provenance checks. |

## Quick Start

```bash
git clone https://github.com/phanendra09/mdwarf-biosignature-atlas.git
cd mdwarf-biosignature-atlas
python -m venv .venv
python -m pip install -e ".[dev]"
```

On Windows PowerShell, activate the environment with:

```powershell
.\.venv\Scripts\Activate.ps1
```

Run the full pipeline:

```bash
python scripts/fetch_exoplanet_targets.py
python scripts/fetch_gaia_dr3_hosts.py
python scripts/fetch_galex_uv_hosts.py
python scripts/fetch_tess_activity.py --limit 25 --min-planet-followup-score 4
python scripts/fetch_tess_activity.py --limit 25 --min-planet-followup-score 4 --retry-errors
python scripts/fetch_gaia_neighbors.py
python scripts/refresh_local_provenance.py
python scripts/build_risk_atlas.py
python scripts/export_shortlists.py
python scripts/run_threshold_sensitivity.py
python scripts/run_bootstrap_stability.py
python scripts/make_report_assets.py
```

For a longer classification-stability run:

```bash
python scripts/run_bootstrap_stability.py --draws 1000
python scripts/make_report_assets.py
```

To close the controlled vetting table from the rule-based screening output:

```bash
python scripts/finalize_vetting.py --force
python scripts/make_report_assets.py
```

## Repository Layout

| Directory | Contents |
| --- | --- |
| `src/mdwarf_biosignature_atlas/` | Core package: scoring, UV metrics, Gaia/GALEX/TESS handling, validation, reporting. |
| `scripts/` | Command-line entry points for fetching, building, validation, and reports. |
| `tests/` | Unit and integration tests. |
| `docs/` | Method notes, scoring justification, vetting protocol, and current status summaries. |
| `figures/` | Diagnostic plots that can be rebuilt from the local data products. |
| `data/` | Local raw and processed archive products; ignored except for placeholders and provenance. |

## Reproducibility Notes

- `data/raw/`, `data/interim/`, and `data/processed/` are ignored except for
  `.gitkeep` placeholders.
- `data/provenance.json` records archive queries, row counts, timestamps, and
  local provenance status.
- TESS light curves can be large; keep them outside Git unless a separate data
  release is prepared.
- Figures and Markdown summaries can be rebuilt with
  `python scripts/make_report_assets.py` after the local data products exist.

## Quality Checks

```bash
python -m ruff check .
python -m pytest -q
```

The GitHub Actions workflow runs linting and tests on Python 3.10 through 3.13.

## Caveats

- The atlas is a screening product, not a physical atmosphere model.
- GALEX detections are UV photometry, not flare detections.
- TESS positive-outlier groups require diagnostic inspection before being
  described as stellar flares.
- Boundary-flagged bootstrap cases should be interpreted as classification-edge
  systems and kept distinct from the primary caution sample.

## License

This project is released under the [MIT License](LICENSE).
