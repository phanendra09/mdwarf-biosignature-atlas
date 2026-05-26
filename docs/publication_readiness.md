# Publication Readiness

Derived from the current atlas outputs. Rule-based screening recommendations are listed separately from finalized vetting decisions.

## Backend Status

- Planet rows: 644
- Unique host systems: 457
- High-value/high-physical-risk rows: 6
- Physical activity alert rows: 30
- Observational contamination alert rows: 68

## Final Vetting Gate

- Vetting rows: 6
- Rows still pending final vetting: 0
- Vetter identifiers: rule_based_screening_v1
- Vetting status: closed. Finalized decisions are documented with identifiers and timestamps.

## Rule-Based Screening

- retain_with_caveat: 5
- retain_primary_sample: 1

| Planet | Host | Suggested Decision | Confidence | Notes |
| --- | --- | --- | --- | --- |
| YZ Cet d | YZ Cet | retain_primary_sample | high | GALEX match is within 5 arcsec and the local Gaia context is sparse (4.88 arcsec). Screening checks support retaining this primary caution case. |
| Proxima Cen b | Proxima Cen | retain_with_caveat | medium | GALEX match is plausible but needs image-level confirmation (5.55 arcsec). UV association requires manual image confirmation |
| Proxima Cen d | Proxima Cen | retain_with_caveat | medium | GALEX match is plausible but needs image-level confirmation (5.55 arcsec). UV association requires manual image confirmation |
| Kepler-1649 b | Kepler-1649 | retain_with_caveat | medium | GALEX match is plausible but needs image-level confirmation (6.14 arcsec). UV association requires manual image confirmation |
| Kepler-1649 c | Kepler-1649 | retain_with_caveat | medium | GALEX match is plausible but needs image-level confirmation (6.14 arcsec). UV association requires manual image confirmation |
| Ross 128 b | Ross 128 | retain_with_caveat | medium | GALEX match is close to the propagated query center (1.81 arcsec). UV proxy conflicts with quiet-star literature expectation |

## Literature Validation Gate

- Benchmarks evaluated: 18
- Found in atlas: 14
- Agreement (activity): 14
- Disagreements: 0
- No known planet (expected missing): 4
- **All planet-hosting benchmarks agree with literature expectations.**
- Note: some active-star controls have no known planets and are not expected in a planet-host atlas.

## Threshold Sensitivity Gate

- Minimum host Jaccard overlap: 0.600
- Median host Jaccard overlap: 1.000
- Stability passes (median >= 0.70): **yes**

## Classification Stability Gate

- Bootstrap rows: 644
- Monte Carlo draws: 200
- Median class confidence: 1.000
- Boundary-flagged rows: 25
- Primary caution-sample boundary-flagged rows: 0
- Median uncertainty coverage: 0.833
- Rows with no perturbable uncertainties: 0
- Caveat: boundary-flagged rows are classification-edge cases and belong in a supporting table.

## Provenance Gate

- Recorded datasets: gaia_dr3, gaia_dr3_neighbors, galex_mast, nasa_exoplanet_archive, tess_mast
- Required provenance entries are present.

## Status

**Cleared with classification-boundary caveats.** The primary caution sample has no boundary-flagged rows; edge cases remain in the supporting table.
