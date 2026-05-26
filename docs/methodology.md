# First-Pass Methodology

This project builds a triage atlas for M-dwarf planet systems where stellar UV activity or unresolved stellar contamination could make atmospheric biosignature interpretation risky.

## Current Inputs

- NASA Exoplanet Archive `pscomppars`: planet and host-star parameters for systems with `st_teff <= 4000 K`.
- Gaia DR3 `gaia_source`: astrometric quality and multiplicity diagnostics by `gaia_dr3_id`.
- MAST GALEX catalog: nearest UV source within 10 arcsec of each host position, queried at a proper-motion-corrected coordinate when Gaia proper motions are available.
- MAST TESS light curves: robust variability and positive-outlier metrics for prioritized hosts.
- Gaia DR3 neighbor queries: 30 arcsec context around the high-value/high-risk host sample for blend and contamination vetting.

## Current Scores

`planet_followup_score` prioritizes planets that are small, temperate, and transiting:

- `+2` for `0.5 <= pl_rade <= 1.8`
- `+2` for `175 <= pl_eqt <= 375`
- `+1` for `tran_flag == 1`

Additional target-shape flags are retained for interpretation: `is_rocky_core`
(`0.5 <= pl_rade <= 1.5`), `is_super_earth` (`1.5 < pl_rade <= 1.8`),
`is_strict_hz` (`0.25 <= pl_insol <= 1.11`), and `is_temperate_wide`
(`175 <= pl_eqt <= 375`). These are fixed screening cuts, not a full
stellar-temperature-dependent Kopparapu habitable-zone calculation.

`stellar_uv_risk_score` flags UV conditions that may complicate O2/O3 biosignature interpretation:

- `+2` for GALEX NUV detection
- `+2` for GALEX FUV detection
- `+1` for blue `NUV - K < 10`
- `+1` when the host is very cool (`st_teff <= 3500 K`) and UV is detected

`contamination_risk_score` flags stellar multiplicity and astrometric contamination:

- `+2` for Gaia `ruwe > 1.4`
- `+2` for Gaia `non_single_star > 0`
- `+1` for Gaia `duplicated_source`
- `+1` for Exoplanet Archive `sy_snum > 1`

`stellar_activity_risk_score` currently comes from TESS light-curve metrics:

- Light curves are first high-pass detrended with a Savitzky-Golay filter, using an approximately 1 day window per continuous segment.
- Positive outlier groups must contain at least five consecutive points above the robust threshold to be counted as flare candidates. This stricter default prevents isolated fast-cadence photon-noise or cosmic-ray spikes from being promoted into flare candidates.
- If no vetted flare candidate group is present, the TESS activity score is `0`.
- Given at least one vetted flare candidate, the score adds `+1` for at least one group, `+1` for at least three groups, `+1` for maximum positive excursion above 10000 ppm, and `+1` for 95th-percentile absolute deviation above 5000 ppm.

`biosignature_false_positive_risk_score` is:

```text
stellar_uv_risk_score + stellar_activity_risk_score + contamination_risk_score
```

For interpretation, the atlas also reports:

- `physical_activity_risk_score = stellar_uv_risk_score + stellar_activity_risk_score`
- `observational_contamination_score = contamination_risk_score`
- `physical_activity_alert`, which is true for high physical activity risk or high TESS activity even when the combined atlas class remains moderate.
- `observational_contamination_alert`, which is true for high RUWE, Gaia NSS, duplication, or catalog multiplicity risk.

## Interpretation

The atlas does not claim biosignatures or false positives. It ranks systems where atmospheric follow-up would need extra care because UV-driven photochemistry or unresolved stellar contamination could bias interpretation.

## Visual Vetting Assets

- TESS diagnostic plots show normalized light curves and positive-outlier candidates for high-risk hosts with usable light curves.
- GALEX/Gaia context plots show the host, proper-motion-corrected GALEX query center, 10 arcsec search radius, selected GALEX source, and nearby Gaia DR3 sources.
- `docs/vetting_protocol.md` defines controlled manual-vetting fields for promoting screened candidates into a paper sample.

## Uncertainty Propagation

Per-planet UV exposure proxies carry a Gaussian first-order uncertainty:

```text
sigma_orbit / orbit = sqrt( (sigma_F / F)^2
                          + (2 sigma_d / d)^2
                          + (2 sigma_a / a)^2 )
```

- Flux uncertainties are taken from GALEX `nuv_fluxerr` / `fuv_fluxerr` when available, otherwise derived from `nuv_magerr` / `fuv_magerr` via Pogson's formula `sigma_F / F = ln(10) / 2.5 * sigma_mag`.
- Distance and orbit uncertainties come from `sy_disterr1/2` and `pl_orbsmaxerr1/2` in the Exoplanet Archive (largest absolute value used).
- Missing uncertainty inputs contribute zero to the relative-error sum, so reported uncertainties are lower bounds in those cases.
- Output columns: `galex_nuv_nu_fnu_orbit_err_erg_s_cm2`, `galex_fuv_nu_fnu_orbit_err_erg_s_cm2`, `galex_uv_orbit_total_proxy_err_erg_s_cm2`, `galex_fuv_to_nuv_orbit_proxy_ratio_err`.

The integer risk scores themselves are intentionally unweighted ordinal ranks; the propagated UV-flux uncertainties let downstream papers report flux-table uncertainties without modifying the triage classification.

## Sample Completeness

`data/processed/sample_completeness.csv` and the `Sample Completeness` section of `docs/results_summary.md` quantify:

- planet rows and unique host systems,
- fraction of hosts with Gaia DR3 source IDs, parallax-based distances, and orbit semi-major axes,
- GALEX query coverage and detection fractions in NUV/FUV,
- TESS query coverage, usable-LC fraction, and query-error fraction.

These fractions are needed to bracket completeness in any biosignature target ranking and to flag systematic blind spots (e.g., GALEX sky gaps, missing TESS sectors).

## Literature Benchmarks

`data/processed/literature_validation.csv` cross-checks the atlas against a curated list of well-known active and quiet M dwarfs (Proxima Cen, TRAPPIST-1, AU Mic, GJ 1243, EV Lac, AD Leo, YZ CMi, GJ 1132, LHS 1140, GJ 1214, K2-18). Each benchmark is scored as `agree`, `disagree`, or `missing_from_atlas`:

- `agree` for very-active hosts means the combined UV+TESS risk is at least 2.
- `agree` for moderately-active hosts means the combined UV+TESS risk is at least 1.
- `agree` for low-activity hosts means the total false-positive risk score is at most 2.

This is the validation table cited in the paper as evidence the triage is not biased against established benchmarks.

## Threshold Sensitivity

`scripts/run_threshold_sensitivity.py` re-classifies the atlas under perturbed thresholds (radius, Teq, RUWE, NUV-K, score cuts) and reports the Jaccard overlap of the high-value/high-risk host sample with the baseline. A robust paper sample should have Jaccard >= 0.7 across the tested perturbations. Outputs are written to `data/processed/threshold_sensitivity.csv`.

## Classification Stability (Monte Carlo Bootstrap)

`src/mdwarf_biosignature_atlas/bootstrap.py` perturbs each planet's measured parameters (radius, equilibrium temperature, insolation, orbit, distance, stellar Teff) within their reported asymmetric uncertainties using Gaussian draws and re-runs the classification engine. The default command writes a practical 200-draw diagnostic for development; use `--draws 1000` for the final manuscript run. The output reports a `class_confidence` (fraction of draws matching the baseline class), `n_draws`, and a `boundary_flag` for planets near decision boundaries.

This complements the threshold-sensitivity analysis: threshold sensitivity tests how the *decision rules* affect the sample, while the bootstrap tests how *measurement noise* affects individual classifications.

Outputs are written to `data/processed/bootstrap_classification_stability.csv`.

## Scoring Justification

Every score weight, threshold, and formula used in the atlas has a published reference. See `docs/scoring_justification.md` for the full referee-facing justification table, including ADS bibcodes for each component.

## Data Provenance

`data/provenance.json` records the archive URL, table name, ADQL query (where applicable), local row count, local file timestamp, and atlas package version. Datasets fetched after provenance support was added include a `fetched_utc`; older local raw files are marked as `recorded_from_existing_local_file` so the project does not claim a new archive fetch retroactively. The same information is summarized in `docs/results_summary.md` so that any paper figure can be traced back to a specific archive query or local raw snapshot.

## Next Validation Steps

- Inspect every GALEX match offset and image context for the high-risk sample.
- Inspect TESS diagnostic plots before treating outlier groups as stellar flares.
- Check Gaia neighbors and RUWE/NSS flags for blend or multiplicity risk.
- Add literature UV activity references for the final high-risk sample.
