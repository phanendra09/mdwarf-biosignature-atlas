# Current Results Snapshot

Snapshot derived from the current processed atlas and vetting table.

## Sample

- Planet rows: 644
- Unique host systems: 457
- High-value planet rows (`planet_followup_score >= 4`): 63
- High-value host systems: 47
- Host systems with GALEX UV detections: 178
- Host systems with usable TESS activity metrics: 26
- Host systems with physical activity alerts: 14

## Atlas Classes

- moderate_or_low_first_pass_risk: 573
- cleaner_high_value_target: 40
- high_false_positive_risk: 17
- high_value_contaminated_target: 8
- high_value_high_false_positive_risk: 6

## Main Caution-Case Sample

| pl_name | hostname | biosignature_false_positive_risk_score | stellar_uv_risk_score | stellar_uv_exposure_score | galex_uv_orbit_total_proxy_erg_s_cm2 | galex_uv_orbit_total_proxy_err_erg_s_cm2 | stellar_activity_risk_score | contamination_risk_score | physical_activity_alert | observational_contamination_alert | final_sample_decision | vetter | vetting_date | review_source | risk_notes |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| YZ Cet d | YZ Cet | 8.0 | 5 | 2 | 738.849672100948 | 66.22890916861458 | 3.0 | 0 | True | False | retain_primary_sample | rule_based_screening_v1 | 2026-05-26T12:48:14Z | rule_based_screening | NUV detected; FUV detected; TESS activity candidate |
| Proxima Cen b | Proxima Cen | 7.0 | 3 | 1 | 52.24260138189064 | 4.203409690110817 | 3.0 | 1 | True | False | retain_with_caveat | rule_based_screening_v1 | 2026-05-26T12:48:14Z | rule_based_screening | NUV detected; TESS activity candidate; catalog multiple-star system |
| Proxima Cen d | Proxima Cen | 7.0 | 3 | 1 | 147.93246703396713 | 11.899016302405396 | 3.0 | 1 | True | False | retain_with_caveat | rule_based_screening_v1 | 2026-05-26T12:48:14Z | rule_based_screening | NUV detected; TESS activity candidate; catalog multiple-star system |
| Kepler-1649 b | Kepler-1649 | 5.0 | 5 | 3 | 13184.393831659176 | 2760.7886624695366 | 0.0 | 0 | True | False | retain_with_caveat | rule_based_screening_v1 | 2026-05-26T12:48:14Z | rule_based_screening | NUV detected; FUV detected; high orbit UV proxy |
| Kepler-1649 c | Kepler-1649 | 5.0 | 5 | 3 | 8269.838183549013 | 1604.2353778708705 | 0.0 | 0 | True | False | retain_with_caveat | rule_based_screening_v1 | 2026-05-26T12:48:14Z | rule_based_screening | NUV detected; FUV detected; high orbit UV proxy |
| Ross 128 b | Ross 128 | 5.0 | 5 | 2 | 31.621899874871083 | 3.678616109814176 | 0.0 | 0 | True | False | retain_with_caveat | rule_based_screening_v1 | 2026-05-26T12:48:14Z | rule_based_screening | NUV detected; FUV detected |

## Sample Completeness

| Category | Metric | Count | Denominator | Fraction |
| --- | --- | --- | --- | --- |
| sample | planet_rows | 644 | 644 | 1.000 |
| sample | unique_hosts | 457 | 457 | 1.000 |
| sample | very_cool_hosts (Teff<=3500K) | 195 | 457 | 0.427 |
| sample | high_value_planets (score>=4) | 63 | 644 | 0.098 |
| sample | high_value_hosts (score>=4) | 47 | 457 | 0.103 |
| gaia | hosts_with_gaia_source_id | 444 | 457 | 0.972 |
| astrometry | hosts_with_sy_dist | 452 | 457 | 0.989 |
| astrometry | hosts_with_pl_orbsmax | 424 | 457 | 0.928 |
| galex | hosts_queried | 457 | 457 | 1.000 |
| galex | hosts_with_nuv_detection | 173 | 457 | 0.379 |
| galex | hosts_with_fuv_detection | 39 | 457 | 0.085 |
| galex | hosts_with_orbit_uv_proxy | 168 | 457 | 0.368 |
| tess | hosts_queried | 47 | 457 | 0.103 |
| tess | hosts_with_usable_lc | 26 | 47 | 0.553 |
| tess | hosts_with_query_error | 0 | 47 | 0.000 |

## Literature Validation

- Benchmark M dwarfs evaluated: 18
- Found in atlas: 14
- Agree with literature expectation: 14
- Disagree with literature expectation: 0
- No known planet (expected missing): 4
- Other missing from atlas: 0

| literature_name | literature_activity_class | found_in_atlas | atlas_class | biosignature_false_positive_risk_score | stellar_uv_risk_score | stellar_activity_risk_score | agreement | reference |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Proxima Cen | very_active | True | high_value_high_false_positive_risk | 7.0 | 3.0 | 3.0 | agree | Howard+ 2018 (ApJL 860, L30); MacGregor+ 2018 (ApJL 855, L2) |
| TRAPPIST-1 | moderately_active | True | moderate_or_low_first_pass_risk | 4.0 | 0.0 | 4.0 | agree | Vida+ 2017 (ApJ 841, 124); Bourrier+ 2017 (AJ 154, 121) |
| AU Mic | very_active | True | moderate_or_low_first_pass_risk | 4.0 | 4.0 | 0.0 | agree | Plavchan+ 2020 (Nature 582, 497); Gilbert+ 2022 (AJ 163, 147) |
| GJ 1243 | very_active | False |  |  |  |  | no_known_planet | Hawley+ 2014 (ApJ 797, 121) |
| EV Lac | very_active | False |  |  |  |  | no_known_planet | Osten+ 2010 (ApJ 721, 785) |
| AD Leo | very_active | False |  |  |  |  | no_known_planet | Hawley & Pettersen 1991 (ApJ 378, 725); MUSCLES (France+ 2016) |
| YZ CMi | very_active | False |  |  |  |  | no_known_planet | Kowalski+ 2010 (ApJL 714, L98) |
| GJ 1132 | low_activity | True | cleaner_high_value_target | 0.0 | 0.0 | 0.0 | agree | Berta-Thompson+ 2015 (Nature 527, 204); Waalkes+ 2019 (AJ 158, 50) |
| LHS 1140 | low_activity | True | high_value_contaminated_target | 2.0 | 0.0 | 0.0 | agree | Dittmann+ 2017 (Nature 544, 333); Spinelli+ 2019 (A&A 627, A144) |
| GJ 1214 | low_activity | True | moderate_or_low_first_pass_risk | 0.0 | 0.0 | 0.0 | agree | Charbonneau+ 2009 (Nature 462, 891); Youngblood+ 2016 (ApJ 824, 101) |
| K2-18 | low_activity | True | moderate_or_low_first_pass_risk | 2.0 | 0.0 | 0.0 | agree | dos Santos+ 2020 (A&A 634, L4) |
| TOI-700 | low_activity | True | moderate_or_low_first_pass_risk | 3.0 | 3.0 | 0.0 | agree | Gilbert+ 2020 (AJ 160, 116); Rodriguez+ 2020 (AJ 160, 117) |
| GJ 357 | low_activity | True | moderate_or_low_first_pass_risk | 0.0 | 0.0 | 0.0 | agree | Luque+ 2019 (A&A 628, A39) |
| GJ 486 | low_activity | True | moderate_or_low_first_pass_risk | 1.0 | 0.0 | 0.0 | agree | Trifonov+ 2021 (Science 371, 1038); Caballero+ 2022 (A&A 665, A120) |
| L 98-59 | low_activity | True | moderate_or_low_first_pass_risk | 3.0 | 3.0 | 0.0 | agree | Kostov+ 2019 (AJ 158, 32); Demangeon+ 2021 (A&A 653, A41) |
| LP 791-18 | moderately_active | True | moderate_or_low_first_pass_risk | 3.0 | 3.0 | 0.0 | agree | Peterson+ 2023 (Nature 617, 701) |
| TOI-1452 | low_activity | True | high_value_contaminated_target | 3.0 | 0.0 | 0.0 | agree | Cadieux+ 2022 (AJ 164, 96) |
| Ross 128 | low_activity | True | high_value_high_false_positive_risk | 5.0 | 5.0 | 0.0 | agree | Bonfils+ 2018 (A&A 613, A25) |

## Data Provenance

- Atlas package version: `0.1.0`
- Last updated (UTC): 2026-05-26T12:19:02Z
- `gaia_dr3` recorded 2026-05-25T19:10:57Z, rows: 445. Gaia Data Release 3 (Gaia Collaboration et al. 2023, A&A 674, A1) Status: recorded_from_existing_local_file.
- `gaia_dr3_neighbors` recorded 2026-05-25T19:10:57Z, rows: 29. Gaia Data Release 3 (Gaia Collaboration et al. 2023, A&A 674, A1) Status: recorded_from_existing_local_file.
- `galex_mast` recorded 2026-05-25T19:10:57Z, rows: 457. GALEX final data release (Bianchi et al. 2017, ApJS 230, 24) Status: recorded_from_existing_local_file.
- `nasa_exoplanet_archive` fetched 2026-05-26T12:19:02Z, rows: 644. rolling planetary systems composite parameters table Status: fetched_from_archive.
- `tess_mast` fetched 2026-05-25T18:54:27Z, rows: 47. TESS Mission, Ricker et al. 2015, JATIS 1, 014003 Status: fetched_from_archive_local_metadata_refreshed.

## Current Interpretation

The high-value/high-risk systems are not biosignature detections or confirmed false positives. They are targets where atmospheric interpretation needs explicit checks for stellar UV emission and vetted TESS activity candidates. Contamination alerts are reported separately because Gaia astrometric quality and nearby sources affect observational interpretation rather than stellar photochemistry.

## Finalized Vetting Status

- Finalized rows: 6
- retain_with_caveat: 5
- retain_primary_sample: 1
