# Scoring Component Justification

Every score weight and threshold used in the atlas has a published physical or statistical motivation. This table is provided for referee review.

## Planet Follow-Up Score (`planet_followup_score`)

| Component | Weight | Threshold | Physical Justification | Reference |
| --- | --- | --- | --- | --- |
| Rocky candidate radius | +2 | 0.5 ≤ R_p ≤ 1.8 R⊕ | Encompasses Earth-like iron/silicate compositions through the volatile-rich transition radius | Rogers 2015 (ApJ 801, 41); Fulton+ 2017 (AJ 154, 109) |
| Temperate equilibrium temperature | +2 | 175 ≤ T_eq ≤ 375 K | Conservative liquid-water stability range accounting for greenhouse and albedo variations | Kopparapu+ 2013 (ApJ 765, 131); Kasting+ 1993 (Icarus 101, 108) |
| Transiting | +1 | `tran_flag = 1` | Transit geometry enables atmospheric spectroscopy (primary science driver) | Seager & Deming 2010 (ARA&A 48, 631) |

## Stellar UV Risk Score (`stellar_uv_risk_score`)

| Component | Weight | Threshold | Physical Justification | Reference |
| --- | --- | --- | --- | --- |
| NUV detection | +2 | GALEX NUV magnitude detected | NUV (1771–2831 Å) traces chromospheric activity and photolysis-relevant radiation that drives abiotic O₂/O₃ production | Shkolnik & Barman 2014 (AJ 148, 64); Tian+ 2014 (E&PSL 385, 22) |
| FUV detection | +2 | GALEX FUV magnitude detected | FUV (1344–1786 Å) covers Lyman-α wings and C II/C IV lines; drives H₂O photolysis and atmospheric escape | France+ 2013 (ApJ 763, 149); Loyd+ 2016 (ApJ 824, 102) |
| Blue NUV−K proxy | +1 | NUV−K < 10 | Active M dwarfs have bluer NUV−K colors due to elevated chromospheric emission | Shkolnik & Barman 2014 (AJ 148, 64); Ansdell+ 2015 (ApJ 798, 41) |
| Very cool + UV | +1 | T_eff ≤ 3500 K AND UV detected | UV flux from late-M dwarfs is disproportionately variable and biologically impactful per unit bolometric luminosity | Segura+ 2005 (Astrobiology 5, 706); Rugheimer+ 2015 (ApJ 809, 57) |

## Contamination Risk Score (`contamination_risk_score`)

| Component | Weight | Threshold | Physical Justification | Reference |
| --- | --- | --- | --- | --- |
| Gaia RUWE | +2 | RUWE > 1.4 | Elevated RUWE indicates poor single-star astrometric fit, suggesting unresolved binarity or blend | Lindegren+ 2021 (A&A 649, A4); Belokurov+ 2020 (MNRAS 496, 1922) |
| Gaia NSS flag | +2 | `non_single_star > 0` | Gaia-determined non-single-star solutions (astrometric, spectroscopic, or eclipsing) | Gaia Collaboration (Arenou+ 2023, A&A 674, A34) |
| Duplicated source | +1 | `duplicated_source = True` | Indicates the source appears in overlapping scan regions; may be a deblending artifact | Fabricius+ 2021 (A&A 649, A5) |
| Catalog multiplicity | +1 | `sy_snum > 1` | Multiple stellar components in the system from the NASA Exoplanet Archive composite table | NASA Exoplanet Archive documentation |

## TESS Activity Risk Score (`stellar_activity_risk_score`)

| Component | Weight | Threshold | Physical Justification | Reference |
| --- | --- | --- | --- | --- |
| Flare candidate detected | +1 | ≥ 1 vetted outlier group | At least one sustained positive excursion exceeding 5σ_MAD with ≥ 5 consecutive points | Davenport+ 2016 (ApJ 829, 23); Günther+ 2020 (AJ 159, 60) |
| Multiple flare candidates | +1 | ≥ 3 vetted outlier groups | Repeated flaring suggests persistent stellar activity rather than single transient events | Howard+ 2019 (AJ 158, 119) |
| Large excursion | +1 | max positive > 10,000 ppm (1%) | Strong flares (> 1% amplitude) have significant impact on atmospheric photochemistry | Loyd+ 2018 (ApJ 867, 71); Tilley+ 2019 (Astrobiology 19, 64) |
| High variability | +1 | P95 abs deviation > 5,000 ppm | Elevated 95th-percentile variability indicates sustained magnetic activity or starspots | Morris+ 2020 (MNRAS 493, 5489) |

## TSM (Transmission Spectroscopy Metric)

| Component | Formula | Reference |
| --- | --- | --- |
| Scale factor | 1.15 (R_p < 1.5), 1.90 (1.5 ≤ R_p < 2.75), 1.0 otherwise | Kempton+ 2018 (PASP 130, 114401, Table 1) |
| Mass prediction | M = 0.97 × R^1.37 (when measured mass unavailable) | Chen & Kipping 2017 (ApJ 834, 17) |
| J-mag proxy | J ≈ K_s + 0.85 | Bessell & Brett 1988 (PASP 100, 1134); typical M-dwarf J−K color |

## Habitable Zone Definitions

| Definition | Threshold | Reference |
| --- | --- | --- |
| Strict HZ (insolation) | 0.25 ≤ S_eff ≤ 1.11 | Kopparapu+ 2013 (ApJ 765, 131); conservative HZ for M dwarfs |
| Wide HZ (equilibrium temperature) | 175 ≤ T_eq ≤ 375 K | Kasting+ 1993 (Icarus 101, 108); extended for greenhouse uncertainties |

## Design Principles

1. **Integer weights are intentionally unweighted ordinal ranks.** The scores are a first-pass triage, not a physical model. A referee or user can re-weight using the continuous UV flux proxies and propagated uncertainties.
2. **Physical activity and observational contamination are separated** so that a quiet star with an unresolved binary companion is not confused with an active star in a clean field.
3. **Conservative thresholds are preferred** (e.g., RUWE > 1.4 rather than > 1.2) to avoid excessive false alarms while maintaining sensitivity to the most impactful hazards.
