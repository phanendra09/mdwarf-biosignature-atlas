# Manual Vetting Protocol

The atlas is a triage product. Use `data/processed/vetting/manual_vetting_template.csv` to turn the high-value/high-risk sample into a defensible paper sample.

## Status Fields

Use these controlled values where possible.

### `uv_match_status`

- `pending`
- `secure_host_uv`
- `ambiguous_host_uv`
- `likely_background_uv`
- `no_uv_detection`
- `reject_uv_artifact`

### `galex_image_status`

- `pending`
- `clean_context`
- `crowded_context`
- `edge_or_artifact_risk`
- `needs_external_image_check`

### `tess_outlier_status`

- `pending`
- `flare_candidate_secure`
- `possible_rotation_or_systematics`
- `instrumental_artifact_likely`
- `no_tess_activity`
- `no_usable_tess_lc`

### `gaia_blend_status`

- `pending`
- `clean_gaia_context`
- `wide_faint_neighbors_only`
- `close_bright_neighbor`
- `high_ruwe_or_nss`
- `severe_blend_risk`

### `literature_activity_status`

- `pending`
- `known_active`
- `known_quiet`
- `conflicting_literature`
- `no_literature_found`

### `final_sample_decision`

- `pending`
- `retain_primary_sample`
- `retain_with_caveat`
- `move_to_secondary_sample`
- `reject`

## Minimum Checks Before Paper Claims

- Inspect the GALEX/Gaia context plot for every retained UV-risk case.
- Inspect the TESS diagnostic plot for every retained activity-risk case.
- Confirm whether Gaia neighbors inside 10 arcsec could bias the UV source or planetary parameters.
- Add at least one literature note for each retained primary-sample host.
- Do not call a TESS positive-outlier group a flare unless the light curve shape and quality flags support it.
