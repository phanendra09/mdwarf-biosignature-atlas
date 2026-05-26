"""Monte Carlo bootstrap of atlas risk classifications.

Perturbs planet and stellar parameters within their reported measurement
uncertainties, re-runs the scoring classification engine, and reports the
fraction of draws that agree with the baseline classification for each
planet row.  This quantifies how robust each system's atlas class is to
observational noise, complementing the threshold-sensitivity analysis
(which perturbs *decision boundaries* rather than *data values*).

References
----------
Press et al. 2007, *Numerical Recipes*, §15.6 (bootstrap resampling).
Kempton et al. 2018, PASP 130, 114401 (TSM classification boundaries).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from mdwarf_biosignature_atlas.scoring import build_risk_atlas

BOOTSTRAP_PATH = Path("data/processed/bootstrap_classification_stability.csv")
BOOTSTRAP_BOUNDARY_PATH = Path("data/processed/bootstrap_boundary_cases.csv")


def _symmetric_error(row: pd.Series, col: str) -> float:
    """Return a single symmetric uncertainty for *col* from err1/err2 columns.

    Takes the larger absolute value of the asymmetric error bars when both
    are available, falling back to zero if neither exists.

    Parameters
    ----------
    row : pd.Series
        A single atlas row.
    col : str
        Base column name (e.g. ``"pl_rade"``).

    Returns
    -------
    float
        Non-negative symmetric uncertainty.
    """
    err1 = pd.to_numeric(pd.Series([row.get(f"{col}err1", 0)]), errors="coerce").fillna(0).iloc[0]
    err2 = pd.to_numeric(pd.Series([row.get(f"{col}err2", 0)]), errors="coerce").fillna(0).iloc[0]
    err1 = abs(float(err1))
    err2 = abs(float(err2))
    return max(err1, err2)


# Columns that get Gaussian perturbation, paired with their error-bar stems.
_PERTURBABLE = [
    "pl_rade",
    "pl_eqt",
    "st_teff",
    "pl_insol",
    "pl_orbsmax",
    "sy_dist",
]


def _uncertainty_coverage(row: pd.Series) -> tuple[int, int, float]:
    """Return uncertainty coverage for perturbable measured parameters."""
    available = 0
    with_uncertainty = 0
    for col in _PERTURBABLE:
        if col not in row.index:
            continue
        value = pd.to_numeric(pd.Series([row.get(col)]), errors="coerce").iloc[0]
        if pd.isna(value):
            continue
        available += 1
        if _symmetric_error(row, col) > 0:
            with_uncertainty += 1
    fraction = with_uncertainty / available if available else 0.0
    return with_uncertainty, available, fraction


def _perturb_targets(targets: pd.DataFrame, rng: np.random.Generator) -> pd.DataFrame:
    """Return a copy of *targets* with Gaussian noise added to key columns.

    Each perturbable column is shifted by ``N(0, sigma)`` where sigma is
    the symmetric measurement uncertainty derived from the ``*err1`` /
    ``*err2`` columns in the NASA Exoplanet Archive composite table.

    Physical floor clamps are applied so that perturbed values stay
    non-negative for radii, temperatures, and distances.

    Parameters
    ----------
    targets : pd.DataFrame
        Prepared target table (output of :func:`prepare_targets`).
    rng : numpy.random.Generator
        Seeded random number generator for reproducibility.

    Returns
    -------
    pd.DataFrame
        Perturbed copy of *targets*.
    """
    out = targets.copy()
    n = len(out)

    for col in _PERTURBABLE:
        if col not in out.columns:
            continue
        values = pd.to_numeric(out[col], errors="coerce")
        sigma = out.apply(lambda row, c=col: _symmetric_error(row, c), axis=1)
        perturbation = rng.normal(0, sigma.fillna(0).values, size=n)
        perturbed = values + perturbation
        # Physical floors: radii, temps, distances must stay positive
        if col in {"pl_rade", "st_teff", "pl_eqt", "pl_insol", "pl_orbsmax", "sy_dist"}:
            perturbed = perturbed.clip(lower=1e-6)
        out[col] = perturbed

    return out


def bootstrap_classifications(
    targets: pd.DataFrame,
    gaia: pd.DataFrame | None = None,
    galex: pd.DataFrame | None = None,
    tess: pd.DataFrame | None = None,
    n_draws: int = 1000,
    seed: int = 42,
    boundary_threshold: float = 0.85,
) -> pd.DataFrame:
    """Run Monte Carlo bootstrap of the atlas classification.

    For each of *n_draws* iterations, the target parameters are perturbed
    within their reported uncertainties and ``build_risk_atlas`` is re-run.
    The output reports the fraction of draws where each planet received the
    same ``atlas_class`` as the unperturbed baseline.

    Parameters
    ----------
    targets : pd.DataFrame
        Prepared target table.
    gaia, galex, tess : pd.DataFrame or None
        Optional external dataset merges (passed through to
        :func:`build_risk_atlas` unchanged — only target-side
        parameters are perturbed).
    n_draws : int
        Number of Monte Carlo realizations (default 1000).
    seed : int
        Random seed for reproducibility (default 42).
    boundary_threshold : float
        Classification confidence below this value triggers the
        ``boundary_case`` flag (default 0.85).

    Returns
    -------
    pd.DataFrame
        One row per planet with columns:

        - ``pl_name``, ``host_key`` — identifiers
        - ``baseline_class`` — unperturbed classification
        - ``class_confidence`` — fraction of draws matching baseline
        - ``boundary_flag`` — True when confidence < *boundary_threshold*
        - ``second_most_common_class`` — runner-up classification
        - ``second_class_fraction`` — fraction of the runner-up

    Notes
    -----
    Only target-side parameters (radius, temperature, insolation, orbit,
    distance, Teff) are perturbed.  External-dataset columns (RUWE,
    GALEX magnitudes, TESS scores) are held fixed because their
    uncertainties are either already accounted for (GALEX mag errors
    propagate through the UV flux chain) or are discrete flags.
    """
    rng = np.random.default_rng(seed)

    # Baseline classification
    baseline = build_risk_atlas(targets, gaia=gaia, galex=galex, tess=tess)
    baseline_classes = baseline.set_index("pl_name")["atlas_class"]

    # Collect per-draw classifications
    draw_classes: dict[str, list[str]] = {name: [] for name in baseline_classes.index}
    coverage_lookup = {
        row.get("pl_name"): _uncertainty_coverage(row)
        for _, row in targets.iterrows()
        if pd.notna(row.get("pl_name"))
    }

    for _ in range(n_draws):
        perturbed = _perturb_targets(targets, rng)
        # Re-run first-pass flags on perturbed data
        from mdwarf_biosignature_atlas.targets import add_first_pass_flags
        perturbed = add_first_pass_flags(perturbed)

        atlas_draw = build_risk_atlas(perturbed, gaia=gaia, galex=galex, tess=tess)
        draw_lookup = atlas_draw.set_index("pl_name")["atlas_class"]

        for name in draw_classes:
            if name in draw_lookup.index:
                draw_classes[name].append(draw_lookup[name])
            else:
                draw_classes[name].append("unclassified")

    # Summarize
    rows = []
    for pl_name in baseline_classes.index:
        bl_class = baseline_classes[pl_name]
        draws = draw_classes[pl_name]
        counts = pd.Series(draws).value_counts()
        confidence = counts.get(bl_class, 0) / len(draws) if draws else 1.0

        alternate_counts = counts.drop(labels=[bl_class], errors="ignore")
        second_class = alternate_counts.index[0] if not alternate_counts.empty else bl_class
        second_frac = alternate_counts.iloc[0] / len(draws) if not alternate_counts.empty else 0.0

        host_key = baseline.loc[baseline["pl_name"] == pl_name, "host_key"].iloc[0]
        with_uncertainty, available, coverage_fraction = coverage_lookup.get(pl_name, (0, 0, 0.0))

        rows.append({
            "pl_name": pl_name,
            "host_key": host_key,
            "n_draws": int(n_draws),
            "seed": int(seed),
            "baseline_class": bl_class,
            "class_confidence": round(float(confidence), 4),
            "boundary_flag": confidence < boundary_threshold,
            "second_most_common_class": second_class,
            "second_class_fraction": round(float(second_frac), 4),
            "perturbed_parameter_count": int(with_uncertainty),
            "perturbable_parameter_count": int(available),
            "uncertainty_coverage_fraction": round(float(coverage_fraction), 4),
        })

    return pd.DataFrame(rows)


def write_bootstrap_report(
    targets: pd.DataFrame,
    gaia: pd.DataFrame | None = None,
    galex: pd.DataFrame | None = None,
    tess: pd.DataFrame | None = None,
    n_draws: int = 1000,
    seed: int = 42,
    output_path: Path = BOOTSTRAP_PATH,
) -> Path:
    """Run the bootstrap and write the results CSV.

    Parameters
    ----------
    targets, gaia, galex, tess
        As for :func:`bootstrap_classifications`.
    n_draws : int
        Monte Carlo draws (default 1000).
    seed : int
        Random seed.
    output_path : Path
        Destination CSV.

    Returns
    -------
    Path
        Written file path.
    """
    output_path.parent.mkdir(parents=True, exist_ok=True)
    result = bootstrap_classifications(
        targets, gaia=gaia, galex=galex, tess=tess,
        n_draws=n_draws, seed=seed,
    )
    result.to_csv(output_path, index=False)
    return output_path
