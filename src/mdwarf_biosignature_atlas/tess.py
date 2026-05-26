from __future__ import annotations

import re
import time
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from scipy.signal import savgol_filter


TESS_ACTIVITY_PATH = Path("data/raw/tess_activity_hosts.csv")
TESS_LIGHTCURVE_DIR = Path("data/raw/tess_lightcurves")
MAST_DOWNLOAD_URL = "https://mast.stsci.edu/api/v0.1/Download/file"
MIN_CONSECUTIVE_FLARE_POINTS = 5


TESS_OUTPUT_COLUMNS = [
    "host_key",
    "hostname",
    "gaia_source_id",
    "tic_id",
    "ra",
    "dec",
    "tess_obs_count",
    "tess_lc_product_count",
    "tess_products_downloaded",
    "tess_sectors",
    "tess_points_used",
    "tess_median_cadence_minutes",
    "tess_variability_mad_ppm",
    "tess_p95_abs_deviation_ppm",
    "tess_max_positive_excursion_ppm",
    "tess_flare_candidate_count",
    "tess_flare_threshold_ppm",
    "tess_min_consecutive_flare_points",
    "tess_activity_score",
    "tess_activity_status",
]


def extract_tic_number(value: object) -> str | None:
    if pd.isna(value):
        return None
    match = re.search(r"(\d+)", str(value))
    return match.group(1) if match else None


def _planet_followup_score(df: pd.DataFrame) -> pd.Series:
    if "planet_followup_score" in df:
        return pd.to_numeric(df["planet_followup_score"], errors="coerce").fillna(0)
    return (
        df["is_rocky_candidate"].astype(int) * 2
        + df["is_temperate_candidate"].astype(int) * 2
        + df["is_transiting"].astype(int)
    )


def build_tess_host_table(targets: pd.DataFrame, min_planet_followup_score: int = 0) -> pd.DataFrame:
    targets = targets.copy()
    targets["planet_followup_score"] = _planet_followup_score(targets)
    if min_planet_followup_score > 0:
        keep = targets.groupby("host_key")["planet_followup_score"].transform("max")
        targets = targets[keep.ge(min_planet_followup_score)]

    hosts = targets.sort_values(
        ["planet_followup_score", "atlas_priority_seed", "sy_dist"],
        ascending=[False, False, True],
    ).drop_duplicates("host_key")
    hosts = hosts[
        [
            "host_key",
            "hostname",
            "gaia_source_id",
            "tic_id",
            "ra",
            "dec",
            "atlas_priority_seed",
            "planet_followup_score",
        ]
    ].copy()
    hosts["tic_number"] = hosts["tic_id"].map(extract_tic_number)
    return hosts


def empty_activity(host: pd.Series, status: str = "no_tess_lightcurve") -> dict[str, Any]:
    row = {column: pd.NA for column in TESS_OUTPUT_COLUMNS}
    row.update(
        {
            "host_key": host["host_key"],
            "hostname": host["hostname"],
            "gaia_source_id": host["gaia_source_id"],
            "tic_id": host["tic_id"],
            "ra": host["ra"],
            "dec": host["dec"],
            "tess_obs_count": 0,
            "tess_lc_product_count": 0,
            "tess_products_downloaded": 0,
            "tess_points_used": 0,
            "tess_flare_candidate_count": 0,
            "tess_min_consecutive_flare_points": MIN_CONSECUTIVE_FLARE_POINTS,
            "tess_activity_score": 0,
            "tess_activity_status": status,
        }
    )
    return row


def _count_outlier_groups(flags: np.ndarray, min_consecutive_points: int = 3) -> int:
    if flags.size == 0:
        return 0
    padded = np.concatenate(([False], flags.astype(bool), [False]))
    changes = np.diff(padded.astype(int))
    starts = np.flatnonzero(changes == 1)
    ends = np.flatnonzero(changes == -1)
    lengths = ends - starts
    return int(np.count_nonzero(lengths >= min_consecutive_points))


def _outlier_groups_mask(flags: np.ndarray, min_consecutive_points: int = 3) -> np.ndarray:
    mask = np.zeros(flags.size, dtype=bool)
    if flags.size == 0:
        return mask
    padded = np.concatenate(([False], flags.astype(bool), [False]))
    changes = np.diff(padded.astype(int))
    starts = np.flatnonzero(changes == 1)
    ends = np.flatnonzero(changes == -1)
    for start, end in zip(starts, ends, strict=False):
        if end - start >= min_consecutive_points:
            mask[start:end] = True
    return mask


def _odd_window_length(point_count: int, requested: int, minimum: int = 5) -> int | None:
    if point_count < minimum:
        return None
    window = min(point_count, max(requested, minimum))
    if window % 2 == 0:
        window -= 1
    if window < minimum:
        return None
    return window


def _continuous_segments(time_values: np.ndarray, cadence_days: float, max_gap_factor: float = 5.0) -> list[slice]:
    if time_values.size == 0:
        return []
    if not np.isfinite(cadence_days) or cadence_days <= 0:
        return [slice(0, time_values.size)]

    gaps = np.diff(time_values)
    breaks = np.flatnonzero(gaps > max_gap_factor * cadence_days) + 1
    starts = np.concatenate(([0], breaks))
    ends = np.concatenate((breaks, [time_values.size]))
    return [slice(start, end) for start, end in zip(starts, ends, strict=False) if end > start]


def detrend_flux(
    time_values: np.ndarray,
    flux: np.ndarray,
    cadence_minutes: float,
    window_days: float = 1.0,
    polyorder: int = 2,
) -> np.ndarray:
    """Remove slow astrophysical trends from a TESS light curve.

    Applies a Savitzky-Golay filter (Savitzky & Golay, 1964, Anal. Chem.
    36, 1627) independently to each continuous time segment, avoiding
    cross-gap artifacts.  The window length is set to approximately
    *window_days* in data points and forced to be odd.

    Parameters
    ----------
    time_values : np.ndarray
        Time array in days (e.g., BTJD).
    flux : np.ndarray
        Raw or PDCSAP flux values (same length as *time_values*).
    cadence_minutes : float
        Median cadence of the light curve in minutes.
    window_days : float
        Approximate smoothing window in days (default 1.0).
    polyorder : int
        Polynomial order for the Savitzky-Golay filter (default 2).

    Returns
    -------
    np.ndarray
        Smooth trend estimate (same shape as *flux*).

    References
    ----------
    Savitzky & Golay 1964, Anal. Chem. 36, 1627.
    Ricker et al. 2015, JATIS 1, 014003 (TESS mission).
    """
    trend = np.full(flux.shape, np.nan, dtype=float)
    cadence_days = cadence_minutes / (24 * 60)
    requested_points = int(round(window_days / cadence_days)) if cadence_days > 0 else len(flux)

    for segment in _continuous_segments(time_values, cadence_days):
        segment_flux = flux[segment]
        window = _odd_window_length(len(segment_flux), requested_points, minimum=polyorder + 3)
        if window is None or window <= polyorder:
            trend[segment] = np.nanmedian(segment_flux)
            continue
        segment_trend = savgol_filter(segment_flux, window_length=window, polyorder=polyorder, mode="interp")
        invalid = ~np.isfinite(segment_trend) | (segment_trend <= 0)
        if invalid.any():
            segment_trend[invalid] = np.nanmedian(segment_flux)
        trend[segment] = segment_trend

    missing = ~np.isfinite(trend) | (trend <= 0)
    if missing.any():
        trend[missing] = np.nanmedian(flux)
    return trend


def load_detrended_lightcurve(
    path: Path,
    min_consecutive_flare_points: int = MIN_CONSECUTIVE_FLARE_POINTS,
) -> dict[str, np.ndarray | float | int | str | pd.NA]:
    with fits.open(path, memmap=False) as hdul:
        data = hdul[1].data
        names = set(data.names)
        flux_name = "PDCSAP_FLUX" if "PDCSAP_FLUX" in names else "SAP_FLUX"
        quality = np.asarray(data["QUALITY"], dtype=int) if "QUALITY" in names else np.zeros(len(data))
        time_values = np.asarray(data["TIME"], dtype=float)
        flux = np.asarray(data[flux_name], dtype=float)

    mask = np.isfinite(time_values) & np.isfinite(flux) & (flux > 0) & (quality == 0)
    if mask.sum() < 20:
        return {
            "time": time_values[mask],
            "normalized": np.array([], dtype=float),
            "outlier_mask": np.array([], dtype=bool),
            "points_used": int(mask.sum()),
            "median_cadence_minutes": pd.NA,
            "variability_mad_ppm": pd.NA,
            "p95_abs_deviation_ppm": pd.NA,
            "max_positive_excursion_ppm": pd.NA,
            "flare_threshold_ppm": pd.NA,
            "flare_candidate_count": 0,
            "status": "insufficient_clean_points",
        }

    clean_time = time_values[mask]
    clean_flux = flux[mask]
    cadence_minutes = np.nanmedian(np.diff(np.sort(clean_time))) * 24 * 60
    trend = detrend_flux(clean_time, clean_flux, cadence_minutes=cadence_minutes)
    normalized = clean_flux / trend - 1.0
    normalized -= np.nanmedian(normalized)
    mad = np.nanmedian(np.abs(normalized))
    robust_sigma = 1.4826 * mad
    threshold = max(5 * robust_sigma, 0.003)
    positive_outliers = normalized > threshold
    vetted_outliers = _outlier_groups_mask(
        positive_outliers,
        min_consecutive_points=min_consecutive_flare_points,
    )

    return {
        "time": clean_time,
        "normalized": normalized,
        "outlier_mask": vetted_outliers,
        "points_used": int(mask.sum()),
        "median_cadence_minutes": float(cadence_minutes),
        "variability_mad_ppm": float(mad * 1_000_000),
        "p95_abs_deviation_ppm": float(np.nanpercentile(np.abs(normalized), 95) * 1_000_000),
        "max_positive_excursion_ppm": float(np.nanmax(normalized) * 1_000_000),
        "flare_threshold_ppm": float(threshold * 1_000_000),
        "flare_candidate_count": _count_outlier_groups(
            positive_outliers,
            min_consecutive_points=min_consecutive_flare_points,
        ),
        "status": "ok",
    }


def measure_lightcurve(path: Path) -> dict[str, float | int | str | pd.NA]:
    measured = load_detrended_lightcurve(path)
    return {
        "points_used": measured["points_used"],
        "median_cadence_minutes": measured["median_cadence_minutes"],
        "variability_mad_ppm": measured["variability_mad_ppm"],
        "p95_abs_deviation_ppm": measured["p95_abs_deviation_ppm"],
        "max_positive_excursion_ppm": measured["max_positive_excursion_ppm"],
        "flare_threshold_ppm": measured["flare_threshold_ppm"],
        "flare_candidate_count": measured["flare_candidate_count"],
        "status": measured["status"],
    }


def activity_score(
    flare_candidate_count: int,
    max_positive_excursion_ppm: float | pd.NA,
    p95_abs_deviation_ppm: float | pd.NA,
) -> int:
    """Compute an integer stellar-activity risk score from TESS metrics.

    The score is 0 if no vetted flare candidates are present, then
    incremented for multiple candidates, large excursions, and high
    variability.  Maximum possible score is 4.

    Parameters
    ----------
    flare_candidate_count : int
        Number of vetted positive-outlier groups (≥ ``MIN_CONSECUTIVE_FLARE_POINTS``
        consecutive points above the robust threshold).
    max_positive_excursion_ppm : float or NA
        Largest single-point positive deviation in ppm.
    p95_abs_deviation_ppm : float or NA
        95th-percentile absolute deviation in ppm.

    Returns
    -------
    int
        Activity risk score in [0, 4].

    References
    ----------
    Davenport et al. 2016, ApJ 829, 23 (flare detection).
    Günther et al. 2020, AJ 159, 60 (TESS flare statistics).
    """
    if flare_candidate_count <= 0:
        return 0

    score = 0
    if flare_candidate_count >= 1:
        score += 1
    if flare_candidate_count >= 3:
        score += 1
    if pd.notna(max_positive_excursion_ppm) and float(max_positive_excursion_ppm) >= 10_000:
        score += 1
    if pd.notna(p95_abs_deviation_ppm) and float(p95_abs_deviation_ppm) >= 5_000:
        score += 1
    return score


def query_tess_observations(host: pd.Series):
    from astropy import units as u
    from astropy.coordinates import SkyCoord
    from astropy.table import Table
    from astroquery.mast import Observations

    tic_number = host.get("tic_number")
    if tic_number:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            obs = Observations.query_criteria(
                target_name=str(tic_number),
                obs_collection="TESS",
                dataproduct_type="timeseries",
            )
        if len(obs):
            return obs

    coord = SkyCoord(ra=float(host["ra"]) * u.deg, dec=float(host["dec"]) * u.deg)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        obs = Observations.query_criteria(
            coordinates=coord,
            radius=0.01 * u.deg,
            obs_collection="TESS",
            dataproduct_type="timeseries",
        )
    observations = obs if len(obs) else Table()
    if tic_number and len(observations) and "target_name" in observations.colnames:
        target_names = np.array(observations["target_name"]).astype(str)
        exact = observations[np.char.strip(target_names) == str(tic_number)]
        if len(exact):
            observations = exact
    return observations


def select_lightcurve_products(observations, max_products: int = 3) -> pd.DataFrame:
    if len(observations) == 0:
        return pd.DataFrame()

    from astroquery.mast import Observations

    products = Observations.get_product_list(observations)
    products = products.to_pandas() if len(products) else pd.DataFrame()
    if products.empty:
        return products

    filename = products["productFilename"].astype(str)
    products = products[filename.str.endswith("-lc.fits")].copy()
    if "productType" in products:
        products = products[products["productType"].astype(str).str.upper().eq("SCIENCE")]
    products["sector_sort"] = products["productFilename"].str.extract(r"-s(\d{4})-").astype(float)
    products["cadence_sort"] = products["productFilename"].str.contains("fast", case=False, na=False).astype(int)
    products = products.sort_values(["cadence_sort", "sector_sort"], ascending=[False, False])
    return products.head(max_products)


def download_product(product: pd.Series, download_dir: Path = TESS_LIGHTCURVE_DIR) -> Path:
    download_dir.mkdir(parents=True, exist_ok=True)
    filename = str(product["productFilename"])
    destination = download_dir / filename
    if destination.exists() and destination.stat().st_size > 0:
        return destination

    response = requests.get(MAST_DOWNLOAD_URL, params={"uri": product["dataURI"]}, timeout=120)
    response.raise_for_status()
    destination.write_bytes(response.content)
    return destination


def summarize_host_activity(
    host: pd.Series,
    max_products: int = 3,
    download_dir: Path = TESS_LIGHTCURVE_DIR,
) -> dict[str, Any]:
    observations = query_tess_observations(host)
    if len(observations) == 0:
        return empty_activity(host, status="no_tess_timeseries_observation")

    products = select_lightcurve_products(observations, max_products=max_products)
    if products.empty:
        row = empty_activity(host, status="no_lightcurve_product")
        row["tess_obs_count"] = len(observations)
        return row

    metrics = []
    sectors = []
    for _, product in products.iterrows():
        path = download_product(product, download_dir=download_dir)
        metrics.append(measure_lightcurve(path))
        sector = re.search(r"-s(\d{4})-", str(product["productFilename"]))
        if sector:
            sectors.append(str(int(sector.group(1))))

    usable = [metric for metric in metrics if metric["status"] == "ok"]
    if not usable:
        row = empty_activity(host, status="insufficient_clean_points")
        row["tess_obs_count"] = len(observations)
        row["tess_lc_product_count"] = len(products)
        row["tess_products_downloaded"] = len(metrics)
        row["tess_sectors"] = ";".join(sectors)
        row["tess_points_used"] = sum(int(metric["points_used"]) for metric in metrics)
        row["tess_min_consecutive_flare_points"] = MIN_CONSECUTIVE_FLARE_POINTS
        return row

    flare_count = sum(int(metric["flare_candidate_count"]) for metric in usable)
    max_excursion = max(float(metric["max_positive_excursion_ppm"]) for metric in usable)
    p95_abs = max(float(metric["p95_abs_deviation_ppm"]) for metric in usable)
    score = activity_score(flare_count, max_excursion, p95_abs)

    return {
        "host_key": host["host_key"],
        "hostname": host["hostname"],
        "gaia_source_id": host["gaia_source_id"],
        "tic_id": host["tic_id"],
        "ra": host["ra"],
        "dec": host["dec"],
        "tess_obs_count": len(observations),
        "tess_lc_product_count": len(products),
        "tess_products_downloaded": len(metrics),
        "tess_sectors": ";".join(sectors),
        "tess_points_used": sum(int(metric["points_used"]) for metric in usable),
        "tess_median_cadence_minutes": np.nanmedian(
            [float(metric["median_cadence_minutes"]) for metric in usable]
        ),
        "tess_variability_mad_ppm": np.nanmedian(
            [float(metric["variability_mad_ppm"]) for metric in usable]
        ),
        "tess_p95_abs_deviation_ppm": p95_abs,
        "tess_max_positive_excursion_ppm": max_excursion,
        "tess_flare_candidate_count": flare_count,
        "tess_flare_threshold_ppm": np.nanmedian(
            [float(metric["flare_threshold_ppm"]) for metric in usable]
        ),
        "tess_min_consecutive_flare_points": MIN_CONSECUTIVE_FLARE_POINTS,
        "tess_activity_score": score,
        "tess_activity_status": "ok",
    }


def fetch_tess_activity(
    hosts: pd.DataFrame,
    existing: pd.DataFrame | None = None,
    limit: int | None = None,
    max_products: int = 3,
    download_dir: Path = TESS_LIGHTCURVE_DIR,
    checkpoint_path: Path | None = None,
    sleep_seconds: float = 0.2,
) -> pd.DataFrame:
    done = set(existing["host_key"].astype(str)) if existing is not None and not existing.empty else set()
    rows = [] if existing is None else existing.to_dict("records")
    pending = hosts[~hosts["host_key"].astype(str).isin(done)].copy()
    if limit is not None:
        pending = pending.head(limit)

    for _, host in pending.iterrows():
        try:
            rows.append(
                summarize_host_activity(host, max_products=max_products, download_dir=download_dir)
            )
        except Exception as exc:
            row = empty_activity(host, status=f"error:{type(exc).__name__}")
            row["tess_error"] = str(exc)[:500]
            rows.append(row)
        if checkpoint_path is not None:
            checkpoint_path.parent.mkdir(parents=True, exist_ok=True)
            pd.DataFrame(rows).to_csv(checkpoint_path, index=False)
        time.sleep(sleep_seconds)

    if not rows:
        return pd.DataFrame(columns=TESS_OUTPUT_COLUMNS)
    return pd.DataFrame(rows)
