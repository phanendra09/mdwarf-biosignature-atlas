from __future__ import annotations

import time
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd


GALEX_MATCHES_PATH = Path("data/raw/galex_uv_host_matches.csv")


GALEX_OUTPUT_COLUMNS = [
    "host_key",
    "hostname",
    "gaia_source_id",
    "ra",
    "dec",
    "galex_query_ra",
    "galex_query_dec",
    "galex_query_epoch",
    "galex_pm_correction_arcsec",
    "galex_match_count",
    "galex_best_sep_arcsec",
    "galex_objid",
    "galex_ra",
    "galex_dec",
    "galex_survey",
    "galex_band",
    "galex_nuv_exptime",
    "galex_fuv_exptime",
    "galex_nuv_mag",
    "galex_nuv_magerr",
    "galex_fuv_mag",
    "galex_fuv_magerr",
    "galex_nuv_flux",
    "galex_nuv_fluxerr",
    "galex_fuv_flux",
    "galex_fuv_fluxerr",
    "galex_e_bv",
]


def propagate_position(
    ra_deg: float,
    dec_deg: float,
    pmra_masyr: float | None,
    pmdec_masyr: float | None,
    from_epoch: float = 2016.0,
    to_epoch: float = 2010.0,
) -> tuple[float, float, float]:
    """Propagate celestial coordinates from one epoch to another using proper motions.

    Applies a linear first-order proper motion drift to RA and Dec. This is
    critical for crossmatching high-proper-motion M dwarfs (Gaia epoch 2016.0)
    with GALEX observations (typically epoch ~2003–2011, median ~2010.0).

    Parameters
    ----------
    ra_deg : float
        Right Ascension in degrees.
    dec_deg : float
        Declination in degrees.
    pmra_masyr : float or None
        Proper motion in RA, mu_alpha * cos(dec), in mas/year.
    pmdec_masyr : float or None
        Proper motion in Dec, mu_delta, in mas/year.
    from_epoch : float, default 2016.0
        Starting coordinate epoch (e.g. 2016.0 for Gaia DR3).
    to_epoch : float, default 2010.0
        Target coordinate epoch (e.g. 2010.0 for average GALEX observations).

    Returns
    -------
    ra_corr : float
        Epoch-propagated Right Ascension in degrees (wrapped [0, 360)).
    dec_corr : float
        Epoch-propagated Declination in degrees.
    correction_arcsec : float
        Absolute total angular shift applied in arcseconds.
    """
    if pd.isna(pmra_masyr) or pd.isna(pmdec_masyr):
        return ra_deg, dec_deg, 0.0

    years = to_epoch - from_epoch
    cos_dec = np.cos(np.deg2rad(dec_deg))
    if np.isclose(cos_dec, 0):
        return ra_deg, dec_deg, 0.0

    delta_ra_deg = (float(pmra_masyr) * years) / (3_600_000.0 * cos_dec)
    delta_dec_deg = (float(pmdec_masyr) * years) / 3_600_000.0
    correction_arcsec = (
        np.hypot(float(pmra_masyr) * years, float(pmdec_masyr) * years) / 1000.0
    )
    return (ra_deg + delta_ra_deg) % 360, dec_deg + delta_dec_deg, abs(correction_arcsec)


def build_unique_host_table(
    targets: pd.DataFrame,
    gaia: pd.DataFrame | None = None,
    galex_query_epoch: float = 2010.0,
) -> pd.DataFrame:
    """Build a unique host star table with epoch-propagated search coordinates.

    Triage the exoplanet target list to unique hosts and propagate host coordinates
    from Gaia reference epoch to GALEX query epoch using proper motion vectors.

    Parameters
    ----------
    targets : pd.DataFrame
        Exoplanet target table.
    gaia : pd.DataFrame or None
        Gaia source table with proper motion values. If None, baseline target coordinates
        are used without proper motion correction.
    galex_query_epoch : float, default 2010.0
        Epoch to propagate coordinates to.

    Returns
    -------
    pd.DataFrame
        Unique hosts table containing ``galex_query_ra``, ``galex_query_dec``,
        and ``galex_pm_correction_arcsec``.
    """
    sort_cols = ["atlas_priority_seed", "sy_dist"]
    ascending = [False, True]
    hosts = targets.sort_values(sort_cols, ascending=ascending).drop_duplicates("host_key")
    hosts = hosts[["host_key", "hostname", "gaia_source_id", "ra", "dec", "sy_kmag", "atlas_priority_seed"]].copy()

    if gaia is not None and not gaia.empty:
        gaia_cols = [
            "host_key",
            "gaia_source_id",
            "ra",
            "dec",
            "pmra",
            "pmdec",
            "ref_epoch",
        ]
        available = [col for col in gaia_cols if col in gaia.columns]
        gaia_hosts = gaia[available].drop_duplicates("host_key").copy()
        hosts = hosts.merge(
            gaia_hosts,
            on=["host_key", "gaia_source_id"],
            how="left",
            suffixes=("", "_gaia"),
        )

    base_ra = hosts.get("ra_gaia", hosts["ra"]).fillna(hosts["ra"])
    base_dec = hosts.get("dec_gaia", hosts["dec"]).fillna(hosts["dec"])
    pmra = hosts.get("pmra", pd.Series(pd.NA, index=hosts.index))
    pmdec = hosts.get("pmdec", pd.Series(pd.NA, index=hosts.index))
    ref_epoch = hosts.get("ref_epoch", pd.Series(2016.0, index=hosts.index)).fillna(2016.0)

    propagated = [
        propagate_position(ra, dec, pm_ra, pm_dec, from_epoch=epoch, to_epoch=galex_query_epoch)
        for ra, dec, pm_ra, pm_dec, epoch in zip(base_ra, base_dec, pmra, pmdec, ref_epoch, strict=False)
    ]
    hosts["galex_query_ra"] = [item[0] for item in propagated]
    hosts["galex_query_dec"] = [item[1] for item in propagated]
    hosts["galex_query_epoch"] = galex_query_epoch
    hosts["galex_pm_correction_arcsec"] = [item[2] for item in propagated]
    return hosts


def _number_or_na(value: Any) -> float | pd.NA:
    if value is None or pd.isna(value):
        return pd.NA
    return float(value)


def empty_match(host: pd.Series) -> dict[str, Any]:
    """Create a default null match record for a host star with no GALEX detections.

    Fills all GALEX photometric and distance fields with ``pd.NA`` and sets the
    match count to 0.

    Parameters
    ----------
    host : pd.Series
        Host star record.

    Returns
    -------
    dict of str to Any
        Null dictionary populated with host identifiers.
    """
    row = {column: pd.NA for column in GALEX_OUTPUT_COLUMNS}
    row.update(
        {
            "host_key": host["host_key"],
            "hostname": host["hostname"],
            "gaia_source_id": host["gaia_source_id"],
            "ra": host["ra"],
            "dec": host["dec"],
            "galex_query_ra": host.get("galex_query_ra", host["ra"]),
            "galex_query_dec": host.get("galex_query_dec", host["dec"]),
            "galex_query_epoch": host.get("galex_query_epoch", pd.NA),
            "galex_pm_correction_arcsec": host.get("galex_pm_correction_arcsec", pd.NA),
            "galex_match_count": 0,
        }
    )
    return row


def select_best_galex_match(host: pd.Series, matches: pd.DataFrame) -> dict[str, Any]:
    """Select the best matching GALEX catalog source for a host.

    Ranks candidate matches primarily by angular separation and secondarily
    by NUV magnitude, selecting the closest source as the best association.

    Parameters
    ----------
    host : pd.Series
        Host star record.
    matches : pd.DataFrame
        A DataFrame of GALEX candidate matches returned by MAST catalogs.

    Returns
    -------
    dict of str to Any
        The selected best match record with physical units.
    """
    if matches.empty:
        return empty_match(host)

    ranked = matches.copy()
    ranked["distance_arcmin"] = pd.to_numeric(ranked["distance_arcmin"], errors="coerce")
    ranked = ranked.sort_values(["distance_arcmin", "nuv_mag"], na_position="last")
    best = ranked.iloc[0]

    return {
        "host_key": host["host_key"],
        "hostname": host["hostname"],
        "gaia_source_id": host["gaia_source_id"],
        "ra": host["ra"],
        "dec": host["dec"],
        "galex_query_ra": host.get("galex_query_ra", host["ra"]),
        "galex_query_dec": host.get("galex_query_dec", host["dec"]),
        "galex_query_epoch": host.get("galex_query_epoch", pd.NA),
        "galex_pm_correction_arcsec": host.get("galex_pm_correction_arcsec", pd.NA),
        "galex_match_count": len(matches),
        "galex_best_sep_arcsec": _number_or_na(best.get("distance_arcmin")) * 60,
        "galex_objid": best.get("objID", pd.NA),
        "galex_ra": best.get("ra", pd.NA),
        "galex_dec": best.get("dec", pd.NA),
        "galex_survey": best.get("survey", pd.NA),
        "galex_band": best.get("band", pd.NA),
        "galex_nuv_exptime": best.get("nuv_exptime", pd.NA),
        "galex_fuv_exptime": best.get("fuv_exptime", pd.NA),
        "galex_nuv_mag": best.get("nuv_mag", pd.NA),
        "galex_nuv_magerr": best.get("nuv_magerr", pd.NA),
        "galex_fuv_mag": best.get("fuv_mag", pd.NA),
        "galex_fuv_magerr": best.get("fuv_magerr", pd.NA),
        "galex_nuv_flux": best.get("nuv_flux", pd.NA),
        "galex_nuv_fluxerr": best.get("nuv_fluxerr", pd.NA),
        "galex_fuv_flux": best.get("fuv_flux", pd.NA),
        "galex_fuv_fluxerr": best.get("fuv_fluxerr", pd.NA),
        "galex_e_bv": best.get("e_bv", pd.NA),
    }


def query_galex_host(host: pd.Series, radius_arcsec: float = 10.0) -> dict[str, Any]:
    """Query MAST for GALEX sources in a region around the epoch-propagated host position.

    Uses ``astroquery.mast.Catalogs.query_region`` to query the GALEX catalog within
    a search cone.

    Parameters
    ----------
    host : pd.Series
        Host star record with epoch-corrected ``galex_query_ra`` and ``galex_query_dec``.
    radius_arcsec : float, default 10.0
        Search radius in arcseconds.

    Returns
    -------
    dict of str to Any
        Selected best GALEX match record (or empty match if none found).
    """
    from astropy import units as u
    from astropy.coordinates import SkyCoord
    from astroquery.mast import Catalogs

    query_ra = host.get("galex_query_ra", host["ra"])
    query_dec = host.get("galex_query_dec", host["dec"])
    coord = SkyCoord(ra=float(query_ra) * u.deg, dec=float(query_dec) * u.deg)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        table = Catalogs.query_region(coord, radius=radius_arcsec * u.arcsec, catalog="Galex")
    matches = table.to_pandas() if len(table) else pd.DataFrame()
    return select_best_galex_match(host, matches)


def fetch_galex_matches(
    hosts: pd.DataFrame,
    existing: pd.DataFrame | None = None,
    limit: int | None = None,
    radius_arcsec: float = 10.0,
    sleep_seconds: float = 0.1,
) -> pd.DataFrame:
    """Fetch GALEX matches for all pending hosts.

    Iterates over hosts, checks if they have already been queried (if ``existing``
    is provided), and queries MAST for any remaining targets.

    Parameters
    ----------
    hosts : pd.DataFrame
        Host star table with query coordinates.
    existing : pd.DataFrame or None
        Optional existing match table to resume from and avoid redundant queries.
    limit : int or None
        Maximum number of hosts to query in this execution run.
    radius_arcsec : float, default 10.0
        MAST search radius in arcseconds.
    sleep_seconds : float, default 0.1
        Time to sleep between MAST queries to avoid rate limits.

    Returns
    -------
    pd.DataFrame
        Table of best GALEX matches for each host system.

    References
    ----------
    Bianchi et al. 2017, ApJS 230, 24 (GALEX unified GR6/GR7 catalog).
    """
    done = set(existing["host_key"].astype(str)) if existing is not None and not existing.empty else set()
    rows = [] if existing is None else existing.to_dict("records")
    pending = hosts[~hosts["host_key"].astype(str).isin(done)].copy()
    if limit is not None:
        pending = pending.head(limit)

    for _, host in pending.iterrows():
        rows.append(query_galex_host(host, radius_arcsec=radius_arcsec))
        time.sleep(sleep_seconds)

    if not rows:
        return pd.DataFrame(columns=GALEX_OUTPUT_COLUMNS)
    return pd.DataFrame(rows, columns=GALEX_OUTPUT_COLUMNS)
