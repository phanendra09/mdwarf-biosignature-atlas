from __future__ import annotations

import io
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests


GAIA_TAP_SYNC = "https://gea.esac.esa.int/tap-server/tap/sync"
GAIA_HOSTS_PATH = Path("data/raw/gaia_dr3_host_sources.csv")
GAIA_NEIGHBORS_PATH = Path("data/raw/gaia_dr3_high_value_neighbors.csv")


GAIA_COLUMNS = [
    "source_id",
    "ref_epoch",
    "ra",
    "dec",
    "parallax",
    "parallax_error",
    "pmra",
    "pmdec",
    "phot_g_mean_mag",
    "bp_rp",
    "ruwe",
    "astrometric_excess_noise",
    "non_single_star",
    "duplicated_source",
]


def _clean_source_ids(source_ids: pd.Series | list[object]) -> list[str]:
    cleaned = []
    for value in source_ids:
        if pd.isna(value):
            continue
        text = str(value).strip()
        if text and text not in cleaned:
            cleaned.append(text)
    return cleaned


def fetch_gaia_sources(
    source_ids: pd.Series | list[object],
    chunk_size: int = 200,
    sleep_seconds: float = 0.2,
) -> pd.DataFrame:
    """Fetch Gaia astrometric and photometric columns for a set of source IDs.

    Queries the ESA Gaia TAP sync service using ADQL to retrieve standard
    parameters (parallax, proper motion, G-band magnitude, RUWE, etc.) for
    the requested source IDs.

    Parameters
    ----------
    source_ids : pd.Series or list of object
        The Gaia source IDs to query. Null or duplicate values are automatically filtered.
    chunk_size : int, default 200
        Maximum number of source IDs to query in a single TAP request to avoid server limits.
    sleep_seconds : float, default 0.2
        Time to sleep between successive TAP chunk queries.

    Returns
    -------
    pd.DataFrame
        DataFrame containing Gaia source columns, with duplicate source IDs removed.
        Contains columns defined in ``GAIA_COLUMNS``.

    Raises
    ------
    RuntimeError
        If the Gaia TAP server returns a non-200 response.

    References
    ----------
    Gaia Collaboration et al. 2023, A&A 674, A1 (Gaia DR3 overview).
    """
    ids = _clean_source_ids(source_ids)
    frames: list[pd.DataFrame] = []

    for start in range(0, len(ids), chunk_size):
        chunk = ids[start : start + chunk_size]
        query = f"""
        select {", ".join(GAIA_COLUMNS)}
        from gaiadr3.gaia_source
        where source_id in ({", ".join(chunk)})
        """
        response = requests.get(
            GAIA_TAP_SYNC,
            params={
                "REQUEST": "doQuery",
                "LANG": "ADQL",
                "FORMAT": "csv",
                "QUERY": query,
            },
            timeout=120,
        )
        if not response.ok:
            raise RuntimeError(f"Gaia TAP failed: {response.text[:1000]}")
        frames.append(pd.read_csv(io.StringIO(response.text), dtype={"source_id": "string"}))
        time.sleep(sleep_seconds)

    if not frames:
        return pd.DataFrame(columns=GAIA_COLUMNS)
    out = pd.concat(frames, ignore_index=True)
    out["source_id"] = out["source_id"].astype("string")
    return out.drop_duplicates("source_id")


def build_gaia_host_table(targets: pd.DataFrame) -> pd.DataFrame:
    """Build a unified target-to-Gaia host cross-reference table.

    Fetches Gaia properties for all unique host source IDs in the target sample
    and merges them back to the input targets by host.

    Parameters
    ----------
    targets : pd.DataFrame
        Prepared exoplanet target list containing ``gaia_source_id``.

    Returns
    -------
    pd.DataFrame
        Host-level table containing merged targets and Gaia DR3 astrometry.
    """
    gaia = fetch_gaia_sources(targets["gaia_source_id"])
    host_lookup = targets[["host_key", "hostname", "gaia_source_id"]].drop_duplicates("gaia_source_id")
    return host_lookup.merge(gaia, left_on="gaia_source_id", right_on="source_id", how="left")


def _angular_separation_arcsec(
    ra1_deg: pd.Series,
    dec1_deg: pd.Series,
    ra2_deg: float,
    dec2_deg: float,
) -> pd.Series:
    ra1 = np.deg2rad(pd.to_numeric(ra1_deg, errors="coerce"))
    dec1 = np.deg2rad(pd.to_numeric(dec1_deg, errors="coerce"))
    ra2 = np.deg2rad(float(ra2_deg))
    dec2 = np.deg2rad(float(dec2_deg))
    sin_ddec = np.sin((dec1 - dec2) / 2.0)
    sin_dra = np.sin((ra1 - ra2) / 2.0)
    hav = sin_ddec**2 + np.cos(dec1) * np.cos(dec2) * sin_dra**2
    return pd.Series(np.rad2deg(2 * np.arcsin(np.sqrt(hav))) * 3600, index=ra1_deg.index)


def fetch_gaia_neighbors_for_host(
    host: pd.Series,
    radius_arcsec: float = 30.0,
    mag_limit: float = 21.0,
) -> pd.DataFrame:
    """Query Gaia TAP sync for neighbors within a search cone around a host star.

    Performs an ADQL cone search centered on the host star coordinates. Used
    to detect nearby stellar sources that might contaminate light curves or
    aperture photometry (e.g. GALEX or TESS).

    Parameters
    ----------
    host : pd.Series
        Host star record containing ``hostname``, ``ra``, ``dec``, and ``gaia_source_id``.
    radius_arcsec : float, default 30.0
        Search radius in arcseconds.
    mag_limit : float, default 21.0
        Faintest G-band mean magnitude of neighbors to include.

    Returns
    -------
    pd.DataFrame
        A DataFrame of detected neighboring sources, sorted by angular separation.
        Includes computed ``neighbor_sep_arcsec`` and ``delta_g_mag``.

    Raises
    ------
    RuntimeError
        If the Gaia TAP server query fails.
    """
    radius_deg = radius_arcsec / 3600.0
    source_id = str(host["gaia_source_id"])
    query = f"""
    select {", ".join(GAIA_COLUMNS)}
    from gaiadr3.gaia_source
    where 1 = contains(
      point('ICRS', ra, dec),
      circle('ICRS', {float(host["ra"])}, {float(host["dec"])}, {radius_deg})
    )
      and source_id <> {source_id}
      and phot_g_mean_mag <= {float(mag_limit)}
    """
    response = requests.get(
        GAIA_TAP_SYNC,
        params={
            "REQUEST": "doQuery",
            "LANG": "ADQL",
            "FORMAT": "csv",
            "QUERY": query,
        },
        timeout=120,
    )
    if not response.ok:
        raise RuntimeError(f"Gaia neighbor TAP failed for {host['hostname']}: {response.text[:1000]}")

    neighbors = pd.read_csv(io.StringIO(response.text), dtype={"source_id": "string"})
    if neighbors.empty:
        return pd.DataFrame(columns=["host_key", "hostname", "host_source_id", *GAIA_COLUMNS])

    neighbors.insert(0, "hostname", host["hostname"])
    neighbors.insert(0, "host_key", host["host_key"])
    neighbors.insert(2, "host_source_id", source_id)
    neighbors["neighbor_sep_arcsec"] = _angular_separation_arcsec(
        neighbors["ra"],
        neighbors["dec"],
        float(host["ra"]),
        float(host["dec"]),
    )
    host_g = pd.to_numeric(host.get("phot_g_mean_mag"), errors="coerce")
    neighbors["delta_g_mag"] = pd.to_numeric(neighbors["phot_g_mean_mag"], errors="coerce") - host_g
    return neighbors.sort_values("neighbor_sep_arcsec")


def fetch_gaia_neighbors(
    hosts: pd.DataFrame,
    radius_arcsec: float = 30.0,
    mag_limit: float = 21.0,
    sleep_seconds: float = 0.2,
) -> pd.DataFrame:
    """Fetch Gaia neighbors for all unique hosts in the target table.

    Iterates over unique host stars and queries neighboring sources around each.

    Parameters
    ----------
    hosts : pd.DataFrame
        Host-level or target-level table.
    radius_arcsec : float, default 30.0
        Search radius in arcseconds.
    mag_limit : float, default 21.0
        Maximum G-band mean magnitude of neighbors.
    sleep_seconds : float, default 0.2
        Time to sleep between host queries to avoid rate limiting.

    Returns
    -------
    pd.DataFrame
        Concatenated table of neighbors for all systems, sorted by host and separation.
    """
    frames = []
    for _, host in hosts.drop_duplicates("host_key").iterrows():
        frames.append(
            fetch_gaia_neighbors_for_host(
                host,
                radius_arcsec=radius_arcsec,
                mag_limit=mag_limit,
            )
        )
        time.sleep(sleep_seconds)
    if not frames:
        return pd.DataFrame()
    return pd.concat(frames, ignore_index=True)
