from __future__ import annotations

import io
import re
from pathlib import Path

import pandas as pd
import requests


ARCHIVE_TAP_SYNC = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
TARGETS_PATH = Path("data/raw/nasa_exoplanet_archive_pscomppars.csv")


TARGET_QUERY = """
select
  pl_name,
  hostname,
  gaia_dr3_id,
  tic_id,
  ra,
  dec,
  rastr,
  decstr,
  sy_dist,
  sy_disterr1,
  sy_disterr2,
  sy_vmag,
  sy_kmag,
  sy_gaiamag,
  sy_snum,
  sy_pnum,
  sy_pmra,
  sy_pmdec,
  st_spectype,
  st_teff,
  st_tefferr1,
  st_tefferr2,
  st_rad,
  st_mass,
  st_logg,
  st_met,
  st_metratio,
  st_age,
  pl_orbper,
  pl_orbsmax,
  pl_orbsmaxerr1,
  pl_orbsmaxerr2,
  pl_rade,
  pl_radeerr1,
  pl_radeerr2,
  pl_bmasse,
  pl_eqt,
  pl_eqterr1,
  pl_eqterr2,
  pl_insol,
  pl_insolerr1,
  pl_insolerr2,
  pl_trandep,
  pl_trandur,
  pl_ntranspec,
  tran_flag,
  discoverymethod,
  disc_year
from pscomppars
where st_teff is not null
  and st_teff <= 4000
order by hostname, pl_name
"""


def tap_csv(query: str, service_url: str = ARCHIVE_TAP_SYNC, timeout: int = 90) -> pd.DataFrame:
    response = requests.get(service_url, params={"query": query, "format": "csv"}, timeout=timeout)
    if not response.ok:
        raise RuntimeError(f"NASA Exoplanet Archive TAP failed: {response.text[:1000]}")
    return pd.read_csv(io.StringIO(response.text))


def extract_gaia_source_id(value: object) -> str | None:
    if pd.isna(value):
        return None
    match = re.search(r"(\d{12,})", str(value))
    return match.group(1) if match else None


def make_host_key(hostname: object, gaia_source_id: object) -> str:
    if pd.notna(gaia_source_id) and str(gaia_source_id).strip():
        return f"gaia_dr3:{gaia_source_id}"
    return f"name:{str(hostname).strip().lower()}"


def add_first_pass_flags(df: pd.DataFrame) -> pd.DataFrame:
    """Add first-pass triage flags to a target table.

    Computes boolean flags for rocky-candidate, temperate-candidate,
    habitable-zone, transiting, and cool/very-cool host status, plus
    an integer ``atlas_priority_seed`` that sums the key triage criteria.

    Parameters
    ----------
    df : pd.DataFrame
        Target table with ``st_teff``, ``pl_rade``, ``pl_eqt``,
        ``pl_insol``, and ``tran_flag`` columns.

    Returns
    -------
    pd.DataFrame
        Copy of *df* with added flag columns.

    References
    ----------
    Rogers 2015, ApJ 801, 41 (rocky/volatile radius transition).
    Kopparapu et al. 2013, ApJ 765, 131 (insolation HZ boundaries).
    """
    out = df.copy()
    out["is_cool_host"] = out["st_teff"].le(4000).fillna(False)
    out["is_very_cool_host"] = out["st_teff"].le(3500).fillna(False)

    # Modern planetary radius boundaries (separating Earth-like rocky cores from volatile-rich super-Earths)
    out["is_rocky_core"] = out["pl_rade"].between(0.5, 1.5, inclusive="both").fillna(False)
    out["is_super_earth"] = (out["pl_rade"].gt(1.5) & out["pl_rade"].le(1.8)).fillna(False)
    out["is_rocky_candidate"] = out["pl_rade"].between(0.5, 1.8, inclusive="both").fillna(False)

    # Habitable Zone definitions: strict (insolation S_eff) vs wide (equilibrium temperature T_eq)
    out["is_strict_hz"] = out.get("pl_insol", pd.Series(pd.NA, index=out.index)).between(0.25, 1.11, inclusive="both").fillna(False)
    out["is_temperate_wide"] = out["pl_eqt"].between(175, 375, inclusive="both").fillna(False)
    out["is_temperate_candidate"] = out["is_temperate_wide"]

    out["is_transiting"] = out.get("tran_flag", pd.Series(0, index=out.index)).eq(1).fillna(False)
    out["atlas_priority_seed"] = (
        out["is_cool_host"].astype(int)
        + out["is_rocky_candidate"].astype(int)
        + out["is_temperate_candidate"].astype(int)
        + out["is_transiting"].astype(int)
    )
    return out


def prepare_targets(df: pd.DataFrame) -> pd.DataFrame:
    """Prepare a raw target table for the atlas pipeline.

    Extracts Gaia source IDs, constructs host keys, and applies
    first-pass triage flags.

    Parameters
    ----------
    df : pd.DataFrame
        Raw target table from the NASA Exoplanet Archive.

    Returns
    -------
    pd.DataFrame
        Prepared table with ``host_key``, ``gaia_source_id``, and
        all first-pass flag columns.
    """
    out = df.copy()
    if "gaia_source_id" not in out:
        out["gaia_source_id"] = out["gaia_dr3_id"].map(extract_gaia_source_id)
    out["host_key"] = [
        make_host_key(hostname, source_id)
        for hostname, source_id in zip(out["hostname"], out["gaia_source_id"], strict=False)
    ]
    return add_first_pass_flags(out)


def fetch_target_table(query: str = TARGET_QUERY) -> pd.DataFrame:
    return prepare_targets(tap_csv(query))


def load_targets(path: Path = TARGETS_PATH) -> pd.DataFrame:
    return prepare_targets(pd.read_csv(path, dtype={"gaia_source_id": "string"}))
