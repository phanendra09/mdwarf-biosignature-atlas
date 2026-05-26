from __future__ import annotations

import json
import platform
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from mdwarf_biosignature_atlas import __version__


PROVENANCE_PATH = Path("data/provenance.json")


ARCHIVE_REFERENCES = {
    "nasa_exoplanet_archive": {
        "service": "NASA Exoplanet Archive TAP",
        "table": "pscomppars",
        "url": "https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
        "release_note": "rolling planetary systems composite parameters table",
    },
    "gaia_dr3": {
        "service": "Gaia ESA TAP",
        "table": "gaiadr3.gaia_source",
        "url": "https://gea.esac.esa.int/tap-server/tap/sync",
        "release_note": "Gaia Data Release 3 (Gaia Collaboration et al. 2023, A&A 674, A1)",
    },
    "galex_mast": {
        "service": "MAST Catalogs",
        "table": "Galex (GR6/GR7 unified catalog)",
        "url": "https://mast.stsci.edu",
        "release_note": "GALEX final data release (Bianchi et al. 2017, ApJS 230, 24)",
    },
    "tess_mast": {
        "service": "MAST Observations",
        "table": "TESS timeseries (SPOC PDCSAP/SAP light curves)",
        "url": "https://mast.stsci.edu",
        "release_note": "TESS Mission, Ricker et al. 2015, JATIS 1, 014003",
    },
    "gaia_dr3_neighbors": {
        "service": "Gaia ESA TAP",
        "table": "gaiadr3.gaia_source neighbor cone searches",
        "url": "https://gea.esac.esa.int/tap-server/tap/sync",
        "release_note": "Gaia Data Release 3 (Gaia Collaboration et al. 2023, A&A 674, A1)",
    },
}


def _now_utc_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _load(path: Path) -> dict[str, Any]:
    if not path.exists():
        return {
            "atlas_package_version": __version__,
            "platform": platform.platform(),
            "python_version": platform.python_version(),
            "datasets": {},
        }
    return json.loads(path.read_text(encoding="utf-8"))


def _file_mtime_utc(path: Path) -> str | None:
    if not path.exists():
        return None
    return datetime.fromtimestamp(path.stat().st_mtime, timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def record_dataset(
    dataset_key: str,
    output_path: Path | str,
    row_count: int | None = None,
    extra: dict[str, Any] | None = None,
    provenance_path: Path = PROVENANCE_PATH,
) -> dict[str, Any]:
    """Record provenance information for a newly fetched or processed dataset.

    Appends or updates a dataset's metadata record in the centralized
    provenance JSON registry, storing the fetch timestamp, local file path,
    row count, and associated archive reference details (release notes, URL).

    Parameters
    ----------
    dataset_key : str
        Identifier of the archive dataset (must match a key in ``ARCHIVE_REFERENCES``).
    output_path : Path or str
        Local file path where the dataset is stored.
    row_count : int or None, default None
        Total number of rows/records in the saved dataset.
    extra : dict of str to Any or None, default None
        Optional dictionary of additional metadata fields to append to the entry.
    provenance_path : Path, default PROVENANCE_PATH
        Path to the output JSON registry.

    Returns
    -------
    dict of str to Any
        The provenance entry.
    """
    record = _load(provenance_path)
    record["atlas_package_version"] = __version__
    record["last_updated_utc"] = _now_utc_iso()

    entry = {
        "fetched_utc": _now_utc_iso(),
        "output_path": str(Path(output_path).as_posix()),
        "row_count": int(row_count) if row_count is not None else None,
        **ARCHIVE_REFERENCES.get(dataset_key, {}),
    }
    if extra:
        entry.update(extra)
    record["datasets"][dataset_key] = entry

    provenance_path.parent.mkdir(parents=True, exist_ok=True)
    provenance_path.write_text(json.dumps(record, indent=2, sort_keys=True), encoding="utf-8")
    return entry


def record_local_dataset(
    dataset_key: str,
    output_path: Path | str,
    row_count: int | None = None,
    extra: dict[str, Any] | None = None,
    provenance_path: Path = PROVENANCE_PATH,
) -> dict[str, Any]:
    """Record provenance for a raw file that already exists locally.

    This is intentionally distinct from :func:`record_dataset`: it does not claim a
    fresh archive fetch when the original fetch happened before provenance was enabled.
    Computes and records the local file modification time (mtime) for auditability.

    Parameters
    ----------
    dataset_key : str
        Identifier of the archive dataset (must match a key in ``ARCHIVE_REFERENCES``).
    output_path : Path or str
        Local file path.
    row_count : int or None, default None
        Total number of rows/records in the saved dataset.
    extra : dict of str to Any or None, default None
        Optional dictionary of additional metadata fields.
    provenance_path : Path, default PROVENANCE_PATH
        Path to the registry.

    Returns
    -------
    dict of str to Any
        The provenance entry.
    """
    record = _load(provenance_path)
    record["atlas_package_version"] = __version__
    record["last_updated_utc"] = _now_utc_iso()

    path = Path(output_path)
    existing = record["datasets"].get(dataset_key, {})
    entry = {
        **ARCHIVE_REFERENCES.get(dataset_key, {}),
        **existing,
        "output_path": path.as_posix(),
        "row_count": int(row_count) if row_count is not None else None,
        "recorded_utc": _now_utc_iso(),
        "local_file_mtime_utc": _file_mtime_utc(path),
        "provenance_status": (
            "fetched_from_archive_local_metadata_refreshed"
            if existing.get("fetched_utc")
            else "recorded_from_existing_local_file"
        ),
    }
    if extra:
        entry.update(extra)
    record["datasets"][dataset_key] = entry

    provenance_path.parent.mkdir(parents=True, exist_ok=True)
    provenance_path.write_text(json.dumps(record, indent=2, sort_keys=True), encoding="utf-8")
    return entry


def load_provenance(provenance_path: Path = PROVENANCE_PATH) -> dict[str, Any]:
    """Load the full data provenance registry from disk.

    Parameters
    ----------
    provenance_path : Path, default PROVENANCE_PATH
        Path to the provenance JSON file.

    Returns
    -------
    dict of str to Any
        The deserialized provenance registry containing package version,
        system platform, Python version, and individual dataset records.
    """
    return _load(provenance_path)
