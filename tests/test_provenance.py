import json

from mdwarf_biosignature_atlas.provenance import (
    ARCHIVE_REFERENCES,
    load_provenance,
    record_dataset,
    record_local_dataset,
)


def test_record_dataset_writes_and_appends(tmp_path):
    provenance_file = tmp_path / "provenance.json"
    output_file = tmp_path / "data.csv"

    record_dataset(
        "nasa_exoplanet_archive",
        output_file,
        row_count=42,
        provenance_path=provenance_file,
    )

    record_dataset(
        "gaia_dr3",
        output_file,
        row_count=7,
        extra={"matched_sources": 5},
        provenance_path=provenance_file,
    )

    record = json.loads(provenance_file.read_text(encoding="utf-8"))

    assert "nasa_exoplanet_archive" in record["datasets"]
    assert record["datasets"]["nasa_exoplanet_archive"]["row_count"] == 42
    assert record["datasets"]["gaia_dr3"]["matched_sources"] == 5
    assert record["datasets"]["nasa_exoplanet_archive"]["url"] == ARCHIVE_REFERENCES[
        "nasa_exoplanet_archive"
    ]["url"]
    assert record["last_updated_utc"]


def test_load_provenance_returns_default_for_missing_file(tmp_path):
    provenance_file = tmp_path / "missing.json"

    record = load_provenance(provenance_file)

    assert record["datasets"] == {}
    assert "atlas_package_version" in record


def test_record_local_dataset_does_not_claim_fresh_fetch(tmp_path):
    provenance_file = tmp_path / "provenance.json"
    output_file = tmp_path / "data.csv"
    output_file.write_text("x\n1\n", encoding="utf-8")

    record_local_dataset(
        "galex_mast",
        output_file,
        row_count=1,
        extra={"hosts_with_matches": 1},
        provenance_path=provenance_file,
    )

    record = json.loads(provenance_file.read_text(encoding="utf-8"))
    entry = record["datasets"]["galex_mast"]

    assert entry["row_count"] == 1
    assert entry["hosts_with_matches"] == 1
    assert entry["provenance_status"] == "recorded_from_existing_local_file"
    assert "recorded_utc" in entry
    assert "fetched_utc" not in entry
    assert entry["local_file_mtime_utc"]
