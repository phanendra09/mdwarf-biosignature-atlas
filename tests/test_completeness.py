import pandas as pd

from mdwarf_biosignature_atlas.completeness import (
    compute_sample_completeness,
    render_completeness_markdown,
)


def _atlas() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "host_key": ["a", "a", "b", "c"],
            "planet_followup_score": [4, 5, 3, 4],
            "is_very_cool_host": [True, True, False, True],
            "galex_queried": [True, True, False, True],
            "nuv_detected": [True, True, False, False],
            "fuv_detected": [True, True, False, False],
            "tess_activity_status": ["ok", "ok", "not_queried", "error:Foo"],
            "gaia_source_id": ["1", "1", "2", pd.NA],
            "sy_dist": [10.0, 10.0, 20.0, pd.NA],
            "pl_orbsmax": [0.05, 0.05, 0.1, pd.NA],
            "galex_uv_orbit_total_proxy_erg_s_cm2": [1e-12, 1e-12, pd.NA, pd.NA],
        }
    )


def test_compute_sample_completeness_counts_unique_hosts():
    table = compute_sample_completeness(_atlas())

    unique = table[table["metric"] == "unique_hosts"].iloc[0]
    assert int(unique["count"]) == 3

    galex_queried = table[table["metric"] == "hosts_queried"].iloc[0]
    assert int(galex_queried["count"]) == 2  # b is not queried; a is one host (deduped)

    tess_usable = table[table["metric"] == "hosts_with_usable_lc"].iloc[0]
    assert int(tess_usable["count"]) == 1
    assert int(tess_usable["denominator"]) == 2


def test_compute_sample_completeness_handles_empty():
    out = compute_sample_completeness(pd.DataFrame())
    assert out.empty


def test_render_completeness_markdown_returns_table_string():
    text = render_completeness_markdown(compute_sample_completeness(_atlas()))

    assert text.startswith("| Category | Metric |")
    assert "unique_hosts" in text
