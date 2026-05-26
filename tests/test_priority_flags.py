import pandas as pd

from mdwarf_biosignature_atlas.targets import add_first_pass_flags, extract_gaia_source_id


def test_add_first_pass_flags_marks_rocky_temperate_cool_hosts():
    df = pd.DataFrame(
        {
            "st_teff": [3200, 5100],
            "pl_rade": [1.2, 2.5],
            "pl_eqt": [290, 600],
            "tran_flag": [1, 0],
        }
    )

    out = add_first_pass_flags(df)

    assert out.loc[0, "atlas_priority_seed"] == 4
    assert out.loc[1, "atlas_priority_seed"] == 0


def test_extract_gaia_source_id_from_archive_label():
    assert extract_gaia_source_id("Gaia DR3 2528453161326406016") == "2528453161326406016"
    assert extract_gaia_source_id(None) is None
