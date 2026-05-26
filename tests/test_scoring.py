import pandas as pd

from mdwarf_biosignature_atlas.scoring import build_risk_atlas
from mdwarf_biosignature_atlas.targets import prepare_targets


def test_build_risk_atlas_marks_high_value_false_positive_risk():
    targets = prepare_targets(
        pd.DataFrame(
            {
                "pl_name": ["Demo b"],
                "hostname": ["Demo"],
                "gaia_dr3_id": ["Gaia DR3 123456789012345678"],
                "tic_id": ["TIC 1"],
                "ra": [1.0],
                "dec": [2.0],
                "sy_dist": [10.0],
                "sy_kmag": [7.0],
                "sy_snum": [2],
                "st_teff": [3200.0],
                "pl_rade": [1.1],
            "pl_eqt": [285.0],
            "pl_orbsmax": [0.05],
            "tran_flag": [1],
        }
        )
    )
    gaia = pd.DataFrame(
        {
            "host_key": ["gaia_dr3:123456789012345678"],
            "gaia_source_id": ["123456789012345678"],
            "ruwe": [1.8],
            "non_single_star": [1],
            "duplicated_source": [False],
        }
    )
    galex = pd.DataFrame(
        {
            "host_key": ["gaia_dr3:123456789012345678"],
            "galex_match_count": [1],
            "galex_nuv_mag": [15.0],
            "galex_nuv_flux": [10.0],
            "galex_fuv_mag": [16.0],
            "galex_fuv_flux": [5.0],
        }
    )
    tess = pd.DataFrame(
        {
            "host_key": ["gaia_dr3:123456789012345678"],
            "tic_id": ["TIC duplicate"],
            "tess_activity_status": ["ok"],
            "tess_activity_score": [2],
            "tess_flare_candidate_count": [3],
        }
    )

    atlas = build_risk_atlas(targets, gaia=gaia, galex=galex, tess=tess)

    assert atlas.loc[0, "planet_followup_score"] == 5
    assert "tic_id_x" not in atlas.columns
    assert "galex_uv_orbit_total_proxy_erg_s_cm2" in atlas.columns
    assert atlas.loc[0, "stellar_activity_risk_score"] == 2
    assert bool(atlas.loc[0, "physical_activity_alert"])
    assert atlas.loc[0, "atlas_class"] == "high_value_high_false_positive_risk"


def test_tsm_and_habitable_zone_classification():
    import pytest

    df = pd.DataFrame(
        {
            "pl_name": ["Rocky HZ", "Super Earth HZ"],
            "hostname": ["StarA", "StarB"],
            "gaia_dr3_id": ["Gaia DR3 1", "Gaia DR3 2"],
            "tic_id": ["TIC 1", "TIC 2"],
            "ra": [1.0, 2.0],
            "dec": [3.0, 4.0],
            "sy_dist": [10.0, 15.0],
            "sy_kmag": [8.0, 8.5],
            "sy_snum": [1, 1],
            "st_teff": [3200.0, 3100.0],
            "pl_rade": [1.0, 1.7],    # 1.0 is rocky_core, 1.7 is super_earth
            "pl_eqt": [250.0, 260.0],
            "pl_insol": [0.8, 0.9],   # Both are in strict HZ [0.25, 1.11]
            "st_rad": [0.3, 0.28],
            "pl_bmasse": [pd.NA, 4.2],  # Missing mass for StarA, measured for StarB
            "ruwe": [1.8, 1.0],         # High RUWE for StarA (contamination), normal for StarB
        }
    )

    targets = prepare_targets(df)

    # Verify target-level flags
    assert bool(targets.loc[0, "is_rocky_core"])
    assert not bool(targets.loc[0, "is_super_earth"])
    assert bool(targets.loc[0, "is_strict_hz"])

    assert not bool(targets.loc[1, "is_rocky_core"])
    assert bool(targets.loc[1, "is_super_earth"])
    assert bool(targets.loc[1, "is_strict_hz"])

    # Verify scoring/atlas calculation computes TSM correctly
    atlas = build_risk_atlas(targets)

    assert "planet_tsm" in atlas.columns
    # Check StarA's predicted mass and TSM calculation
    # M_pred = 0.97 * 1.0^1.37 = 0.97
    # scale_factor = 1.15 (radius < 1.5)
    # j_mag = 8.0 + 0.85 = 8.85
    # TSM = 1.15 * 10^(-0.2 * 8.85) * (1.0^3 * 250) / (0.97 * 0.3^2)
    # TSM = 1.15 * 0.0169824 * (250) / (0.0873) = 55.93
    tsm_val = atlas.loc[atlas["pl_name"] == "Rocky HZ", "planet_tsm"].values[0]
    assert tsm_val == pytest.approx(55.93, abs=0.1)

    # Verify that activity and contamination scoring remain disentangled.
    assert "physical_activity_risk_score" in atlas.columns
    assert "observational_contamination_score" in atlas.columns

    # StarA: followup=4, physical_activity=0, contamination=2 (RUWE=1.8)
    row_a = atlas[atlas["pl_name"] == "Rocky HZ"].iloc[0]
    assert row_a["planet_followup_score"] == 4
    assert row_a["physical_activity_risk_score"] == 0
    assert row_a["observational_contamination_score"] == 2
    assert not bool(row_a["physical_activity_alert"])
    assert bool(row_a["observational_contamination_alert"])
    assert row_a["atlas_class"] == "high_value_contaminated_target"
