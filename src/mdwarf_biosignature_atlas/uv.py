from __future__ import annotations

import numpy as np
import pandas as pd


AB_ZEROPOINT_JY = 3631.0
MICROJY_TO_ERG_S_CM2_HZ = 1e-29
PC_CM = 3.0856775814913673e18
AU_CM = 1.495978707e13
C_CM_S = 2.99792458e10
GALEX_FUV_EFF_WAVELENGTH_ANGSTROM = 1538.6
GALEX_NUV_EFF_WAVELENGTH_ANGSTROM = 2315.7
LN10_OVER_2P5 = np.log(10.0) / 2.5


def ab_mag_to_microjy(mag: pd.Series | float) -> pd.Series | float:
    return AB_ZEROPOINT_JY * 1e6 * np.power(10.0, -0.4 * mag)


def magerr_to_flux_relerr(magerr: pd.Series | float) -> pd.Series | float:
    return LN10_OVER_2P5 * magerr


def _coalesced_flux_microjy(df: pd.DataFrame, flux_col: str, mag_col: str) -> pd.Series:
    flux = pd.to_numeric(df.get(flux_col, pd.Series(np.nan, index=df.index)), errors="coerce")
    mag = pd.to_numeric(df.get(mag_col, pd.Series(np.nan, index=df.index)), errors="coerce")
    return flux.fillna(ab_mag_to_microjy(mag))


def _coalesced_flux_err_microjy(
    df: pd.DataFrame,
    flux_col: str,
    fluxerr_col: str,
    mag_col: str,
    magerr_col: str,
) -> pd.Series:
    flux_ujy = _coalesced_flux_microjy(df, flux_col, mag_col)
    direct_err = pd.to_numeric(df.get(fluxerr_col, pd.Series(np.nan, index=df.index)), errors="coerce")
    magerr = pd.to_numeric(df.get(magerr_col, pd.Series(np.nan, index=df.index)), errors="coerce")
    derived_err = flux_ujy * magerr_to_flux_relerr(magerr)
    return direct_err.fillna(derived_err)


def flux_density_at_orbit_erg_s_cm2_hz(
    flux_microjy: pd.Series,
    distance_pc: pd.Series,
    orbit_au: pd.Series,
) -> pd.Series:
    """Scale observed GALEX flux density to the planet's orbital distance.

    Converts the Earth-received spectral flux density to the flux density
    a planet would receive at its orbit, using the inverse-square law:

        F_orbit = F_Earth × (d_pc / a_AU)²

    where the distance and orbit are converted to cm for CGS output.

    Parameters
    ----------
    flux_microjy : pd.Series
        Observed flux density in micro-Jansky.
    distance_pc : pd.Series
        System distance in parsecs.
    orbit_au : pd.Series
        Planet orbital semi-major axis in AU.

    Returns
    -------
    pd.Series
        Flux density at the planet orbit in erg s⁻¹ cm⁻² Hz⁻¹.

    References
    ----------
    Bianchi et al. 2017, ApJS 230, 24 (GALEX catalog).
    """
    flux_density_earth = pd.to_numeric(flux_microjy, errors="coerce") * MICROJY_TO_ERG_S_CM2_HZ
    distance_cm = pd.to_numeric(distance_pc, errors="coerce") * PC_CM
    orbit_cm = pd.to_numeric(orbit_au, errors="coerce") * AU_CM
    scale = np.square(distance_cm / orbit_cm)
    return flux_density_earth * scale


def nu_fnu_erg_s_cm2(flux_density_erg_s_cm2_hz: pd.Series, wavelength_angstrom: float) -> pd.Series:
    frequency_hz = C_CM_S / (wavelength_angstrom * 1e-8)
    return flux_density_erg_s_cm2_hz * frequency_hz


def relative_uv_exposure_score(total_orbit_flux: pd.Series, fuv_orbit_flux: pd.Series) -> pd.Series:
    total = pd.to_numeric(total_orbit_flux, errors="coerce")
    fuv = pd.to_numeric(fuv_orbit_flux, errors="coerce")
    score = pd.Series(0, index=total.index, dtype="int64")
    valid = total.dropna()
    if valid.empty:
        return score

    q75 = valid.quantile(0.75)
    q90 = valid.quantile(0.90)
    score += total.notna().astype(int)
    score += total.ge(q75).fillna(False).astype(int)
    score += total.ge(q90).fillna(False).astype(int)
    score += fuv.notna().astype(int)
    return score.clip(upper=4)


def _abs_or_max(df: pd.DataFrame, primary: str, secondary: str) -> pd.Series:
    a = pd.to_numeric(df.get(primary, pd.Series(np.nan, index=df.index)), errors="coerce").abs()
    b = pd.to_numeric(df.get(secondary, pd.Series(np.nan, index=df.index)), errors="coerce").abs()
    return pd.concat([a, b], axis=1).max(axis=1)


def _orbit_flux_relerr(
    flux_ujy: pd.Series,
    flux_err_ujy: pd.Series,
    distance_pc: pd.Series,
    distance_err_pc: pd.Series,
    orbit_au: pd.Series,
    orbit_err_au: pd.Series,
) -> pd.Series:
    flux_term = (pd.to_numeric(flux_err_ujy, errors="coerce") / pd.to_numeric(flux_ujy, errors="coerce")) ** 2
    dist_term = (
        2 * pd.to_numeric(distance_err_pc, errors="coerce") / pd.to_numeric(distance_pc, errors="coerce")
    ) ** 2
    orbit_term = (
        2 * pd.to_numeric(orbit_err_au, errors="coerce") / pd.to_numeric(orbit_au, errors="coerce")
    ) ** 2
    return np.sqrt(flux_term.fillna(0) + dist_term.fillna(0) + orbit_term.fillna(0))


def add_uv_flux_metrics(df: pd.DataFrame) -> pd.DataFrame:
    """Compute physical UV flux metrics and exposure scores.

    Adds GALEX NUV and FUV flux densities (coalesced from flux or
    magnitude columns), projects them to the planet's orbital distance,
    computes ν·F_ν energy proxies, propagates uncertainties through the
    inverse-square-law chain, and assigns a relative UV exposure score.

    Parameters
    ----------
    df : pd.DataFrame
        Atlas DataFrame with GALEX match columns, ``sy_dist``,
        ``pl_orbsmax``, and their error columns.

    Returns
    -------
    pd.DataFrame
        Copy of *df* with added columns including
        ``galex_uv_orbit_total_proxy_erg_s_cm2``,
        ``stellar_uv_exposure_score``, and uncertainty columns.

    References
    ----------
    Oke & Gunn 1983, ApJ 266, 713 (AB magnitude system).
    Bianchi et al. 2017, ApJS 230, 24 (GALEX catalog).
    """
    out = df.copy()
    out["galex_nuv_flux_ujy"] = _coalesced_flux_microjy(out, "galex_nuv_flux", "galex_nuv_mag")
    out["galex_fuv_flux_ujy"] = _coalesced_flux_microjy(out, "galex_fuv_flux", "galex_fuv_mag")
    out["galex_nuv_flux_ujy_err"] = _coalesced_flux_err_microjy(
        out, "galex_nuv_flux", "galex_nuv_fluxerr", "galex_nuv_mag", "galex_nuv_magerr"
    )
    out["galex_fuv_flux_ujy_err"] = _coalesced_flux_err_microjy(
        out, "galex_fuv_flux", "galex_fuv_fluxerr", "galex_fuv_mag", "galex_fuv_magerr"
    )

    distance_err = _abs_or_max(out, "sy_disterr1", "sy_disterr2")
    orbit_err = _abs_or_max(out, "pl_orbsmaxerr1", "pl_orbsmaxerr2")

    out["galex_nuv_fnu_orbit_erg_s_cm2_hz"] = flux_density_at_orbit_erg_s_cm2_hz(
        out["galex_nuv_flux_ujy"],
        out["sy_dist"],
        out["pl_orbsmax"],
    )
    out["galex_fuv_fnu_orbit_erg_s_cm2_hz"] = flux_density_at_orbit_erg_s_cm2_hz(
        out["galex_fuv_flux_ujy"],
        out["sy_dist"],
        out["pl_orbsmax"],
    )
    out["galex_nuv_nu_fnu_orbit_erg_s_cm2"] = nu_fnu_erg_s_cm2(
        out["galex_nuv_fnu_orbit_erg_s_cm2_hz"],
        GALEX_NUV_EFF_WAVELENGTH_ANGSTROM,
    )
    out["galex_fuv_nu_fnu_orbit_erg_s_cm2"] = nu_fnu_erg_s_cm2(
        out["galex_fuv_fnu_orbit_erg_s_cm2_hz"],
        GALEX_FUV_EFF_WAVELENGTH_ANGSTROM,
    )

    nuv_relerr = _orbit_flux_relerr(
        out["galex_nuv_flux_ujy"],
        out["galex_nuv_flux_ujy_err"],
        out["sy_dist"],
        distance_err,
        out["pl_orbsmax"],
        orbit_err,
    )
    fuv_relerr = _orbit_flux_relerr(
        out["galex_fuv_flux_ujy"],
        out["galex_fuv_flux_ujy_err"],
        out["sy_dist"],
        distance_err,
        out["pl_orbsmax"],
        orbit_err,
    )
    out["galex_nuv_nu_fnu_orbit_relerr"] = nuv_relerr
    out["galex_fuv_nu_fnu_orbit_relerr"] = fuv_relerr
    out["galex_nuv_nu_fnu_orbit_err_erg_s_cm2"] = (
        out["galex_nuv_nu_fnu_orbit_erg_s_cm2"].abs() * nuv_relerr
    )
    out["galex_fuv_nu_fnu_orbit_err_erg_s_cm2"] = (
        out["galex_fuv_nu_fnu_orbit_erg_s_cm2"].abs() * fuv_relerr
    )

    out["galex_uv_orbit_total_proxy_erg_s_cm2"] = out[
        ["galex_nuv_nu_fnu_orbit_erg_s_cm2", "galex_fuv_nu_fnu_orbit_erg_s_cm2"]
    ].sum(axis=1, min_count=1)
    out["galex_uv_orbit_total_proxy_err_erg_s_cm2"] = np.sqrt(
        out["galex_nuv_nu_fnu_orbit_err_erg_s_cm2"].fillna(0) ** 2
        + out["galex_fuv_nu_fnu_orbit_err_erg_s_cm2"].fillna(0) ** 2
    )
    out["galex_fuv_to_nuv_orbit_proxy_ratio"] = (
        out["galex_fuv_nu_fnu_orbit_erg_s_cm2"] / out["galex_nuv_nu_fnu_orbit_erg_s_cm2"]
    )
    out["galex_fuv_to_nuv_orbit_proxy_ratio_err"] = out["galex_fuv_to_nuv_orbit_proxy_ratio"].abs() * np.sqrt(
        nuv_relerr.fillna(0) ** 2 + fuv_relerr.fillna(0) ** 2
    )
    positive = out["galex_uv_orbit_total_proxy_erg_s_cm2"].gt(0)
    out["galex_uv_orbit_total_proxy_log10"] = np.where(
        positive,
        np.log10(out["galex_uv_orbit_total_proxy_erg_s_cm2"]),
        np.nan,
    )
    out["stellar_uv_exposure_score"] = relative_uv_exposure_score(
        out["galex_uv_orbit_total_proxy_erg_s_cm2"],
        out["galex_fuv_nu_fnu_orbit_erg_s_cm2"],
    )
    return out
