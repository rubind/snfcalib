#!/usr/bin/env python3
"""
Atmospheric Differential Refraction (ADR) vs wavelength and zenith angle
for Maunakea-like conditions.

Model summary
-------------
- Refractivity model: standard dry-air dispersion (Bönsch & Potulski 1998 form)
  n(λ) - 1 = 1e-8 * [ 8342.13 + 2406030/(130 - σ^2) + 15997/(38.9 - σ^2) ],
  where σ = 1/λ with λ in microns.

- Density scaling to site conditions: ∝ P_dry / T
  with P_dry = P - e, e = RH * e_s(T), and e_s from Buck (1981) saturation vapor pressure over water.
  (This captures the leading effect that humid air is slightly less refractive.)

- ADR relative to a reference wavelength λ_ref:
  ΔR(λ) ≈ [ n(λ) - n(λ_ref) ] * tan(z)   (radians)
  Output is returned in arcseconds.

Notes
-----
- This is accurate to the ~mas level for most optical work; for sub-mas or
  full metrology, consider the full Ciddor (1996/1999) formulation with CO2.
- Refraction is along the parallactic angle on-sky; this gives the magnitude.
"""

import math
from typing import Iterable, Union

ArcsecPerRad = 206264.80624709636

def n_standard_dry_air(lam_um: float) -> float:
    """
    Refractive index of standard dry air at STP as a function of wavelength.
    Uses Bönsch & Potulski (1998)-style three-term formula (valid ~0.2–1.7 µm).
    Returns n (dimensionless).
    """
    sigma = 1.0 / lam_um  # wavenumber in µm^-1
    # Refractivity in 1e-8 units, then convert to (n - 1)
    refr_1e8 = 8342.13 + 2406030.0 / (130.0 - sigma**2) + 15997.0 / (38.9 - sigma**2)
    return 1.0 + refr_1e8 * 1e-8

def buck_es_hPa(T_C: float) -> float:
    """
    Saturation vapor pressure over water (hPa) — Buck (1981) equation (common in astro met).
    Good from ~ -20 to +50 C for our purposes.
    """
    return 6.1121 * math.exp((18.678 - T_C/234.5) * (T_C / (257.14 + T_C)))

def refractivity_scale(P_Pa: float, T_K: float, RH: float) -> float:
    """
    Scale factor to go from STP dry-air refractivity to site conditions.
    We approximate (n-1) ∝ P_dry / T with P_dry = P - e and e = RH * e_s(T).
    """
    # Convert pressure to hPa for vapor pressure calculation
    P_hPa = P_Pa / 100.0
    T_C = T_K - 273.15
    es = buck_es_hPa(T_C)          # hPa
    e = RH * es                    # hPa
    P_dry_hPa = max(P_hPa - e, 0.0)
    # STP reference: 1013.25 hPa and 288.15 K
    return (P_dry_hPa / 1013.25) * (288.15 / T_K)

def n_air(P_Pa: float, T_K: float, RH: float, lam_um: float) -> float:
    """
    Site- and humidity-scaled refractive index of air.
    Uses dry-air dispersion with a density scale using P_dry/T.
    """
    n_std = n_standard_dry_air(lam_um)
    # At STP, (n_std - 1) is the refractivity; scale by density factor
    scale = refractivity_scale(P_Pa, T_K, RH)
    return 1.0 + (n_std - 1.0) * scale

def adr_arcsec(
    wavelengths_nm: Union[Iterable[float], float],
    z_deg: float,
    lam_ref_nm: float = 500.0,
    P_Pa: float = 61600.0,   # ~616 hPa typical at Maunakea summit (~4205 m)
    T_K: float = 273.15,     # ~0 °C typical night
    RH: float = 0.30         # 30% relative humidity
):
    """
    Compute ADR(λ) = [n(λ) - n(λ_ref)] * tan(z) in arcseconds.

    Parameters
    ----------
    wavelengths_nm : float or iterable of float
        Wavelength(s) in nanometers.
    z_deg : float
        Zenith angle in degrees.
    lam_ref_nm : float, optional
        Reference wavelength (nm) to which differential refraction is computed.
    P_Pa : float, optional
        Ambient pressure in Pascals.
    T_K : float, optional
        Ambient temperature in Kelvin.
    RH : float, optional
        Relative humidity (0–1).

    Returns
    -------
    float or list[float]
        Differential refraction at each wavelength, in arcseconds.
        Positive value means greater refraction at λ than at λ_ref (i.e., bluer
        wavelengths refract more, so ΔR typically negative for redder λ
        when λ_ref is in the blue).
    """
    def _adr_one(l_nm: float) -> float:
        lam_um = l_nm * 1e-3
        lam_ref_um = lam_ref_nm * 1e-3
        n_l = n_air(P_Pa, T_K, RH, lam_um)
        n_ref = n_air(P_Pa, T_K, RH, lam_ref_um)
        z_rad = math.radians(z_deg)
        dR_rad = (n_l - n_ref) * math.tan(z_rad)
        return dR_rad * ArcsecPerRad

    if isinstance(wavelengths_nm, (list, tuple)):
        return [_adr_one(l) for l in wavelengths_nm]
    else:
        return _adr_one(float(wavelengths_nm))

# ----------------------- #
# Example usage / sanity  #
# ----------------------- #
if __name__ == "__main__":
    # Example: ADR relative to 500 nm at z = 45° across 350–1000 nm
    z = 30.0
    lam_ref = 620.0
    P = 61600.0
    T = 273.15
    RH = 0.30

    sample_waves_nm = [330, 350, 400, 500, 700, 900, 950, 1000]
    adr_vals = adr_arcsec(sample_waves_nm, z, lam_ref_nm=lam_ref, P_Pa=P, T_K=T, RH=RH)

    print(f"Maunakea-like ADR relative to {lam_ref:.0f} nm at z={z}° (P={P/100:.1f} hPa, T={T:.2f} K, RH={RH:.0%})")
    for lam, dR in zip(sample_waves_nm, adr_vals):
        print(f"  λ = {lam:4.0f} nm : ΔR = {dR:+8.3f} arcsec")
