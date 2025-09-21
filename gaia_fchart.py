#!/usr/bin/env python3
"""
gaia_fchart.py
---------------
Generate a simulated reference image ("finding chart") from Gaia DR3 stars.

This is a modern Python update of older USNO/IDL-based finding-chart scripts.
It queries Gaia DR3 around a target position, renders a synthetic image with a
Gaussian PSF, and writes both a PNG image and a FITS star catalog (and optional
FITS image) with WCS.

Features
- Gaia DR3 cone search (astroquery.gaia)
- Star rendering with a circular Gaussian PSF (vectorized)
- Magnitude-to-counts using a configurable zeropoint (default 23.0 => 1 count)
- Output PNG (and optional FITS image), plus FITS table with (x, y, RA, Dec, Gmag)
- North-up, East-left by default; optional rotation.
- Clean dependency stack: numpy, astropy, matplotlib; astroquery for Gaia.

Example
-------
python gaia_fchart.py --ra 150.1149 --dec 2.2058 --fov-arcmin 10 \
    --pixscale 0.4 --fwhm 2.0 --mag-min 8 --mag-max 20 \
    --zeropoint 23.0 --output-prefix SN2025abc

This writes:
  SN2025abc_fchart.png
  SN2025abc_sources.fits
  (optional) SN2025abc_sim.fits if --write-fits is set

Notes
-----
- Zeropoint convention: counts = 10**(-(mag - zeropoint)/2.5). With zeropoint=23,
  a 23rd-mag star produces ~1 count in the rendered peak normalization.
- The synthetic image is unitless "counts". Scale zeropoint or add exposure-time
  if you want physically meaningful numbers.
- By default we render all Gaia sources in the mag range [mag_min, mag_max].

Author: ChatGPT (Python update for David Rubin)
"""

import argparse
import math
import sys
import warnings
from dataclasses import dataclass
from typing import Tuple

import numpy as np
from astropy.table import Table
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
from astropy.coordinates import SkyCoord
import astropy.units as u
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# We import astroquery lazily inside the query function to keep import-time fast
# (and so the script can still be imported for testing without astroquery installed).


@dataclass
class Config:
    ra: float
    dec: float
    fov_arcmin: float
    pixscale: float          # arcsec / pixel
    fwhm: float              # PSF FWHM in arcsec
    zeropoint: float         # mag -> counts conversion
    mag_min: float
    mag_max: float
    output_prefix: str
    rotate_deg: float        # rotation of the image; 0 = North up, East left
    write_fits_image: bool
    gaia_band: str           # 'phot_g_mean_mag', 'phot_bp_mean_mag', or 'phot_rp_mean_mag'
    epoch: float             # epoch for RA/Dec (affects WCS CRVAL if you ever propagate PM; we don't by default)
    padding_psf_sigma: float # how many sigmas to pad the stamp grid when drawing stars to avoid truncation


def parse_args() -> Config:
    p = argparse.ArgumentParser(
        description="Generate a simulated reference image from Gaia DR3 stars."
    )
    p.add_argument("--ra", type=float, required=True, help="Target RA (deg, ICRS)")
    p.add_argument("--dec", type=float, required=True, help="Target Dec (deg, ICRS)")
    p.add_argument("--fov-arcmin", type=float, default=10.0, help="Field of view (full width) in arcmin (default: 10)")
    p.add_argument("--pixscale", type=float, default=0.4, help="Pixel scale (arcsec/pix), default 0.4")
    p.add_argument("--fwhm", type=float, default=2.0, help="PSF FWHM in arcsec (default: 2.0)")
    p.add_argument("--zeropoint", type=float, default=23.0, help="Magnitude zeropoint for counts (default: 23.0)")
    p.add_argument("--mag-min", type=float, default=8.0, help="Minimum Gaia magnitude to include (bright limit), default 8")
    p.add_argument("--mag-max", type=float, default=21.0, help="Maximum Gaia magnitude to include (faint limit), default 21")
    p.add_argument("--output-prefix", type=str, default="fchart", help="Prefix for outputs (default: fchart)")
    p.add_argument("--rotate-deg", type=float, default=0.0, help="Rotation angle (deg). 0: North up, East left (default)")
    p.add_argument("--write-fits", action="store_true", help="Also write a FITS image with WCS")
    p.add_argument("--gaia-band", type=str, default="phot_g_mean_mag",
                   choices=["phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag"],
                   help="Gaia band to use for brightness (default: phot_g_mean_mag)")
    p.add_argument("--epoch", type=float, default=2016.0, help="Epoch for WCS CRVAL (default: 2016.0)")
    p.add_argument("--padding-sigma", type=float, default=4.0, help="PSF padding in sigma when stamping (default: 4)")
    args = p.parse_args()

    return Config(
        ra=args.ra,
        dec=args.dec,
        fov_arcmin=args.fov_arcmin,
        pixscale=args.pixscale,
        fwhm=args.fwhm,
        zeropoint=args.zeropoint,
        mag_min=args.mag_min,
        mag_max=args.mag_max,
        output_prefix=args.output_prefix,
        rotate_deg=args.rotate_deg,
        write_fits_image=args.write_fits,
        gaia_band=args.gaia_band,
        epoch=args.epoch,
        padding_psf_sigma=args.padding_sigma,
    )


def query_gaia(ra: float, dec: float, fov_arcmin: float, band: str) -> Table:
    """Query Gaia DR3 around (ra, dec) with a radius that fully covers the FOV diagonal."""
    # Diagonal of a square FOV:
    radius_arcmin = math.sqrt(2) * (fov_arcmin / 2.0)
    # pad by ~10% to avoid edge losses
    radius_arcmin *= 1.1

    try:
        from astroquery.gaia import Gaia
    except Exception as e:
        raise RuntimeError(
            "astroquery.gaia is required to query Gaia. Please install astroquery.\n"
            "  pip install astroquery"
        ) from e

    Gaia.MAIN_GAIA_TABLE = "gaiadr3.gaia_source"

    coord = SkyCoord(ra=ra*u.deg, dec=dec*u.deg, frame="icrs")
    radius = (radius_arcmin * u.arcmin).to(u.deg)

    cols = ["source_id", "ra", "dec",
            "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag",
            "pmra", "pmdec", "parallax"]
    # ADQL cone search:
    query = f"""
    SELECT {", ".join(cols)}
    FROM gaiadr3.gaia_source
    WHERE 1=CONTAINS(
      POINT('ICRS', ra, dec),
      CIRCLE('ICRS', {coord.ra.deg}, {coord.dec.deg}, {radius.value})
    )
    AND {band} IS NOT NULL
    """
    job = Gaia.launch_job_async(query)
    tbl = job.get_results()
    return tbl


def mag_to_counts(mag: np.ndarray, zeropoint: float) -> np.ndarray:
    """Convert magnitudes to relative counts with a simple zeropoint relation."""
    return 10.0 ** (-(mag - zeropoint) / 2.5)


def build_wcs(ra: float, dec: float, pixscale: float, npix: int, rotate_deg: float, epoch: float) -> WCS:
    """Create a TAN WCS centered at (ra, dec), North up/East left by default, with optional rotation."""
    # Pixel scale in deg/pix (CD units are deg/pix)
    scale = pixscale / 3600.0
    theta = np.deg2rad(rotate_deg)

    # Default CD for North up, East left:
    #   dRA/dx = -scale, dDec/dy = scale, off-diagonal zero
    cd11 = -scale * np.cos(theta)
    cd12 =  scale * np.sin(theta)
    cd21 =  scale * np.sin(theta)
    cd22 =  scale * np.cos(theta)

    w = WCS(naxis=2)
    w.wcs.crpix = [(npix + 1) / 2.0, (npix + 1) / 2.0]
    w.wcs.cd = np.array([[cd11, cd12],
                         [cd21, cd22]])
    w.wcs.crval = [ra, dec]
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    w.wcs.equinox = 2000.0
    w.wcs.set_pv([(2, 1, 45.0)])  # standard TAN default
    # Record epoch (informational)
    w.wcs.radesys = "ICRS"
    return w


def image_geometry(fov_arcmin: float, pixscale: float) -> int:
    """Number of pixels on a side given FOV and pixel scale."""
    fov_arcsec = fov_arcmin * 60.0
    npix = int(np.ceil(fov_arcsec / pixscale))
    # enforce odd so CRPIX lands on a pixel center
    if npix % 2 == 0:
        npix += 1
    return npix


def render_gaussian_psf(image: np.ndarray, x: np.ndarray, y: np.ndarray, flux: np.ndarray,
                        fwhm_arcsec: float, pixscale: float, padding_sigma: float = 4.0) -> None:
    """Render circular Gaussian PSFs for sources at (x, y) with 'flux' into 'image' in-place.

    x, y are in pixel coordinates (1-indexed consistent with FITS/WCS convention is OK; we convert to 0-index).
    """
    sigma_pix = (fwhm_arcsec / (2.354820045)) / pixscale  # sigma in pixels
    if sigma_pix <= 0:
        return

    ny, nx = image.shape
    pad = int(max(2, np.ceil(padding_sigma * sigma_pix)))

    # Convert to 0-index pixel coordinates
    x0 = x - 1.0
    y0 = y - 1.0

    for xi, yi, fi in zip(x0, y0, flux):
        if not np.isfinite(fi) or fi <= 0:
            continue

        xmin = int(max(0, np.floor(xi - pad)))
        xmax = int(min(nx - 1, np.ceil(xi + pad)))
        ymin = int(max(0, np.floor(yi - pad)))
        ymax = int(min(ny - 1, np.ceil(yi + pad)))
        if xmax < xmin or ymax < ymin:
            continue

        xs = np.arange(xmin, xmax + 1)
        ys = np.arange(ymin, ymax + 1)
        XX, YY = np.meshgrid(xs, ys)
        rsq = (XX - xi) ** 2 + (YY - yi) ** 2
        stamp = fi * np.exp(-0.5 * rsq / (sigma_pix ** 2))
        image[ymin:ymax+1, xmin:xmax+1] += stamp


def main(cfg: Config) -> int:
    # Geometry
    npix = image_geometry(cfg.fov_arcmin, cfg.pixscale)
    img = np.zeros((npix, npix), dtype=np.float32)

    # WCS
    wcs = build_wcs(cfg.ra, cfg.dec, cfg.pixscale, npix, cfg.rotate_deg, cfg.epoch)

    # Query Gaia
    tbl = query_gaia(cfg.ra, cfg.dec, cfg.fov_arcmin, cfg.gaia_band)
    print("tbl", tbl)

    # Filter magnitude range
    m = tbl[cfg.gaia_band]
    keep = np.isfinite(m) & (m >= cfg.mag_min) & (m <= cfg.mag_max)
    tbl = tbl[keep]
    
    # Convert RA/Dec -> pixel coords
    world = np.vstack([np.array(tbl["ra"]), np.array(tbl["dec"])]).T
    print(world)
    # wcs.all_world2pix expects degrees, returns 1-indexed pixel coords by default if origin=1
    pix = wcs.all_world2pix(world, 1)
    xp = pix[:, 0]
    yp = pix[:, 1]

    # Keep only sources whose center lands within a padded image box
    # (we still draw partially off-edge stars via padding in render step)
    inside = (xp > -50) & (xp < (npix + 50)) & (yp > -50) & (yp < (npix + 50))
    tbl = tbl[inside]
    xp = xp[inside]
    yp = yp[inside]
    mags = tbl[cfg.gaia_band]

    # Convert magnitudes to counts
    flux = mag_to_counts(np.array(mags), cfg.zeropoint)

    # Render
    render_gaussian_psf(img, xp, yp, flux, cfg.fwhm, cfg.pixscale, cfg.padding_psf_sigma)
    
    # Stretch for display
    vmin = np.percentile(img, 5)
    vmax = np.percentile(img, 99.5) if np.any(img > 0) else 1.0

    # Plot
    fig = plt.figure(figsize=(6, 6), dpi=170)
    ax = plt.gca()
    im = ax.imshow(img, origin="lower", vmin=vmin, vmax=vmax)
    ax.set_title(f"Gaia DR3 Simulated Reference\nRA={cfg.ra:.6f}  Dec={cfg.dec:.6f}  FOV={cfg.fov_arcmin:.1f}'  pix={cfg.pixscale:.3f}\"")
    # Axis ticks in arcseconds relative to center
    # build tick labels using WCS world coords -> pixel offsets
    npix_half = (npix - 1) / 2.0
    # Choose 8 ticks across
    nticks = 8
    xticks = np.linspace(0, npix - 1, nticks)
    yticks = np.linspace(0, npix - 1, nticks)
    ax.set_xticks(xticks)
    ax.set_yticks(yticks)
    # convert to arcsec offset from center
    xlabels = (xticks - npix_half) * cfg.pixscale
    ylabels = (yticks - npix_half) * cfg.pixscale
    ax.set_xticklabels([f"{x:.0f}\"" for x in xlabels])
    ax.set_yticklabels([f"{y:.0f}\"" for y in ylabels])
    ax.set_xlabel("ΔRA (arcsec; East←)")
    ax.set_ylabel("ΔDec (arcsec; North↑)")

    # North/East arrows
    # Place at 10% in from lower-left
    arr_len = 0.1 * npix
    ax.arrow(0.12*npix, 0.12*npix, 0, arr_len, head_width=0.02*npix, head_length=0.03*npix, length_includes_head=True)
    ax.text(0.12*npix, 0.12*npix + arr_len + 0.02*npix, "N", ha="center", va="bottom")
    ax.arrow(0.12*npix, 0.12*npix, -arr_len, 0, head_width=0.02*npix, head_length=0.03*npix, length_includes_head=True)
    ax.text(0.12*npix - arr_len - 0.02*npix, 0.12*npix, "E", ha="right", va="center")

    png = f"{cfg.output_prefix}_fchart.png"
    fig.tight_layout()
    fig.savefig(png, bbox_inches="tight")
    plt.close(fig)

    # Write source table (FITS) with x,y, RA, Dec, mag
    out_tbl = Table()
    out_tbl["source_id"] = tbl["SOURCE_ID"]
    out_tbl["ra"] = np.array(tbl["ra"], dtype=float)
    out_tbl["dec"] = np.array(tbl["dec"], dtype=float)
    out_tbl["x"] = np.array(xp, dtype=float)
    out_tbl["y"] = np.array(yp, dtype=float)
    out_tbl["mag"] = np.array(mags, dtype=float)
    out_tbl.meta["GAIABAND"] = cfg.gaia_band
    out_tbl.meta["ZEROPT"] = cfg.zeropoint
    out_tbl.meta["PIXSCALE"] = cfg.pixscale
    out_tbl.meta["FWHM"] = cfg.fwhm
    out_tbl.meta["EPOCH"] = cfg.epoch
    out_tbl.write(f"{cfg.output_prefix}_sources.fits", overwrite=True)

    # Optional FITS image with WCS
    if cfg.write_fits_image:
        h = wcs.to_header()
        h["BUNIT"] = "counts"
        h["COMMENT"] = "Simulated reference from Gaia DR3"
        fits.PrimaryHDU(data=img.astype(np.float32), header=h).writeto(f"{cfg.output_prefix}_sim.fits", overwrite=True)

    print(f"Wrote {png}")
    print(f"Wrote {cfg.output_prefix}_sources.fits")
    if cfg.write_fits_image:
        print(f"Wrote {cfg.output_prefix}_sim.fits")
    return 0


if __name__ == "__main__":
    cfg = parse_args()
    try:
        sys.exit(main(cfg))
    except Exception as e:
        print(f"ERROR: {e}", file=sys.stderr)
        sys.exit(1)
