"""
@file    slice.py
         One DCP slice: one galaxy. Takes the raw Legacy Surveys viewer cutouts (bytes, as the work function
         fetched them) and the slice datum, makes per-band maps as tools_prep.py does, runs the CAAPR-equivalent
         photometry and returns JSON-ready results with AB magnitudes and the Galactic extinction applied.
@author  Dan Desjardins, with Claude
@date    2026-12-08
"""
import io
import time

import numpy as np
from astropy.io import fits

from .pipeline import Band, measure_galaxy

# band: (cutout, plane, beam FWHM arcsec, calib error, consider_aperture, AB zero point of the map unit,
#        A_band / E(B-V)); zero points: nanomaggy 22.5 AB; unWISE Vega nanomaggy 22.5 + Vega-to-AB offset;
#        GALEX count rate (Morrissey et al. 2007). Extinction coefficients: Legacy Surveys DR10 (SFD scale) for
#        grz and WISE, Wyder et al. 2007 for GALEX.
BANDS = {
    'GALEX_FUV': ('galex', 1, 4.3, 0.045, True, 18.82, 8.24),
    'GALEX_NUV': ('galex', 0, 5.3, 0.027, True, 20.08, 8.20),
    'DECaLS_g': ('grz', 0, 1.5, 0.01, True, 22.5, 3.214),
    'DECaLS_r': ('grz', 1, 1.5, 0.01, True, 22.5, 2.165),
    'DECaLS_z': ('grz', 2, 1.5, 0.01, True, 22.5, 1.211),
    'WISE_3.4': ('w12', 0, 6.1, 0.029, True, 22.5 + 2.699, 0.184),
    'WISE_4.6': ('w12', 1, 6.4, 0.034, True, 22.5 + 3.339, 0.113),
    'WISE_12': ('w34', 0, 6.5, 0.046, False, 22.5 + 5.174, 0.0241),
    'WISE_22': ('w34', 1, 12.0, 0.056, False, 22.5 + 6.620, 0.00910),
}
NATIVE_GRZ = 0.262
# The order in which seeded, serial CAAPR (Python 2.7) visits these bands: its band dictionary's iteration order
# for these names (measured on the reference VM). The random stream is consumed band by band in this order.
CAAPR_BAND_ORDER = ['WISE_3.4', 'WISE_22', 'DECaLS_z', 'WISE_4.6', 'GALEX_FUV', 'DECaLS_r', 'GALEX_NUV', 'WISE_12',
                    'DECaLS_g']


def maps_from_cutouts(cutouts, grz_pixscale):
    """cutouts: {'grz'|'w12'|'w34'|'galex': FITS bytes} -> {band: (image, header)}, units per pixel, zeros NaN."""
    maps = {}
    for band, (f, plane, *_rest) in BANDS.items():
        if f not in cutouts:
            continue
        with fits.open(io.BytesIO(cutouts[f])) as h:
            cube, hdr = h[0].data.astype(np.float64), h[0].header
        img = cube[plane].copy()
        img[img == 0] = np.nan
        if np.isnan(img).all():
            continue
        if f == 'grz':
            img *= (grz_pixscale / NATIVE_GRZ) ** 2
        h2 = fits.Header()
        for k in ('CTYPE1', 'CTYPE2', 'CRVAL1', 'CRVAL2', 'CRPIX1', 'CRPIX2'):
            h2[k] = hdr[k]
        h2['CDELT1'], h2['CDELT2'] = hdr['CD1_1'], hdr['CD2_2']  # as tools_prep.py (CAAPR reads CDELT)
        # big-endian float32, as CAAPR reads tools_prep.py's maps from FITS: numpy reduces non-native arrays in
        # buffered chunks of 8192, so large means round as CAAPR's do only in this byte order
        maps[band] = (img.astype('>f4'), h2)
    return maps


def run_slice(datum, cutouts, seed=None):
    """datum: {id, ra, dec, grz_pixscale, ebv, min_semimaj_arcsec?}; cutouts: raw FITS bytes by layer."""
    t0 = time.perf_counter()
    maps = maps_from_cutouts(cutouts, datum['grz_pixscale'])
    bands = [Band(n, b[2], b[3], b[4]) for n, b in BANDS.items()]
    res = measure_galaxy(maps, float(datum['ra']), float(datum['dec']), bands,
                         min_semimaj_arcsec=float(datum.get('min_semimaj_arcsec', 6.0)),
                         seed=seed if seed is not None else int(datum.get('seed', 0)), band_order=CAAPR_BAND_ORDER)
    ebv = float(datum.get('ebv', 0.0))
    for p in res['photometry']:
        zp, r_ext = BANDS[p['band_name']][5], BANDS[p['band_name']][6]
        fac = 10 ** (0.4 * r_ext * ebv)
        flux, err = p['ap_sum'] * fac, abs(p['ap_error']) * fac if np.isfinite(p['ap_error']) else np.nan
        p['flux_extcorr'], p['error_extcorr'], p['ext_factor'] = flux, err, fac
        p['mag_ab'] = zp - 2.5 * np.log10(flux) if flux > 0 else None
        p['mag_err'] = 1.0857 * err / flux if flux > 0 and np.isfinite(err) else None
    res['id'] = datum['id']
    res['seconds']['total'] = time.perf_counter() - t0
    return _jsonable(res)


def _jsonable(x):
    if isinstance(x, dict):
        return {k: _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if isinstance(x, (np.floating, float)):
        return None if not np.isfinite(x) else float(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, np.bool_):
        return bool(x)
    return x
