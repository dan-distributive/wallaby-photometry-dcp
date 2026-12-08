"""
@file    stars.py
         Foreground star removal from a supplied Gaia DR3 list, in place of CAAPR's PTS AstroMagic (which queries
         2MASS through VizieR during the run and fits each star). Sources that are astrometrically stars
         (parallax or proper motion over 3 sigma) or bright (G < 17) are masked with a circle whose radius grows
         with brightness, and the masked pixels are refilled by NaN-interpolation with a beam-sized Gaussian.
         The client fetches the list once per galaxy and sends it in the slice.
@author  Dan Desjardins, with Claude
@date    2026-12-08
"""
import numpy as np
import astropy.convolution
import astropy.wcs


def is_star(s):
    plx, pm = s.get('parallax_over_error'), s.get('pm_over_error')
    return (plx is not None and plx > 3) or (pm is not None and pm > 3) or (s.get('g') is not None and s['g'] < 17)


def mask_radius_arcsec(g, beam_arcsec):
    # 1.5 beams for faint stars, growing ~0.4 dex per 2.5 mag (brighter stars have wider wings)
    return 1.5 * beam_arcsec * max(1.0, 10 ** (0.16 * (19.0 - g)))


def remove_stars(image, header, stars, beam_arcsec, protect=None):
    """stars: [{ra, dec, g, parallax_over_error, pm_over_error}]; protect: (i, j, radius_pix) around the galaxy
    centre where only astrometric stars are removed (Gaia also lists bright knots of nearby galaxies)."""
    wcs = astropy.wcs.WCS(header, naxis=2)
    pix = 3600.0 * abs(wcs.wcs.cdelt[0])
    out = image.copy()
    ii, jj = np.mgrid[:image.shape[0], :image.shape[1]]
    n = 0
    for s in stars:
        if not is_star(s):
            continue
        x, y = wcs.wcs_world2pix(np.array([[s['ra'], s['dec']]]), 0)[0]
        if not (0 <= y < image.shape[0] and 0 <= x < image.shape[1]):
            continue
        if protect is not None:
            pi, pj, pr = protect
            astrometric = (s.get('parallax_over_error') or 0) > 3 or (s.get('pm_over_error') or 0) > 3
            if (y - pi) ** 2 + (x - pj) ** 2 < pr ** 2 and not astrometric:
                continue
        r = mask_radius_arcsec(s['g'], beam_arcsec) / pix
        out[(ii - y) ** 2 + (jj - x) ** 2 <= r * r] = np.nan
        n += 1
    if n:
        kernel = astropy.convolution.Gaussian2DKernel(max(1.0, beam_arcsec / pix / 2.355))
        filled = astropy.convolution.interpolate_replace_nans(out, kernel, convolve=astropy.convolution.convolve_fft)
        holes = np.isnan(out) & ~np.isnan(image)
        out[holes] = filled[holes]
    return out, n


def stars_from_gaia_json(doc):
    """The Gaia TAP JSON (tools_fetch.py query) to the slice's compact star list."""
    cols = [c['name'] for c in doc['metadata']]
    out = []
    for row in doc['data']:
        r = dict(zip(cols, row))
        pm_sig = None
        if None not in (r.get('pmra'), r.get('pmdec'), r.get('pmra_error'), r.get('pmdec_error')):
            pm_sig = ((r['pmra'] / r['pmra_error']) ** 2 + (r['pmdec'] / r['pmdec_error']) ** 2) ** 0.5
        if r.get('phot_g_mean_mag') is None:
            continue
        out.append({'ra': r['ra'], 'dec': r['dec'], 'g': r['phot_g_mean_mag'],
                    'parallax_over_error': r.get('parallax_over_error'), 'pm_over_error': pm_sig})
    return out
