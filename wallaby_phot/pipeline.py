"""
@file    pipeline.py
         CAAPR's per-galaxy photometry (Clark et al. 2018; github.com/Stargrazer82301/CAAPR, MIT) as a lean Python 3
         module using only packages Pyodide ships (numpy, scipy, astropy). Follows CAAPR_Aperture, CAAPR_Photom and
         CAAPR_Pipeline step by step; deviations are marked DEVIATION and listed in POC.md.
         Entry point: measure_galaxy(maps, ra, dec, bands, ...) -> dict of apertures and per-band fluxes.
@author  Dan Desjardins, with Claude
@date    2026-12-08
"""
import math
import time
import warnings

import numpy as np
import scipy.ndimage
import scipy.optimize
import scipy.stats
import astropy.convolution
import astropy.modeling
import astropy.wcs

from . import geometry as G
from .fftconv import convolve_fft_interp
from .de_scipy12 import differential_evolution
from .levmar import fit_levmar
from . import stars as STARS

warnings.filterwarnings('ignore', category=RuntimeWarning)


class Band:
    def __init__(self, name, beam_arcsec, calib_error, consider_aperture=True, annulus_inner=1.25,
                 annulus_outer=1.601, downsample_factor=1, remove_stars=False):
        self.name, self.beam_arcsec, self.calib_error = name, float(beam_arcsec), float(calib_error)
        self.consider_aperture, self.remove_stars = consider_aperture, remove_stars
        self.annulus_inner, self.annulus_outer = annulus_inner, annulus_outer
        self.downsample_factor = int(downsample_factor)


def map_prelim(image, header, ra, dec, band):
    """CAAPR_Pipeline.MapPrelim: pixel size, source position (i, j) and beam in pixels."""
    wcs = astropy.wcs.WCS(header, naxis=2)
    pix = 3600.0 * np.abs(wcs.wcs.cdelt) if not wcs.wcs.has_cd() else 3600.0 * np.abs(np.diag(wcs.wcs.cd))
    if pix.max() / pix.min() > 1 + 1e-3:
        raise ValueError('non-square pixels')
    xy = wcs.wcs_world2pix(np.array([[ra, dec]]), 0)
    # the map keeps its dtype (float32 from FITS), as CAAPR computes on it (see geometry.f64 / cmp_threshold)
    pod = {'cutout': np.array(image), 'pix_arcsec': float(np.mean(pix)),
           'centre_i': float(xy[0][1]), 'centre_j': float(xy[0][0]), 'band': band}
    pod['beam_pix'] = band.beam_arcsec / pod['pix_arcsec']
    ci, cj, s = pod['centre_i'], pod['centre_j'], pod['cutout'].shape
    pod['within_bounds'] = 0 <= ci <= s[0] and 0 <= cj <= s[1]
    return pod


def poly_sub(pod, mask_semimaj_pix, mask_axial_ratio, mask_angle, poly_order=5, cutoff_sigma=2.0, version='2020'):
    """CAAPR_Pipeline.PolySub: fit a 5th-order 2-D polynomial to the masked, downsampled sky; subtract it if it
    reduces the background spread by >10%. Otherwise version '2020' (Chris Clark's 4adead7, the DustPedia method)
    leaves the map unaltered; version 'master' (c2f593e onward) subtracts the polynomial's median."""
    pix_size_limit = 2.0
    ds = int(np.ceil(pix_size_limit / pod['pix_arcsec'])) if pod['pix_arcsec'] < pix_size_limit else 1
    image_ds = G.downsample(pod['cutout'], ds)
    mask_semimaj_pix = mask_semimaj_pix / ds
    # CAAPR (and so this port) uses 0.5 here whatever the downsample factor: the mask is off-centre unless ds == 2
    centre_i = int(round(float((0.5 * pod['centre_i']) - 1.0)))
    centre_j = int(round(float((0.5 * pod['centre_j']) - 1.0)))
    clip = G.sigma_clip(image_ds, tolerance=0.01, sigma_thresh=3.0, median=True)
    cutoff = G.f64(clip[1]) + cutoff_sigma * G.f64(clip[0])
    masked = image_ds.copy()
    masked[G.ellipse_mask(image_ds, mask_semimaj_pix, mask_axial_ratio, mask_angle, centre_i, centre_j) == 1] = np.nan
    with np.errstate(invalid='ignore'):
        masked[masked > G.cmp_threshold(masked, cutoff)] = np.nan
    masked[np.isnan(masked)] = clip[1]
    ii, jj = np.mgrid[:masked.shape[0], :masked.shape[1]]
    ii, jj, z = ii.ravel(), jj.ravel(), masked.ravel()
    good = ~np.isnan(z)
    # astropy 2.0's LevMarLSQFitter, as CAAPR (levmar.py: same leastsq call, Jacobian computed once);
    # fitter='linear' gives the exact least-squares solution instead (CAAPR's iterations can stop short of it)
    try:
        if pod.get('fitter') == 'linear':
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                lin = astropy.modeling.fitting.LinearLSQFitter()(astropy.modeling.models.Polynomial2D(degree=poly_order),
                                                                 ii[good], jj[good], z[good])
            fit = lambda a, b: lin(a, b)
        else:
            lm_model, lm_params = fit_levmar(poly_order, ii[good], jj[good], z[good])
            fit = lambda a, b: lm_model.evaluate(np.asarray(a, dtype=float), np.asarray(b, dtype=float), lm_params)
    except Exception:
        pod['sky_poly'] = False
        return pod
    ii, jj = np.mgrid[:image_ds.shape[0], :image_ds.shape[1]]
    poly_fit = fit(ii, jj)
    poly_full = scipy.ndimage.zoom(poly_fit, [pod['cutout'].shape[0] / poly_fit.shape[0],
                                              pod['cutout'].shape[1] / poly_fit.shape[1]], mode='nearest')

    def spread(img):
        c = G.sigma_clip(img, tolerance=0.005, median=True, sigma_thresh=3.0)
        with np.errstate(invalid='ignore'):
            bg = img[img < c[1]]
        return np.mean(np.abs(bg - c[1]))
    sub = pod['cutout'] - poly_full
    pod['cutout_nopoly'] = pod['cutout'].copy()
    if spread(pod['cutout']) / spread(sub) > 1.1:
        pod['cutout'] = sub
        pod['sky_poly'] = 'poly'
    elif version == 'master':
        pod['cutout'] = pod['cutout'] - np.median(poly_full)
        pod['sky_poly'] = None   # master leaves the key unset here (see aperture_band)
    else:
        pod['sky_poly'] = False
    return pod


# CAAPR 4adead7's ellipse fit to its erosion structure (the fallback when no contiguous detection survives
# erosion), by structure (side, pixels): the 6x6 eigenproblem is degenerate for these symmetric shapes and its
# result depends on the LAPACK build. Values recorded from CAAPR (Python 2.7, numpy 1.16) on the reference VM;
# used with caapr_compat=True. (axes, angle in degrees)
CAAPR_FALLBACK_FITS = {
    (7, 13): ([float('nan'), 0.5448908904162278], 45.00003800990599),   # W1 (beam 2.218 px): NaN, band dropped
    (7, 21): ([2.2360679774997907, 2.236067977499787], -7.493941019869601),   # W2 (2.327 px)
    (9, 25): ([1.7892528474258547, 1.7691749123263525], 2.6187088394425827e-14),  # GALEX FUV, DECaLS (2.86 px)
    (11, 37): ([3.1622776601683533, 3.162277660168399], 129.68481133787495),  # GALEX NUV (3.533 px)
    (6, 12): ([1.5811388300841764, 1.581138830084199], 129.68285454673506),  # DECaLS at 0.786"/px (1.908 px)
}


def aperture_shape(pod, caapr_compat=False):
    """CAAPR_Aperture.ApertureShape: axial ratio and angle from an ellipse fit to the contiguous >4 sigma pixels.
    With no detection (the erosion structure itself is fitted) the default is a round aperture, as CAAPR's own
    failed-fit branch gives; caapr_compat=True uses the values CAAPR 4adead7 got for that structure instead,
    NaN included (see aperture_band)."""
    clip = G.sigma_clip(pod['cutout'], tolerance=0.001, sigma_thresh=3.0, median=True)
    semimaj_initial = int(round(pod['beam_pix']))
    cont_prelim = G.contiguous_pixels(pod['cutout'], semimaj_initial, pod['centre_i'], pod['centre_j'],
                                      G.f64(clip[1]) + 4.0 * G.f64(clip[0]))
    erode_size = int(np.ceil(3.0 * pod['beam_pix']))
    erode_c = 0.5 * erode_size - 0.5
    erode_structure = G.ellipse_mask(np.zeros([erode_size, erode_size]), pod['beam_pix'], 1.0, 0.0, erode_c, erode_c)
    erode = scipy.ndimage.binary_erosion(cont_prelim, structure=erode_structure).astype(int)
    cont = G.contiguous_pixels(erode, semimaj_initial, pod['centre_i'], pod['centre_j'], 1e-50)
    fallback = np.sum(cont) <= np.sum(erode_structure)
    if fallback:
        cont = erode_structure  # as CAAPR (a small array, so the fit below runs on the structure itself)
    y, x = np.where(cont == 1)
    axial, angle = 1.0, 0.0
    if x.size > 10:
        key = (erode_size, int(x.size))
        if fallback and caapr_compat and key in CAAPR_FALLBACK_FITS:
            axes, ang = CAAPR_FALLBACK_FITS[key]
            axial, angle, semimaj_initial = max(axes) / min(axes), ang, max(axes)
        elif fallback:
            pass  # no detection: round, beam-sized initial aperture
        else:
            try:
                _, axes, ang = G.ellipse_fit(x, y)
                axial, angle, semimaj_initial = max(axes) / min(axes), ang, max(axes)
            except Exception:
                axial, angle = 1.0, 0.0
            if not (np.isfinite(axial) and np.isfinite(angle)):
                axial, angle, semimaj_initial = 1.0, 0.0, int(round(pod['beam_pix']))
    pod.update(cutout_clip=clip, opt_axial_ratio=axial, opt_angle=angle, semimaj_initial_pix=semimaj_initial,
               semimaj_initial_arcsec=semimaj_initial * pod['pix_arcsec'], shape_fallback=bool(fallback))
    return pod


def aperture_size(pod, band, rng):
    """CAAPR_Aperture.ApertureSize: semi-major axis where the annulus SNR (map smoothed to 2x the beam) is 2,
    coarse scan then differential evolution; then deconvolve the beam."""
    def annulus_snr(semimaj, cutout, width, it, jt, residual):
        ann = G.annulus_quick_sum(cutout, semimaj[0], width, pod['opt_axial_ratio'], pod['opt_angle'],
                                  pod['centre_i'], pod['centre_j'], it, jt)
        sig = G.sigma_clip(ann[2], tolerance=0.005, sigma_thresh=2.0, median=True)[1]
        snr = (sig - pod['cutout_clip'][1]) / pod['cutout_clip'][0]
        return abs(2.0 - G.f64(snr)) if residual else snr

    pix = pod['pix_arcsec']
    kernel_fwhm = np.sqrt((2.0 * band.beam_arcsec / pix) ** 2 - (band.beam_arcsec / pix) ** 2)
    # CAAPR labels the NaN-zeroed map here and compares the (labels, count) tuple with 0, which zeroes nothing:
    # the step has no effect on the result, so it is skipped
    unconv = pod['cutout'].copy()
    if not np.isnan(unconv).any():
        # CAAPR passes the FWHM as gaussian_filter's sigma; kept as is
        pod['cutout'] = scipy.ndimage.gaussian_filter(pod['cutout'], kernel_fwhm)
    else:
        kernel = astropy.convolution.Gaussian2DKernel(kernel_fwhm)
        # astropy's convolve_fft(nan_treatment='interpolate', normalize_kernel=True), with fewer live arrays
        pod['cutout'] = convolve_fft_interp(pod['cutout'], kernel)
        pod['cutout'][np.isnan(unconv)] = np.nan
    it, jt = G.annulus_quick_prepare(pod['cutout'], pod['opt_angle'], pod['centre_i'], pod['centre_j'])
    brute = pod['cutout'].copy()
    brute[G.ellipse_mask(brute, pod['semimaj_initial_pix'], pod['opt_axial_ratio'], pod['opt_angle'],
                         pod['centre_i'], pod['centre_j']) == 1] = np.nan
    pod['cutout_clip'] = G.sigma_clip(brute, tolerance=0.001, sigma_thresh=3.0, median=True)
    rng_ = np.linspace(0.75 * pod['semimaj_initial_pix'], 2.25 * pod['semimaj_initial_pix'], num=15)[::-1]
    width = abs(rng_[1] - rng_[0])
    ok = False
    for i in range(len(rng_)):
        if annulus_snr([rng_[i]], pod['cutout'], width, it, jt, False) > 2:
            ok = True
            bounds = [(rng_[max(i - 2, 0)], rng_[min(i + 1, len(rng_) - 1)])]
            break
    if not ok:
        opt_semimaj_pix = 0.0
    else:
        ann_width = np.ceil(pod['beam_pix'])
        # scipy 1.2's differential evolution (CAAPR's), drawing from the same RandomState as CAAPR's global one
        fit = differential_evolution(annulus_snr, bounds, args=(pod['cutout'], ann_width, it, jt, True),
                                     maxiter=5, popsize=10, polish=False, seed=rng)
        opt_semimaj_pix = fit['x'][0]
    opt_semimaj_arcsec = opt_semimaj_pix * pix
    good = G.ellipse_quick_sum(pod['cutout'], opt_semimaj_pix, pod['opt_axial_ratio'], pod['opt_angle'],
                               pod['centre_i'], pod['centre_j'], it, jt)[1] if opt_semimaj_pix > 0 else 0
    tot = int(np.sum(G.ellipse_mask(pod['cutout'], opt_semimaj_pix, pod['opt_axial_ratio'], pod['opt_angle'],
                                    pod['centre_i'], pod['centre_j']))) if opt_semimaj_pix > 0 else 0
    good_frac = good / tot if tot else 0.0
    pod['cutout'] = unconv
    if good_frac < 0.9:
        opt_semimaj_pix = pod['beam_pix']
        opt_semimaj_arcsec = opt_semimaj_pix * pix
        pod.update(opt_semimaj_arcsec=opt_semimaj_arcsec, opt_axial_ratio=1.0, opt_angle=0.0)
    if abs(opt_semimaj_arcsec ** 2 - (0.5 * band.beam_arcsec) ** 2) ** 0.5 <= 0.0:
        pod.update(opt_semimaj_arcsec=pod['beam_pix'] * pix, opt_axial_ratio=1.0, opt_angle=0.0)
    else:
        adj_maj = 0.5 * abs((2.0 * opt_semimaj_arcsec) ** 2 - band.beam_arcsec ** 2) ** 0.5
        adj_min = 0.5 * abs((2.0 * opt_semimaj_arcsec / pod['opt_axial_ratio']) ** 2 - band.beam_arcsec ** 2) ** 0.5
        pod.update(opt_semimaj_arcsec=adj_maj, opt_semimaj_pix=adj_maj / pix, opt_axial_ratio=adj_maj / adj_min)
    return pod


def aperture_band(image, header, ra, dec, band, rng, version='2020', caapr_compat=False):
    """CAAPR_Aperture.SubpipelineAperture for one band (star subtraction is done by the caller if wanted).
    Returns None when CAAPR would produce no aperture for this band."""
    pod = map_prelim(image, header, ra, dec, band)
    if not pod['within_bounds']:
        return None
    if not band.consider_aperture:
        return {'band_name': band.name, 'opt_semimaj_arcsec': 0.0, 'opt_axial_ratio': 1.0, 'opt_angle': 0.0}
    pod = aperture_shape(pod, caapr_compat)
    if caapr_compat and not (np.isfinite(pod['opt_axial_ratio']) and np.isfinite(pod['opt_angle'])):
        # CAAPR 4adead7 logs these with ChrisFuncs' ToPrecision, whose int(math.log10(x)) raises on NaN: the band's
        # pool worker dies and the band silently drops out of the aperture combination
        return None
    pod = poly_sub(pod, 2.0 * pod['semimaj_initial_pix'], pod['opt_axial_ratio'], pod['opt_angle'], version=version)
    if pod['sky_poly'] is None:
        # master reads pod['sky_poly'] here, which its PolySub never sets on this branch: KeyError. In parallel mode
        # (CAAPR's default) the failed band silently drops out of the aperture combination; serial mode crashes.
        return {'band_name': band.name, 'dropped': 'sky_poly KeyError in CAAPR'}
    if pod['sky_poly']:
        pod = aperture_shape(pod, caapr_compat)
    pod = aperture_size(pod, band, rng)
    return {'band_name': band.name, 'opt_semimaj_arcsec': pod['opt_semimaj_arcsec'],
            'opt_axial_ratio': pod['opt_axial_ratio'], 'opt_angle': pod['opt_angle']}


def combine_aperture(apertures, min_semimaj_arcsec, expansion_factor=1.25):
    """CAAPR_Aperture.CombineAperture: overlay the band ellipses on a fine grid, fit one ellipse to their union."""
    aps = [a for a in apertures if a and 'opt_semimaj_arcsec' in a]
    maj = np.array([a['opt_semimaj_arcsec'] for a in aps], float)
    ax = np.array([a['opt_axial_ratio'] for a in aps], float)
    ang = np.array([a['opt_angle'] for a in aps], float)
    if not len(aps) or np.nanmax(ax) == 0.0:
        raise ValueError('no usable apertures')
    smax = np.nanmax(maj)
    pix = 0.005 * smax
    scale = int(np.round(smax / pix))
    grid = np.zeros([int(1 + 2.2 * scale), int(1 + 2.2 * scale)])
    c = 1 + 1.1 * scale
    maj_pix = maj / pix
    for a in range(len(maj_pix)):
        if not np.isnan(maj_pix[a]):
            grid[G.ellipse_mask(grid, maj_pix[a], ax[a], ang[a], c, c) == 1] += 1
    cont = G.contiguous_pixels(grid, 2.0, c, c, 0.1)
    y, x = np.where(cont == 1)
    axial, angle, smaj = 1.0, 0.0, np.nanmax(maj_pix)
    if x.size > 10:
        try:
            _, axes, a_ = G.ellipse_fit(x, y)
            axial, angle, smaj = max(axes) / min(axes), a_, max(axes.max(), np.nanmax(maj_pix))
        except Exception:
            pass
    semimaj_arcsec = smaj * pix * expansion_factor
    if semimaj_arcsec < min_semimaj_arcsec:
        semimaj_arcsec, axial, angle = min_semimaj_arcsec, 1.0, 0.0
    return {'semimaj_arcsec': float(semimaj_arcsec), 'axial_ratio': float(axial), 'pos_angle': float(angle)}


def aperture_prelim(pod, aperture, band):
    """CAAPR_Photom.AperturePrelim: convolve the master aperture with this band's beam."""
    maj, ar = aperture['semimaj_arcsec'], aperture['axial_ratio']
    adj_maj = 0.5 * ((2.0 * maj) ** 2 + band.beam_arcsec ** 2) ** 0.5
    adj_min = 0.5 * ((2.0 * maj / ar) ** 2 + band.beam_arcsec ** 2) ** 0.5
    pod.update(adj_semimaj_arcsec=adj_maj, adj_semimin_arcsec=adj_min, adj_semimaj_pix=adj_maj / pod['pix_arcsec'],
               adj_semimin_pix=adj_min / pod['pix_arcsec'], adj_axial_ratio=adj_maj / adj_min, adj_angle=aperture['pos_angle'])
    return pod


def photom(pod, band):
    """CAAPR_Photom.Photom: ellipse sum minus the sigma-clipped mean of the 1.25-1.601 annulus."""
    ap = G.ellipse_sum(pod['cutout'], pod['adj_semimaj_pix'], pod['adj_axial_ratio'], pod['adj_angle'],
                       pod['centre_i'], pod['centre_j'])
    inner = pod['adj_semimaj_pix'] * band.annulus_inner
    width = pod['adj_semimaj_pix'] * band.annulus_outer - inner
    bg = G.annulus_sum(pod['cutout'], inner, width, pod['adj_axial_ratio'], pod['adj_angle'], pod['centre_i'], pod['centre_j'])
    # CAAPR's NaN fractions: NaN pixels never reach ap[2], so these are 0 unless the arrays hold NaN (they do not)
    ap_nan = 0.0 if not np.isnan(ap[2]).any() else np.isnan(ap[2]).sum() / ap[1]
    bg_nan = 0.0 if not np.isnan(bg[2]).any() else np.isnan(bg[2]).sum() / bg[1]
    if ap_nan > 0.10 or bg_nan > 0.80 or bg[1] == 0:
        pod.update(ap_sum=np.nan, bg_avg=np.nan)
        return pod
    bg_avg = G.f64(G.sigma_clip(bg[2], median=False, sigma_thresh=3.0)[1]) * 1.0 ** 2.0  # CAAPR: * subpixel_factor**2
    pod.update(ap_sum=ap[0] - ap[1] * bg_avg, bg_avg=bg_avg, ap_npix=ap[1])
    return pod


def _aperture_window(array, rad, i_centre, j_centre):
    """The circular trial aperture's pixels as a boolean mask over its bounding window (the window
    geometry.ellipse_sum uses), and the window bounds. Same pixels as geometry.ellipse_mask on the full image:
    the coordinates relative to the centre are exact in both (integers minus a float of the same scale)."""
    sub, ic, jc, bounds = G._slice(array, i_centre, j_centre, rad)
    i_t, j_t = G._trans(sub.shape, 0.0, ic, jc)
    r = float(rad)
    return (j_t ** 2 / r ** 2) + (i_t ** 2 / r ** 2) <= 1, bounds


def _power_counts(values):
    """{e: number of values exactly equal to 2**e}, e >= 0 (float64, as CAAPR's flag map)."""
    v = values[values >= 1.0]
    if not v.size:
        return {}
    m, e = np.frexp(v)
    e = e[m == 0.5] - 1
    if not e.size:
        return {}
    u, c = np.unique(e, return_counts=True)
    return dict(zip(u.tolist(), c.tolist()))


def ap_noise(cutout, band, adj_semimaj_pix, adj_axial_ratio, adj_angle, centre_i, centre_j, rng, mini=False, downsample=1,
             setup_cache=None):
    """CAAPR_Photom.ApNoise: sigma-clipped spread of up to 100 random sky apertures of the source's area (each
    background-subtracted with its own annulus), rejecting ones that overlap the source or each other."""
    ds_factor = max(int(downsample or 1), int(np.round(float(adj_semimaj_pix)) / 100.0))
    if mini is not False:
        ds_mini = int(np.round(float(mini - 1.0)) / 2.355)
        ds_factor = min(ds_factor, ds_mini) if ds_mini >= 2 else 1
    if ds_factor >= 2:
        cutout = _block_mean(cutout, ds_factor) * ds_factor ** 2
        centre_i, centre_j, adj_semimaj_pix = centre_i / ds_factor, centre_j / ds_factor, adj_semimaj_pix / ds_factor
        if mini is not False:
            mini = mini / ds_factor
    full = adj_semimaj_pix
    if mini is not False:
        adj_semimaj_pix = float(mini)
    semimin_full = full / adj_axial_ratio
    ap_area = np.pi * adj_semimaj_pix * (adj_semimaj_pix / adj_axial_ratio)
    sky_rad = (ap_area / np.pi) ** 0.5
    border = int(sky_rad + 1.0)
    prior_mask = np.zeros(cutout.shape)
    flag_mask = np.zeros(cutout.shape)
    # the source mask, masked map and coverage extent depend on the map and source, not on the trial aperture
    # size: ap_noise_extrap's mini-aperture calls share them (setup_cache, keyed by the downsampling)
    key = ds_factor
    if setup_cache is not None and key in setup_cache:
        exclude_mask, cutout, dist_max = setup_cache[key]
    else:
        exclude_mask = G.ellipse_mask(cutout, full, adj_axial_ratio, adj_angle, centre_i, centre_j)
        inviolate = cutout
        cutout = cutout.copy()
        cutout[exclude_mask] = np.nan
        cov = (~np.isnan(inviolate)).astype(int)
        labels = scipy.ndimage.label(cov, structure=np.ones((3, 3)))[0]
        search = labels[G.ellipse_mask(labels, 3.0, 1.0, 0.0, centre_i, centre_j)]
        cont_target = 0 if not np.any(search > 0) else scipy.stats.mode(search[search > 0], keepdims=False).mode
        ci_, cj_ = np.meshgrid(np.arange(cutout.shape[1]) - centre_j, np.arange(cutout.shape[0]) - centre_i)
        ci_, cj_ = ci_.astype(float), cj_.astype(float)
        bad = labels != cont_target
        ci_[bad], cj_[bad] = np.nan, np.nan
        dist_max = np.nanmax(np.sqrt(ci_ ** 2 + cj_ ** 2))
        del ci_, cj_, bad, labels, cov
        if setup_cache is not None:
            setup_cache[key] = (exclude_mask, cutout, dist_max)
    target, minimum, gen_max = 100, 50, 250
    n = target * gen_max * 10
    # CAAPR: np.random.rand(n), np.random.normal(loc=0, scale=..., size=n), centred on the trial aperture's
    # semi-minor axis (the mini radius / axial ratio for mini-apertures)
    theta = 360.0 * rng.rand(n)
    r = adj_semimaj_pix / adj_axial_ratio + np.abs(rng.normal(loc=0.0, scale=5.0 * full, size=n))
    keep = r < dist_max - border
    r, theta = r[keep], theta[keep]
    ri = centre_i + r * np.cos(np.radians(theta))
    rj = centre_j + r * np.sin(np.radians(theta))
    k = (ri > border) & (ri < cutout.shape[0] - border)
    ri, rj = ri[k], rj[k]
    k = (rj > border) & (rj < cutout.shape[1] - border)
    ri, rj = ri[k], rj[k]
    k = np.sqrt((centre_i - ri) ** 2 + (centre_j - rj) ** 2) > semimin_full
    ri, rj = ri[k], rj[k]
    k = ~np.isnan(cutout[(np.round(ri).astype(int), np.round(rj).astype(int))])
    ri, rj = ri[k], rj[k]
    if ri.size == 0:
        return {'fail': True, 'sky_success_counter': 0}
    failed = set()
    sums = []
    count = 0
    pow_count = {}  # exponent e -> pixels of flag_mask exactly equal to 2**e (CAAPR's exclusive-ownership flags)
    total_fail = False
    while True:
        gen = 0
        gen_fail = False
        while True:
            gen += 1
            if gen > gen_max:
                gen_fail = True
                break
            reject = 0
            idx = None
            while True:
                cand = int(np.floor(rng.rand() * float(ri.size)))
                if cand not in failed:
                    idx = cand
                    break
                reject += 1
                if reject > 10 * ri.size:
                    break
            if idx is None:
                continue
            i0, j0 = ri[idx], rj[idx]
            # one window for the trial's four checks (the exclusion, prior and flag maps and the cutout share a
            # shape, so geometry.ellipse_sum would build the same window four times)
            win, (wi0, wi1, wj0, wj1) = _aperture_window(flag_mask, sky_rad, i0, j0)
            # CAAPR: ellipse sum of the 0/1 source mask > 0
            if exclude_mask[wi0:wi1 + 1, wj0:wj1 + 1][win].any():
                failed.add(idx)
                continue
            pv = np.minimum(prior_mask[wi0:wi1 + 1, wj0:wj1 + 1][win], 1.0)
            if pv.size and np.sum(pv) / float(pv.size) > 0.5:
                failed.add(idx)
                continue
            # CAAPR's "sophisticated" overlap check: copy the flag map, set the trial aperture's pixels to
            # 2**(count+1), count pixels equal to each flag 2**0..2**(count+1), reject if more than one count is
            # under half an aperture. Same counts here from a running tally plus the trial's local window.
            vals = flag_mask[wi0:wi1 + 1, wj0:wj1 + 1][win]
            inside = _power_counts(vals)
            n_ap = int(win.sum())
            tallies = np.array([pow_count.get(k, 0) - inside.get(k, 0) + (n_ap if k == count + 1 else 0)
                                for k in range(count + 2)])
            if np.count_nonzero(tallies < 0.5 * ap_area) > 1:
                failed.add(idx)
                continue
            cw = cutout[wi0:wi1 + 1, wj0:wj1 + 1]
            nanw = np.isnan(cw)
            ap_pix = cw[win & ~nanw]
            ap = [G.seq_sum(ap_pix), int(ap_pix.size), ap_pix, (np.flatnonzero(win & nanw),)]
            inner = adj_semimaj_pix * band.annulus_inner
            width = adj_semimaj_pix * band.annulus_outer - inner
            bg = G.annulus_sum(cutout, inner, width, 1.0, 0.0, i0, j0)
            nan_n = len(ap[3][0])
            ap_nan = 1.0 if ap[1] == 0 else nan_n / float(ap[1] + nan_n)
            bg_nan_n = len(bg[3][0])
            bg_nan = 1.0 if bg[1] == 0 else bg_nan_n / float(bg[1] + bg_nan_n)
            if ap_nan > 0.10 or bg_nan > 0.80:
                failed.add(idx)
                continue
            break
        if gen_fail:
            total_fail = count < minimum
            break
        bg_avg = G.sigma_clip(bg[2], median=False, sigma_thresh=3.0)[1]
        sums.append(ap[0] - ap[1] * G.f64(bg_avg))  # CAAPR: int * float32 scalar is float64 in numpy 1.16
        pw = prior_mask[wi0:wi1 + 1, wj0:wj1 + 1]
        pw[win] += 1.0
        fw = flag_mask[wi0:wi1 + 1, wj0:wj1 + 1]
        for e, c in _power_counts(fw[win]).items():
            pow_count[e] = pow_count.get(e, 0) - c
        fw[win] += 2.0 ** count
        for e, c in _power_counts(fw[win]).items():
            pow_count[e] = pow_count.get(e, 0) + c
        count += 1
        if count >= target:
            break
    if total_fail:
        return {'fail': True, 'sky_success_counter': count}
    noise = G.sigma_clip(np.array(sums), tolerance=0.001, median=True, sigma_thresh=3.0)[0]
    return {'fail': False, 'ap_noise': float(noise), 'ap_num': count}


def ap_noise_reference(cutout, band, adj_semimaj_pix, adj_axial_ratio, adj_angle, centre_i, centre_j, rng, mini=False, downsample=1):
    """The direct port of CAAPR_Photom.ApNoise (full-image masks per trial), kept to check ap_noise against."""
    ds_factor = max(int(downsample or 1), int(np.round(float(adj_semimaj_pix)) / 100.0))
    if mini is not False:
        ds_mini = int(np.round(float(mini - 1.0)) / 2.355)
        ds_factor = min(ds_factor, ds_mini) if ds_mini >= 2 else 1
    if ds_factor >= 2:
        cutout = _block_mean(cutout, ds_factor) * ds_factor ** 2
        centre_i, centre_j, adj_semimaj_pix = centre_i / ds_factor, centre_j / ds_factor, adj_semimaj_pix / ds_factor
        if mini is not False:
            mini = mini / ds_factor
    full = adj_semimaj_pix
    if mini is not False:
        adj_semimaj_pix = float(mini)
    semimin_full = full / adj_axial_ratio
    ap_area = np.pi * adj_semimaj_pix * (adj_semimaj_pix / adj_axial_ratio)
    sky_rad = (ap_area / np.pi) ** 0.5
    border = int(sky_rad + 1.0)
    prior_mask = np.zeros(cutout.shape)
    exclude_mask = G.ellipse_mask(cutout, full, adj_axial_ratio, adj_angle, centre_i, centre_j)
    flag_mask = np.zeros(cutout.shape)
    inviolate = cutout.copy()
    cutout = cutout.copy()
    cutout[exclude_mask == 1] = np.nan
    target, minimum, gen_max = 100, 50, 250
    n = target * gen_max * 10
    # CAAPR: np.random.rand(n), np.random.normal(loc=0, scale=..., size=n), centred on the trial aperture's
    # semi-minor axis (the mini radius / axial ratio for mini-apertures)
    theta = 360.0 * rng.rand(n)
    r = adj_semimaj_pix / adj_axial_ratio + np.abs(rng.normal(loc=0.0, scale=5.0 * full, size=n))
    cov = (~np.isnan(inviolate)).astype(int)
    labels = scipy.ndimage.label(cov, structure=np.ones((3, 3)))[0]
    search = labels[G.ellipse_mask(labels, 3.0, 1.0, 0.0, centre_i, centre_j) == 1]
    cont_target = 0 if not np.any(search > 0) else scipy.stats.mode(search[search > 0], keepdims=False).mode
    ci_, cj_ = np.meshgrid(np.arange(cutout.shape[1]) - centre_j, np.arange(cutout.shape[0]) - centre_i)
    ci_, cj_ = ci_.astype(float), cj_.astype(float)
    bad = labels != cont_target
    ci_[bad], cj_[bad] = np.nan, np.nan
    dist_max = np.nanmax(np.sqrt(ci_ ** 2 + cj_ ** 2))
    keep = r < dist_max - border
    r, theta = r[keep], theta[keep]
    ri = centre_i + r * np.cos(np.radians(theta))
    rj = centre_j + r * np.sin(np.radians(theta))
    k = (ri > border) & (ri < cutout.shape[0] - border)
    ri, rj = ri[k], rj[k]
    k = (rj > border) & (rj < cutout.shape[1] - border)
    ri, rj = ri[k], rj[k]
    k = np.sqrt((centre_i - ri) ** 2 + (centre_j - rj) ** 2) > semimin_full
    ri, rj = ri[k], rj[k]
    k = ~np.isnan(cutout[(np.round(ri).astype(int), np.round(rj).astype(int))])
    ri, rj = ri[k], rj[k]
    if ri.size == 0:
        return {'fail': True, 'sky_success_counter': 0}
    failed = set()
    sums = []
    count = 0
    total_fail = False
    while True:
        gen = 0
        gen_fail = False
        while True:
            gen += 1
            if gen > gen_max:
                gen_fail = True
                break
            reject = 0
            idx = None
            while True:
                cand = int(np.floor(rng.rand() * float(ri.size)))
                if cand not in failed:
                    idx = cand
                    break
                reject += 1
                if reject > 10 * ri.size:
                    break
            if idx is None:
                continue
            i0, j0 = ri[idx], rj[idx]
            if G.ellipse_sum(exclude_mask, sky_rad, 1.0, 0.0, i0, j0)[0] > 0:
                failed.add(idx)
                continue
            pc = G.ellipse_sum(prior_mask, sky_rad, 1.0, 0.0, i0, j0)
            pv = np.minimum(pc[2], 1.0)
            if pc[1] and np.sum(pv) / float(pc[1]) > 0.5:
                failed.add(idx)
                continue
            # CAAPR's "sophisticated" overlap check builds flag tallies for every earlier aperture
            ap_mask = G.ellipse_mask(cutout, sky_rad, 1.0, 0.0, i0, j0)
            fm = flag_mask.copy()
            fm[ap_mask == 1] = int(2.0 ** (count + 1.0))
            tallies = np.array([np.count_nonzero(fm == f) for f in (2.0 ** np.arange(0.0, count + 2.0)).tolist()])
            if np.count_nonzero(tallies < 0.5 * ap_area) > 1:
                failed.add(idx)
                continue
            ap = G.ellipse_sum(cutout, sky_rad, 1.0, 0.0, i0, j0)
            inner = adj_semimaj_pix * band.annulus_inner
            width = adj_semimaj_pix * band.annulus_outer - inner
            bg = G.annulus_sum(cutout, inner, width, 1.0, 0.0, i0, j0)
            nan_n = len(ap[3][0])
            ap_nan = 1.0 if ap[1] == 0 else nan_n / float(ap[1] + nan_n)
            bg_nan_n = len(bg[3][0])
            bg_nan = 1.0 if bg[1] == 0 else bg_nan_n / float(bg[1] + bg_nan_n)
            if ap_nan > 0.10 or bg_nan > 0.80:
                failed.add(idx)
                continue
            break
        if gen_fail:
            total_fail = count < minimum
            break
        bg_avg = G.sigma_clip(bg[2], median=False, sigma_thresh=3.0)[1]
        sums.append(ap[0] - ap[1] * G.f64(bg_avg))  # CAAPR: int * float32 scalar is float64 in numpy 1.16
        prior_mask += ap_mask
        flag_mask[ap_mask == 1] += 2.0 ** count
        count += 1
        if count >= target:
            break
    if total_fail:
        return {'fail': True, 'sky_success_counter': count}
    noise = G.sigma_clip(np.array(sums), tolerance=0.001, median=True, sigma_thresh=3.0)[0]
    return {'fail': False, 'ap_noise': float(noise), 'ap_num': count}


def _block_mean(a, f):
    """skimage.measure.block_reduce(a, (f, f), np.mean, cval=nan): pad with NaN to a multiple of f, block means
    (NaN anywhere in a block gives NaN, as np.mean does)."""
    pi, pj = (-a.shape[0]) % f, (-a.shape[1]) % f
    a = np.pad(a, ((0, pi), (0, pj)), constant_values=np.nan)
    return a.reshape(a.shape[0] // f, f, a.shape[1] // f, f).mean(axis=(1, 3))


def ap_noise_extrap(cutout, band, adj_semimaj_pix, adj_axial_ratio, adj_angle, centre_i, centre_j, rng):
    """CAAPR_Photom.ApNoiseExtrap: power-law fit of noise vs area for mini-apertures, extrapolated to the source."""
    ap_area = np.pi * adj_semimaj_pix * (adj_semimaj_pix / adj_axial_ratio)
    sky_rad = (ap_area / np.pi) ** 0.5
    radii = 1.2 ** np.arange(1.0, np.ceil(math.log(sky_rad, 1.2)))[::-1]
    out_r, out_n, out_c = [], [], []
    cache = {}
    for rad in radii:
        d = ap_noise(cutout, band, adj_semimaj_pix, adj_axial_ratio, adj_angle, centre_i, centre_j, rng,
                     mini=rad, downsample=band.downsample_factor, setup_cache=cache)
        if not d['fail']:
            out_r.append(rad), out_n.append(d['ap_noise']), out_c.append(d['ap_num'])
        if len(out_n) >= 10:
            break
    if len(out_r) < 2:
        return {'fail': True, 'ap_noise': np.nan}
    out_r, out_n, out_c = np.array(out_r), np.array(out_n), np.array(out_c, float)
    log_area = np.log10(np.pi * out_r ** 2)
    log_noise = np.log10(out_n)
    err = np.abs(out_n * (out_c ** 0.5 / out_c)) * (1.0 + ap_area / 10.0 ** log_area)
    log_err = np.log10(1.0 + err / out_n)  # ChrisFuncs.LogError: mean of the up and down log errors
    try:
        (m, c), _ = scipy.optimize.curve_fit(lambda x, m, c: m * x + c, log_area, log_noise, sigma=log_err)
    except Exception:
        return {'fail': True, 'ap_noise': np.nan}
    return {'fail': False, 'ap_noise': float(10.0 ** (m * np.log10(ap_area) + c)), 'extrapolated': True}


def photom_band(image, header, ra, dec, band, aperture, rng, version='2020'):
    """CAAPR_Photom.SubpipelinePhotom for one band (no star subtraction, no aperture or extinction correction:
    DustPedia's beam_correction is False, and extinction is applied by the caller)."""
    pod = map_prelim(image, header, ra, dec, band)
    if not pod['within_bounds']:
        return {'band_name': band.name, 'ap_sum': np.nan, 'ap_error': np.nan}
    pod = aperture_prelim(pod, aperture, band)
    pod = poly_sub(pod, pod['adj_semimaj_pix'], pod['adj_axial_ratio'], pod['adj_angle'], version=version)
    pod = photom(pod, band)
    out = {'band_name': band.name, 'ap_sum': pod['ap_sum'], 'ap_error': np.nan, 'bg_avg': pod.get('bg_avg'),
           'sky_poly': bool(pod.get('sky_poly'))}
    if np.isnan(pod['ap_sum']):
        return out
    d = ap_noise(pod['cutout'].copy(), band, pod['adj_semimaj_pix'], pod['adj_axial_ratio'], pod['adj_angle'],
                 pod['centre_i'], pod['centre_j'], rng, downsample=band.downsample_factor)
    if d['fail']:
        d = ap_noise_extrap(pod['cutout'].copy(), band, pod['adj_semimaj_pix'], pod['adj_axial_ratio'],
                            pod['adj_angle'], pod['centre_i'], pod['centre_j'], rng)
    noise = d.get('ap_noise', np.nan) if not d['fail'] else np.nan
    calib = abs(pod['ap_sum'] * band.calib_error)
    out['ap_noise'] = noise
    out['noise_method'] = 'extrapolated' if d.get('extrapolated') else ('random' if not d['fail'] else 'failed')
    out['ap_error'] = (noise ** 2 + calib ** 2) ** 0.5 if not np.isnan(noise) else -1.0 * pod['ap_sum'] * band.calib_error
    return out


def _starless(maps, bands, stars, ra, dec, protect_arcsec):
    """DEVIATION: Gaia-list star removal (stars.py) in place of PTS AstroMagic, once per band before both stages
    (CAAPR runs AstroMagic in each stage, on the same map, so the result is the same map twice)."""
    out, counts = {}, {}
    for b in bands:
        if b.name not in maps:
            continue
        img, hdr = maps[b.name]
        if stars is None or not b.remove_stars:
            out[b.name] = (img, hdr)
            continue
        wcs = astropy.wcs.WCS(hdr, naxis=2)
        x, y = wcs.wcs_world2pix(np.array([[ra, dec]]), 0)[0]
        pix = 3600.0 * abs(wcs.wcs.cdelt[0])
        clean, n = STARS.remove_stars(np.asarray(img, dtype=np.float64), hdr, stars, b.beam_arcsec,
                                      protect=(y, x, protect_arcsec / pix))
        out[b.name], counts[b.name] = (clean, hdr), n
    return out, counts


def measure_galaxy(maps, ra, dec, bands, min_semimaj_arcsec=6.0, seed=0, expansion_factor=1.25, aperture=None,
                   version='2020', stars=None, protect_arcsec=30.0, band_order=None, caapr_compat=False,
                   timer=time.perf_counter):
    """maps: {band name: (2-D image, FITS header)}. Returns the master aperture and per-band photometry.
    aperture: give one to skip fitting (as CAAPR with an aperture table). stars: Gaia list to remove (bands with
    remove_stars), or None to skip star removal (as CAAPR with starsub=False).
    Random numbers: one numpy RandomState (MT19937, legacy draws), seeded with `seed`, consumed exactly as a
    seeded CAAPR consumes its global np.random in serial mode: for each band of `band_order` (CAAPR's band
    dictionary order; default: `bands` as given), one rand() as the subpipeline starts (CAAPR's sleep), even
    for a band without a map, then that band's draws; first the aperture stage over all bands, then the
    photometry stage. caapr_compat=True reproduces CAAPR 4adead7's silent loss of bands (see aperture_band)."""
    rng = np.random.RandomState(seed)
    t0 = timer()
    maps, star_counts = _starless(maps, bands, stars, ra, dec, protect_arcsec)
    by_name = {b.name: b for b in bands}
    order = [by_name[n] for n in band_order] if band_order else list(bands)
    per_band = []
    if aperture is None:
        for b in order:
            rng.rand()  # CAAPR_Aperture.SubpipelineAperture: time.sleep(5.0*np.random.rand())
            if b.name in maps:
                per_band.append(aperture_band(maps[b.name][0], maps[b.name][1], ra, dec, b, rng, version,
                                              caapr_compat=caapr_compat))
        aperture = combine_aperture(per_band, min_semimaj_arcsec, expansion_factor)
    t1 = timer()
    phot = []
    for b in order:
        rng.rand()  # CAAPR_Photom.SubpipelinePhotom: time.sleep(5.0*np.random.rand())
        if b.name in maps:
            phot.append(photom_band(maps[b.name][0], maps[b.name][1], ra, dec, b, aperture, rng, version))
    t2 = timer()
    return {'aperture': aperture, 'band_apertures': per_band, 'photometry': phot, 'stars_removed': star_counts,
            'seconds': {'aperture': t1 - t0, 'photometry': t2 - t1}}
