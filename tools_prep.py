"""Split the viewer cutouts into one 2-D map per band, in the units the photometry reports (per pixel), and write
CAAPR's source and band tables. Both pipelines read exactly these maps.
- DECaLS grz: nanomaggies (AB zp 22.5). The viewer resamples surface brightness, so a pixscale p map is x (p/0.262)^2.
- unWISE W1-W4: Vega nanomaggies (zp 22.5), native 2.75"/px.
- GALEX NUV/FUV: intbgsub count rate per pixel (AB zp 20.08 NUV, 18.82 FUV), native 1.5"/px.
- Exact zeros are no-coverage padding from the viewer: set to NaN, as CAAPR expects."""
import json, os, sys, glob
import numpy as np
from astropy.io import fits

# band: (file, plane, beam FWHM arcsec, calib error, consider_aperture) ; DustPedia values where it had the band
BANDS = {
    'GALEX_FUV': ('galex', 1, 4.3, 0.045, True), 'GALEX_NUV': ('galex', 0, 5.3, 0.027, True),
    'DECaLS_g': ('grz', 0, 1.5, 0.01, True), 'DECaLS_r': ('grz', 1, 1.5, 0.01, True), 'DECaLS_z': ('grz', 2, 1.5, 0.01, True),
    'WISE_3.4': ('w12', 0, 6.1, 0.029, True), 'WISE_4.6': ('w12', 1, 6.4, 0.034, True),
    'WISE_12': ('w34', 0, 6.5, 0.046, False), 'WISE_22': ('w34', 1, 12.0, 0.056, False),
}

def main(raw, out, ids=None):
    srcs = []
    for d in sorted(glob.glob(os.path.join(raw, 'WALLABY_*'))):
        m = json.load(open(os.path.join(d, 'meta.json')))
        name = m['id'].replace('WALLABY_', '')
        if ids and name not in ids:
            continue
        for band, (f, plane, *_ ) in BANDS.items():
            with fits.open(os.path.join(d, f + '.fits')) as h:
                cube, hdr = h[0].data.astype(np.float64), h[0].header
            img = cube[plane].copy()
            img[img == 0] = np.nan
            if f == 'grz':
                img *= (m['layers']['grz']['pixscale'] / 0.262) ** 2
            h2 = fits.Header()
            # CDELT only (the cutouts' CD matrices are diagonal): CAAPR reads wcs.cdelt, which astropy sets to 1
            # when a CD matrix is present, so a CD header makes CAAPR think the pixels are 3600" wide
            for k in ('CTYPE1', 'CTYPE2', 'CRVAL1', 'CRVAL2', 'CRPIX1', 'CRPIX2'):
                h2[k] = hdr[k]
            h2['CDELT1'], h2['CDELT2'] = hdr['CD1_1'], hdr['CD2_2']
            h2['BUNIT'] = {'grz': 'nanomaggy/pix', 'w12': 'Vega nanomaggy/pix', 'w34': 'Vega nanomaggy/pix',
                           'galex': 'count/s/pix'}[f]
            os.makedirs(os.path.join(out, 'maps', band), exist_ok=True)
            if np.isnan(img).all():
                continue  # no coverage: CAAPR skips a missing file but crashes on an all-NaN one (UnpaddingCutout)
            fits.writeto(os.path.join(out, 'maps', band, f'{name}_{band}.fits'), img.astype(np.float32), h2, overwrite=True)
        srcs.append((name, m['ra'], m['dec']))
    with open(os.path.join(out, 'CAAPR_Source_Table.csv'), 'w') as fh:
        fh.write('name,ra,dec,aperture_bands_exclude,photom_bands_exclude,starsub_bands_exclude,fitting_min_semimaj_arcsec\n')
        for n, ra, dec in srcs:
            fh.write(f'{n},{ra:.6f},{dec:.6f},,,,6.0\n')
    with open(os.path.join(out, 'CAAPR_Band_Table.csv'), 'w') as fh:
        fh.write('band_name,band_dir,use_error_map,make_cutout,calib_error,beam_arcsec,colour_map,annulus_inner,annulus_outer,'
                 'subpixel_factor,gain_factor,consider_aperture,remove_stars,downsample_factor,beam_correction\n')
        for band, (f, plane, beam, cal, cons) in BANDS.items():
            fh.write(f'{band},./maps/{band}/,False,False,{cal},{beam},gray,1.25,1.601,1,1,{cons},True,1,False\n')
    print(len(srcs), 'sources,', len(BANDS), 'bands ->', out)

if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], sys.argv[3:] or None)
