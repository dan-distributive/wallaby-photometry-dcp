"""
@file    build_previews.py
         Pictures for the launcher, from the staged cutouts: previews/<id>.png, a strip of the 9 bands (UV to
         infrared, asinh stretch, each on the same sky field), and views/<id>.png, a g/r/z colour view with its
         scale (arcsec per pixel) written into catalogue.json so the app can draw the fitted aperture at true size.
         North is up: FITS rows run south to north, so arrays are flipped before writing.
         Usage: python -I build_previews.py <wallaby-data dir>
@author  Dan Desjardins, with Claude
@date    2026-12-08
"""
import json
import os
import sys

import numpy as np
from astropy.io import fits
from PIL import Image

TILE = 64
VIEW = 360
# band: (cutout layer, plane)
STRIP = [('GALEX_FUV', 'galex', 1), ('GALEX_NUV', 'galex', 0), ('DECaLS_g', 'grz', 0), ('DECaLS_r', 'grz', 1),
         ('DECaLS_z', 'grz', 2), ('WISE_3.4', 'w12', 0), ('WISE_4.6', 'w12', 1), ('WISE_12', 'w34', 0),
         ('WISE_22', 'w34', 1)]


def plane(path, k):
    with fits.open(path) as h:
        a = np.array(h[0].data[k], dtype=np.float64)
    a[a == 0] = np.nan
    return np.flipud(a)  # FITS row 0 is south: north up on screen


def stretch(a, lo_q=20.0, hi_q=99.7):
    v = a[np.isfinite(a)]
    if v.size < 16:
        return np.zeros_like(a)
    lo, hi = np.percentile(v, lo_q), np.percentile(v, hi_q)
    s = max(hi - lo, 1e-12)
    x = np.clip((a - lo) / s, 0, None)
    out = np.arcsinh(10 * x) / np.arcsinh(10)
    return np.nan_to_num(np.clip(out, 0, 1))


def resize(a, n):
    img = Image.fromarray((a * 255).astype(np.uint8), 'L')
    return np.asarray(img.resize((n, n), Image.LANCZOS)) / 255.0


def main(root):
    cat = json.load(open(os.path.join(root, 'catalogue.json')))
    os.makedirs(os.path.join(root, 'previews'), exist_ok=True)
    os.makedirs(os.path.join(root, 'views'), exist_ok=True)
    for g in cat['galaxies']:
        d = os.path.join(root, 'raw', g['id'])
        strip = np.full((TILE, 9 * TILE + 8 * 2, 3), 255, np.uint8)
        for n, (band, layer, k) in enumerate(STRIP):
            f = os.path.join(d, layer + '.fits')
            tile = np.zeros((TILE, TILE))
            if os.path.exists(f):
                a = plane(f, k)
                tile = resize(stretch(a), TILE)
            rgb = (np.stack([tile] * 3, -1) * 255).astype(np.uint8)
            x0 = n * (TILE + 2)
            strip[:, x0:x0 + TILE] = 255 - rgb  # dark sources on white, for the light page
        Image.fromarray(strip).save(os.path.join(root, 'previews', g['id'] + '.png'), optimize=True)
        # colour view: z -> red, r -> green, g -> blue, common asinh stretch
        f = os.path.join(d, 'grz.fits')
        with fits.open(f) as h:
            cube = np.array(h[0].data, dtype=np.float64)[:, ::-1, :]  # north up
        cube[cube == 0] = np.nan
        ref = cube[1][np.isfinite(cube[1])]
        lo, hi = (np.percentile(ref, 25), np.percentile(ref, 99.8)) if ref.size else (0, 1)
        chans = []
        for k in (2, 1, 0):
            x = np.clip((cube[k] - lo) / max(hi - lo, 1e-12), 0, None)
            chans.append(resize(np.nan_to_num(np.clip(np.arcsinh(8 * x) / np.arcsinh(8), 0, 1)), VIEW))
        rgb = (np.stack(chans, -1) * 255).astype(np.uint8)
        Image.fromarray(rgb).save(os.path.join(root, 'views', g['id'] + '.png'), optimize=True)
        g['preview'] = f"previews/{g['id']}.png"
        # north up, east left; the module's angle is from +column toward +row (FITS rows run south to north),
        # so on screen (rows downward) the major axis is drawn at -angle
        g['view'] = {'src': f"views/{g['id']}.png", 'px': VIEW, 'arcsec_per_px': cube.shape[-1] * g['grz_pixscale'] / VIEW,
                     'orientation': 'north up, east left'}
    json.dump(cat, open(os.path.join(root, 'catalogue.json'), 'w'), separators=(',', ':'))
    print(f"{len(cat['galaxies'])} previews and views")


if __name__ == '__main__':
    main(sys.argv[1])
