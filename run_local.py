"""Run the lean core on prepared maps (tools_prep.py layout) and write one JSON per galaxy.
Usage: python -I run_local.py <run dir> <out dir> [names...]"""
import csv, json, os, sys, time, resource
import numpy as np
from astropy.io import fits
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from wallaby_phot.pipeline import Band, measure_galaxy
from wallaby_phot.stars import stars_from_gaia_json
from wallaby_phot.slice import CAAPR_BAND_ORDER

def bands_from_table(path):
    out = []
    for r in csv.DictReader(open(path)):
        out.append(Band(r['band_name'], r['beam_arcsec'], r['calib_error'], r['consider_aperture'] == 'True',
                        float(r['annulus_inner']), float(r['annulus_outer']), remove_stars=r['remove_stars'] == 'True'))
    return out

def main(run, outdir, names=None):
    bands = bands_from_table(os.path.join(run, 'CAAPR_Band_Table.csv'))
    os.makedirs(outdir, exist_ok=True)
    for src in csv.DictReader(open(os.path.join(run, 'CAAPR_Source_Table.csv'))):
        if names and src['name'] not in names:
            continue
        maps = {}
        for b in bands:
            fn = os.path.join(run, 'maps', b.name, f"{src['name']}_{b.name}.fits")
            if not os.path.exists(fn):
                continue
            with fits.open(fn) as h:
                img = np.array(h[0].data)  # as read: big-endian float32, as CAAPR computes on it (see slice.py)
                if np.isnan(img).all():
                    continue
                maps[b.name] = (img, h[0].header.copy())
        stars = None
        if os.environ.get('STARSUB') == '1':
            stars = stars_from_gaia_json(json.load(open(os.path.join(os.path.dirname(run), 'raw', 'WALLABY_' + src['name'], 'gaia.json'))))
        t = time.perf_counter()
        seed = int.from_bytes(src['name'].encode()[-4:], 'big') + int(os.environ.get('SEED_OFFSET', '0'))
        res = measure_galaxy(maps, float(src['ra']), float(src['dec']), bands, stars=stars,
                             min_semimaj_arcsec=float(src['fitting_min_semimaj_arcsec']), seed=seed,
                             band_order=CAAPR_BAND_ORDER, caapr_compat=os.environ.get('CAAPR_COMPAT') == '1')
        res['name'] = src['name']
        res['wall'] = time.perf_counter() - t
        res['maxrss_mb'] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1e6 if sys.platform == 'darwin' else 1e3)
        json.dump(res, open(os.path.join(outdir, src['name'] + '.json'), 'w'), indent=1, default=float)
        a = res['aperture']
        print(f"{src['name']}: a={a['semimaj_arcsec']:.1f}\" q={a['axial_ratio']:.2f} pa={a['pos_angle']:.0f} "
              f"{res['wall']:.1f}s rss={res['maxrss_mb']:.0f}MB", flush=True)

if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], sys.argv[3:] or None)
