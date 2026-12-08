"""Bit-identity check: ap_noise (windowed) against ap_noise_reference (CAAPR's full-image masks), on real maps,
same seed, full-size and mini apertures. Usage: python -I test_ap_noise.py [names...]"""
import csv, json, os, sys, time
import numpy as np
from astropy.io import fits
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from wallaby_phot import pipeline as P
import run_local as R

bands = R.bands_from_table('data/run/CAAPR_Band_Table.csv')
srcs = {r['name']: r for r in csv.DictReader(open('data/run/CAAPR_Source_Table.csv'))}
names = sys.argv[1:] or list(srcs)
n_same = n_diff = 0
t_new = t_ref = 0.0
for name in names:
    ap = json.load(open(f'data/out-lean/{name}.json'))['aperture']
    for b in bands:
        fn = f'data/run/maps/{b.name}/{name}_{b.name}.fits'
        if not os.path.exists(fn):
            continue
        h = fits.open(fn)
        pod = P.map_prelim(h[0].data.astype(np.float64), h[0].header, float(srcs[name]['ra']), float(srcs[name]['dec']), b)
        pod = P.aperture_prelim(pod, ap, b)
        pod = P.poly_sub(pod, pod['adj_semimaj_pix'], pod['adj_axial_ratio'], pod['adj_angle'])
        args = (b, pod['adj_semimaj_pix'], pod['adj_axial_ratio'], pod['adj_angle'], pod['centre_i'], pod['centre_j'])
        # extrapolation path: the cached setup against the reference called afresh for every radius
        t = time.perf_counter(); a = P.ap_noise_extrap(pod['cutout'].copy(), *args, np.random.default_rng(11)); t_new += time.perf_counter() - t
        real = P.ap_noise
        P.ap_noise = lambda c, *aa, setup_cache=None, **kk: P.ap_noise_reference(c.copy(), *aa, **kk)
        try:
            t = time.perf_counter(); r = P.ap_noise_extrap(pod['cutout'].copy(), *args, np.random.default_rng(11)); t_ref += time.perf_counter() - t
        finally:
            P.ap_noise = real
        if a == r:
            n_same += 1
        else:
            n_diff += 1
            print('DIFF extrap', name, b.name, a, r)
        for mini in (False, 4.0):
            t = time.perf_counter(); a = P.ap_noise(pod['cutout'].copy(), *args, np.random.default_rng(7), mini=mini); t_new += time.perf_counter() - t
            t = time.perf_counter(); r = P.ap_noise_reference(pod['cutout'].copy(), *args, np.random.default_rng(7), mini=mini); t_ref += time.perf_counter() - t
            same = a == r and all(np.array(a.get('ap_noise', 0.0)).tobytes() == np.array(r.get('ap_noise', 0.0)).tobytes() for _ in [0])
            if same:
                n_same += 1
            else:
                n_diff += 1
                print('DIFF', name, b.name, mini, a, r)
    print(f'{name}: identical {n_same}, different {n_diff}; time new {t_new:.1f} s, reference {t_ref:.1f} s', flush=True)
