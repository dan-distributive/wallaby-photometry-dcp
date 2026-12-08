"""The port's photometry intermediates for one galaxy given seeded CAAPR's master aperture (pair of trace_py2.py).
Usage: python -I trace_port.py <name> <caapr results.json> <py2 trace json>"""
import csv, hashlib, json, sys, os
import numpy as np
from astropy.io import fits
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from wallaby_phot import pipeline as P, geometry as G
import run_local as R
name, res_f, ref_f = sys.argv[1:4]
a, q, pa = [float(x) for x in json.load(open(res_f))['full']['combined']]
ref = json.load(open(ref_f))
bands = {b.name: b for b in R.bands_from_table('data/run/CAAPR_Band_Table.csv')}
src = [r for r in csv.DictReader(open('data/run/CAAPR_Source_Table.csv')) if r['name'] == name][0]
for b, r in ref.items():
    h = fits.open(f'data/run/maps/{b}/{name}_{b}.fits')
    pod = P.map_prelim(h[0].data, h[0].header, float(src['ra']), float(src['dec']), bands[b])
    pod = P.aperture_prelim(pod, {'semimaj_arcsec': a, 'axial_ratio': q, 'pos_angle': pa}, bands[b])
    pod = P.poly_sub(pod, pod['adj_semimaj_pix'], pod['adj_axial_ratio'], pod['adj_angle'])
    sha = hashlib.sha1(np.ascontiguousarray(pod['cutout'], dtype=np.float64).tobytes()).hexdigest()
    ap = G.ellipse_sum(pod['cutout'], pod['adj_semimaj_pix'], pod['adj_axial_ratio'], pod['adj_angle'], pod['centre_i'], pod['centre_j'])
    pod = P.photom(pod, bands[b])
    mine = {'centre': [repr(pod['centre_i']), repr(pod['centre_j'])], 'adj': [repr(pod['adj_semimaj_pix']), repr(pod['adj_axial_ratio'])],
            'cutout_sha1': sha, 'ap_sum_raw': repr(float(ap[0])), 'ap_n': int(ap[1]), 'bg_avg': repr(float(pod['bg_avg'])), 'ap_sum': repr(float(pod['ap_sum']))}
    print(b)
    for k in ['centre', 'adj', 'cutout_sha1', 'ap_n', 'ap_sum_raw', 'bg_avg', 'ap_sum']:
        rv = r[k] if k != 'adj' else r[k][:2]
        flag = 'same' if str(rv) == str(mine[k]) else 'DIFF'
        print(f'   {k:12s} {flag}  caapr={rv}  port={mine[k]}')
