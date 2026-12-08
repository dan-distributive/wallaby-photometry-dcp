"""
@file    compare_seeded.py
         Seeded parity: the port (run_local.py JSON) against seeded serial CAAPR (tools_caapr_seeded.py
         results.json, full precision), or two CAAPR runs against each other. Per band: how many fluxes and errors
         are bit-identical, and the largest relative difference; per galaxy: the master aperture.
         Usage: python -I compare_seeded.py <port dir | caapr out dir> <caapr out dir> <out prefix>
@author  Dan Desjardins, with Claude
@date    2026-12-08
"""
import glob
import json
import os
import sys

import numpy as np

BANDS = ['GALEX_FUV', 'GALEX_NUV', 'DECaLS_g', 'DECaLS_r', 'DECaLS_z', 'WISE_3.4', 'WISE_4.6', 'WISE_12', 'WISE_22']


def load(d):
    """{galaxy: {'aperture': (a, q, pa), 'phot': {band: (flux, err)}}} from either result format."""
    out = {}
    if glob.glob(os.path.join(d, '*/results.json')):
        for f in glob.glob(os.path.join(d, '*/results.json')):
            r = json.load(open(f))
            name = os.path.basename(os.path.dirname(f))
            full = r['full']
            ap = tuple(float(x) for x in full.get('combined', [])) or None
            phot = {}
            for p in full.get('photom', []):
                b = p['band_name'].strip("u'\"")
                phot[b] = (float(p['ap_sum']), float(p['ap_error']))
            out[name] = {'aperture': ap, 'phot': phot}
    else:
        for f in glob.glob(os.path.join(d, '*.json')):
            r = json.load(open(f))
            a = r['aperture']
            out[r['name']] = {'aperture': (a['semimaj_arcsec'], a['axial_ratio'], a['pos_angle']),
                              'phot': {p['band_name']: (p['ap_sum'] if p['ap_sum'] is not None else float('nan'),
                                                        p['ap_error'] if p['ap_error'] is not None else float('nan'))
                                       for p in r['photometry']}}
    return out


def same(a, b):
    return (np.isnan(a) and np.isnan(b)) or np.float64(a).tobytes() == np.float64(b).tobytes()


def rel(a, b):
    if np.isnan(a) or np.isnan(b):
        return 0.0 if np.isnan(a) and np.isnan(b) else float('inf')
    return abs(a - b) / max(abs(b), 1e-300)


def main(da, db, prefix):
    A, B = load(da), load(db)
    names = sorted(set(A) & set(B))
    rows, per_band, ap_rows = [], {}, []
    for n in names:
        aa, ab = A[n]['aperture'], B[n]['aperture']
        if aa and ab:
            ap_rows.append((n, aa, ab, all(same(x, y) for x, y in zip(aa, ab)), max(rel(x, y) for x, y in zip(aa, ab))))
        for b in BANDS:
            pa, pb = A[n]['phot'].get(b), B[n]['phot'].get(b)
            if pa is None or pb is None:
                continue
            s = per_band.setdefault(b, {'n': 0, 'flux_same': 0, 'err_same': 0, 'flux_rel': [], 'err_rel': []})
            s['n'] += 1
            s['flux_same'] += same(pa[0], pb[0])
            s['err_same'] += same(pa[1], pb[1])
            s['flux_rel'].append((rel(pa[0], pb[0]), n))
            s['err_rel'].append((rel(pa[1], pb[1]), n))
    lines = ['| band | n | flux bit-identical | error bit-identical | max rel. flux diff | max rel. error diff |',
             '|---|---|---|---|---|---|']
    summary = {}
    for b in BANDS:
        if b not in per_band:
            continue
        s = per_band[b]
        mf, me = max(s['flux_rel']), max(s['err_rel'])
        summary[b] = {'n': s['n'], 'flux_same': s['flux_same'], 'err_same': s['err_same'],
                      'max_flux_rel': mf[0], 'max_flux_rel_galaxy': mf[1], 'max_err_rel': me[0], 'max_err_rel_galaxy': me[1]}
        lines.append(f"| {b} | {s['n']} | {s['flux_same']} | {s['err_same']} | {mf[0]:.1e} ({mf[1]}) | {me[0]:.1e} ({me[1]}) |")
    n_ap_same = sum(r[3] for r in ap_rows)
    lines.append('')
    lines.append(f'Master apertures bit-identical: {n_ap_same} of {len(ap_rows)}; largest relative difference '
                 f'{max(r[4] for r in ap_rows):.1e} ({max(ap_rows, key=lambda r: r[4])[0]})')
    text = '\n'.join(lines)
    open(prefix + '.md', 'w').write(text + '\n')
    json.dump({'bands': summary, 'apertures': [(r[0], r[1], r[2], r[3], r[4]) for r in ap_rows]},
              open(prefix + '.json', 'w'), indent=1, default=float)
    print(text)


if __name__ == '__main__':
    main(*sys.argv[1:4])
