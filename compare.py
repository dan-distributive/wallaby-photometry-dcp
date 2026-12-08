"""
@file    compare.py
         The lean core (data/out-lean/*.json) against real CAAPR (CAAPR output dirs, one per galaxy): apertures,
         and per band the flux ratio, error ratio and pull (lean - CAAPR) / CAAPR error. Writes a markdown table
         and a JSON summary.
         Usage: python -I compare.py <lean dir> <caapr out dir> <out prefix>
@author  Dan Desjardins, with Claude
@date    2026-12-08
"""
import csv
import glob
import json
import os
import sys

import numpy as np


def caapr_results(d):
    out = {}
    for g in sorted(glob.glob(os.path.join(d, '*'))):
        if not os.path.isdir(g) or g.endswith('-temp'):
            continue
        name = os.path.basename(g)
        rec = {'status': open(os.path.join(g, 'done')).read().split('\t') if os.path.exists(os.path.join(g, 'done')) else None}
        ap = glob.glob(os.path.join(g, 'CAAPR_Aperture_Table_*.csv'))
        ph = glob.glob(os.path.join(g, 'CAAPR_Photom_Table_*.csv'))
        if ap:
            r = list(csv.DictReader(open(ap[0])))
            if r:
                rec['aperture'] = {k: float(v) for k, v in r[0].items() if k != 'name'}
        if ph:
            r = list(csv.DictReader(open(ph[0])))
            if r:
                rec['photom'] = {k: float(v) for k, v in r[0].items() if k != 'name'}
        out[name] = rec
    return out


def main(lean_dir, caapr_dir, prefix):
    caapr = caapr_results(caapr_dir)
    rows, per_band, apert = [], {}, []
    for f in sorted(glob.glob(os.path.join(lean_dir, '*.json'))):
        L = json.load(open(f))
        name = L['name']
        C = caapr.get(name, {})
        la, ca = L['aperture'], C.get('aperture')
        if ca:
            apert.append((name, la['semimaj_arcsec'], ca['semimaj_arcsec'], la['axial_ratio'], ca['axial_ratio'],
                          la['pos_angle'], ca['pos_angle']))
        for p in L['photometry']:
            b = p['band_name']
            cf, ce = (C.get('photom') or {}).get(b, np.nan), (C.get('photom') or {}).get(b + '_ERR', np.nan)
            lf, le = p['ap_sum'], p['ap_error']
            if lf is None:
                lf = np.nan
            if le is None:
                le = np.nan
            rec = {'name': name, 'band': b, 'lean': lf, 'lean_err': le, 'caapr': cf, 'caapr_err': ce,
                   'ratio': lf / cf if cf else np.nan, 'err_ratio': abs(le) / abs(ce) if ce else np.nan,
                   'pull': (lf - cf) / abs(ce) if ce else np.nan}
            rows.append(rec)
            per_band.setdefault(b, []).append(rec)
    summary = {}
    for b, rs in per_band.items():
        pulls = np.array([r['pull'] for r in rs], float)
        ratios = np.array([r['ratio'] for r in rs], float)
        erat = np.array([r['err_ratio'] for r in rs], float)
        ok = np.isfinite(pulls)
        summary[b] = {'n': int(ok.sum()), 'median_ratio': float(np.nanmedian(ratios[ok])) if ok.any() else None,
                      'median_abs_pull': float(np.nanmedian(np.abs(pulls[ok]))) if ok.any() else None,
                      'frac_within_1sigma': float(np.mean(np.abs(pulls[ok]) < 1)) if ok.any() else None,
                      'median_err_ratio': float(np.nanmedian(erat[ok])) if ok.any() else None}
    a = np.array([x[1:] for x in apert], float) if apert else np.zeros((0, 6))
    summary['_aperture'] = {'n': len(apert),
                            'median_semimaj_ratio': float(np.median(a[:, 0] / a[:, 1])) if len(a) else None,
                            'semimaj_ratio_range': [float(np.min(a[:, 0] / a[:, 1])), float(np.max(a[:, 0] / a[:, 1]))] if len(a) else None}
    json.dump({'summary': summary, 'apertures': apert, 'rows': rows}, open(prefix + '.json', 'w'), indent=1, default=float)
    with open(prefix + '.md', 'w') as fh:
        fh.write('| band | n | median flux ratio lean/CAAPR | median abs pull | within 1 sigma | median error ratio |\n')
        fh.write('|---|---|---|---|---|---|\n')
        for b in summary:
            if b.startswith('_'):
                continue
            s = summary[b]
            f = lambda v, d=3: '-' if v is None else f'{v:.{d}f}'
            fh.write(f"| {b} | {s['n']} | {f(s['median_ratio'])} | {f(s['median_abs_pull'], 2)} | "
                     f"{f(s['frac_within_1sigma'], 2)} | {f(s['median_err_ratio'], 2)} |\n")
        fh.write('\n| galaxy | semimaj lean | semimaj CAAPR | q lean | q CAAPR | PA lean | PA CAAPR |\n|---|---|---|---|---|---|---|\n')
        for x in apert:
            fh.write(f'| {x[0]} | {x[1]:.1f} | {x[2]:.1f} | {x[3]:.2f} | {x[4]:.2f} | {x[5]:.0f} | {x[6]:.0f} |\n')
    print(open(prefix + '.md').read())


if __name__ == '__main__':
    main(*sys.argv[1:4])
