"""
@file    launch_dcp.py
         Runs WALLABY photometry on DCP from Python, with the DCP Python SDK (pip install dcp), following the
         docs.dcp.dev Python tutorial: one slice per galaxy, the work function is plain Python, wallaby_phot
         travels in job.fs. The client reads each galaxy's Legacy Surveys cutouts (from the staged demo data,
         or your own files) and sends their bytes in the slice, so workers need no network access.

         Usage:
           python launch_dcp.py J130555+033208 J130315-193958          (galaxies from the demo catalogue)
           python launch_dcp.py --all                                   (all 20 demo galaxies)
         Environment:
           DCP_GROUP=<attachKey>:<attachSecret>   compute group (default: the Global group)
           DCP_API_KEY=<api key>              job owner (default: ~/.dcp/id.keystore)
         Payment comes from ~/.dcp/default.keystore. Results go to results-dcp/<id>.json.
@author  Dan Desjardins, with Claude
@date    2026-12-08
"""

import argparse
import io
import json
import os
import pathlib
import sys
import urllib.request
import zipfile

import dcp

DATA = 'https://people.distributive.network/dandesjardins/wallaby-data/'
HERE = pathlib.Path(__file__).resolve().parent
# Workers cannot load astropy-iers-data from the DCP package manager, and astropy imports it: ship it in job.fs
IERS_WHEEL = ('https://files.pythonhosted.org/packages/py3/a/astropy-iers-data/'
              'astropy_iers_data-0.2025.3.10.0.29.26-py3-none-any.whl')


def work_function(datum):
    """One galaxy: cutout bytes in, aperture photometry with AB magnitudes out (a JSON string)."""
    import json
    import sys
    import time
    import numpy
    if '/home/pyodide' not in sys.path:
        sys.path.insert(0, '/home/pyodide')
    from wallaby_phot import pipeline as P
    from wallaby_phot import slice as S

    t0 = time.perf_counter()
    dcp.progress()
    cfg = datum.get('settings') or {}
    maps = S.maps_from_cutouts(datum['cutouts'], float(datum['grz_pixscale']))
    chosen = cfg.get('bands') or list(S.BANDS)
    bands = [P.Band(n, b[2], b[3], b[4], float(cfg.get('annulus_inner', 1.25)), float(cfg.get('annulus_outer', 1.601)))
             for n, b in S.BANDS.items() if n in chosen]
    maps = {k: v for k, v in maps.items() if k in chosen}
    res = P.measure_galaxy(maps, float(datum['ra']), float(datum['dec']), bands,
                           min_semimaj_arcsec=float(cfg.get('min_semimaj_arcsec', 6.0)), seed=int(datum['seed']),
                           expansion_factor=float(cfg.get('expansion_factor', 1.25)),
                           version=str(cfg.get('version', '2020')))
    ebv = float(datum.get('ebv') or 0.0)
    for p in res['photometry']:
        zp, r_ext = S.BANDS[p['band_name']][5], S.BANDS[p['band_name']][6]
        fac = 10 ** (0.4 * r_ext * ebv)
        flux = p['ap_sum'] * fac
        err = abs(p['ap_error']) * fac if numpy.isfinite(p['ap_error']) else numpy.nan
        p['flux_extcorr'], p['error_extcorr'], p['ext_factor'] = flux, err, fac
        p['mag_ab'] = zp - 2.5 * numpy.log10(flux) if flux > 0 else None
        p['mag_err'] = 1.0857 * err / flux if flux > 0 and numpy.isfinite(err) else None
    res['id'], res['seed'] = datum['id'], int(datum['seed'])
    res['seconds']['total'] = time.perf_counter() - t0
    return json.dumps(S._jsonable(res))


def get(url):
    with urllib.request.urlopen(url) as r:
        return r.read()


def galaxy_seed(gid):
    """The launcher's per-galaxy seed (app.js galaxySeed): the last 4 characters as a big-endian integer."""
    v = 0
    for ch in str(gid)[-4:]:
        v = (v * 256 + (ord(ch) & 255)) & 0xffffffff
    return v


def main():
    ap = argparse.ArgumentParser(description='WALLABY photometry on DCP (Python SDK)')
    ap.add_argument('ids', nargs='*', help='galaxy ids from the demo catalogue')
    ap.add_argument('--all', action='store_true', help='all galaxies in the demo catalogue')
    ap.add_argument('--offer', type=float, default=1.0, help='slice payment offer, compute credits')
    args = ap.parse_args()

    catalogue = json.loads(get(DATA + 'catalogue.json'))
    galaxies = {g['id']: g for g in catalogue['galaxies']}
    ids = sorted(galaxies) if args.all else args.ids
    if not ids:
        ap.error('give galaxy ids or --all')

    input_set = []
    for gid in ids:
        g = galaxies[gid]
        cutouts = {layer: get(DATA + path) for layer, path in g['files'].items()}
        input_set.append({'id': gid, 'ra': g['ra'], 'dec': g['dec'], 'grz_pixscale': g['grz_pixscale'],
                          'ebv': g['ebv'], 'seed': galaxy_seed(gid), 'cutouts': cutouts,
                          'settings': {'expansion_factor': 1.25, 'annulus_inner': 1.25, 'annulus_outer': 1.601,
                                       'min_semimaj_arcsec': 6.0, 'version': '2020'}})
        print(f'{gid}: {sum(len(b) for b in cutouts.values()) / 1e6:.1f} MB of cutouts')

    if os.environ.get('DCP_API_KEY'):
        dcp.identity.set(os.environ['DCP_API_KEY'])

    job = dcp.compute_for(input_set, work_function)
    job.public.name = f'WALLABY photometry (Python SDK): {len(input_set)} galax{"ies" if len(input_set) > 1 else "y"}'
    job.public.link = 'https://github.com/dan-distributive/wallaby-photometry-dcp'
    if os.environ.get('DCP_GROUP'):
        key, secret = os.environ['DCP_GROUP'].split(':', 1)
        job.computeGroups = [{'attachKey': key, 'attachSecret': secret}]
    job.modules = ['numpy', 'scipy', 'astropy']
    # wallaby_phot and astropy_iers_data into /home/pyodide (every package directory is added separately)
    for f in sorted((HERE / 'wallaby_phot').glob('*.py')):
        job.fs.add(str(f), f'/home/pyodide/wallaby_phot/{f.name}')
    with zipfile.ZipFile(io.BytesIO(get(IERS_WHEEL))) as z:
        for n in z.namelist():
            if n.startswith('astropy_iers_data/') and not n.endswith('/') and '/tests/' not in n:
                job.fs.add(z.read(n), f'/home/pyodide/{n}')

    out = HERE / 'results-dcp'
    out.mkdir(exist_ok=True)

    def on_result(ev):
        r = json.loads(ev.result)
        (out / f'{r["id"]}.json').write_text(json.dumps(r, indent=1))
        print(f'{r["id"]}: aperture {r["aperture"]["semimaj_arcsec"]:.2f}", {r["seconds"]["total"]:.1f} s on the worker')

    job.on('readystatechange', lambda s: print('state', s))
    job.on('accepted', lambda _: print('job', job.id))
    job.on('result', on_result)
    job.on('error', lambda e: print('slice error', e, file=sys.stderr))
    job.exec(args.offer)
    job.wait()
    print(f'done: {len(input_set)} galaxies, results in {out}/')


if __name__ == '__main__':
    dcp.init()
    main()
