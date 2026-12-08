"""
@file    work.py
         DCP work function for the Pyodide worktime: one slice measures one WALLABY galaxy. The worktime unpacks the
         wallaby_phot module (a gzipped tar image in the job arguments) into /home/pyodide and loads numpy, scipy and
         astropy from the DCP package manager because they are imported below. The slice fetches the galaxy's
         cutouts by URL (two at a time, backing off on HTTP 429), runs the CAAPR-equivalent photometry with the
         job's settings and returns the results as a JSON string (dicts would reach JavaScript as Maps).
         Datum (a JSON string): id, ra, dec, grz_pixscale, ebv, seed, urls {grz, w12, w34, galex}, stars (list or null),
         settings {bands, expansion_factor, annulus_inner, annulus_outer, min_semimaj_arcsec, star_removal,
         protect_arcsec, version, caapr_compat}.
@author  Dan Desjardins, with Claude
@date    2026-12-08
"""
import asyncio
import importlib
import json
import sys
import time

# Top-level names only: the worktime runs importlib.util.find_spec on every import it finds here, and a dotted
# name (scipy.ndimage) raises before its package is loaded. wallaby_phot imports the submodules it needs.
import numpy
import scipy
import astropy
import js

# `dcp` (set_slice_handler, progress) is already imported into these globals by the worktime

if '/home/pyodide' not in sys.path:
    sys.path.insert(0, '/home/pyodide')


async def fetch_cutouts(urls):
    """{layer: url} -> {layer: bytes}; a layer the service cannot provide is left out."""
    out, missing = {}, {}
    queue = list(urls.items())

    async def worker():
        while queue:
            layer, url = queue.pop(0)
            for attempt in range(7):
                # the sandbox's own fetch: pyodide.http.pyfetch needs AbortController, which DCP sandboxes lack
                resp = await js.fetch(url)
                if resp.status == 429 and attempt < 6:
                    await asyncio.sleep(float(resp.headers.get('retry-after') or 2 ** attempt))
                    continue
                if resp.ok:
                    out[layer] = (await resp.arrayBuffer()).to_bytes()
                else:
                    missing[layer] = resp.status
                break
            dcp.progress()

    await asyncio.gather(worker(), worker())
    return out, missing


async def measure(datum):
    t0 = time.perf_counter()
    # The datum is a JSON string: pyodide.toPy turns a JS null into JsNull, not None, deep inside a dict
    d = json.loads(datum) if isinstance(datum, str) else (datum.to_py() if hasattr(datum, 'to_py') else dict(datum))
    dcp.progress()
    S = importlib.import_module('wallaby_phot.slice')
    P = importlib.import_module('wallaby_phot.pipeline')
    cfg = d.get('settings') or {}
    cutouts, missing = await fetch_cutouts(d['urls'])
    t_fetch = time.perf_counter()
    dcp.progress()
    maps = S.maps_from_cutouts(cutouts, float(d['grz_pixscale']))
    chosen = cfg.get('bands') or list(S.BANDS)
    star_removal = bool(cfg.get('star_removal')) and d.get('stars') is not None
    bands = [P.Band(n, b[2], b[3], b[4], float(cfg.get('annulus_inner', 1.25)), float(cfg.get('annulus_outer', 1.601)),
                    remove_stars=star_removal)
             for n, b in S.BANDS.items() if n in chosen]
    maps = {k: v for k, v in maps.items() if k in chosen}
    res = P.measure_galaxy(maps, float(d['ra']), float(d['dec']), bands,
                           min_semimaj_arcsec=float(cfg.get('min_semimaj_arcsec', 6.0)), seed=int(d['seed']),
                           expansion_factor=float(cfg.get('expansion_factor', 1.25)),
                           version=str(cfg.get('version', '2020')),
                           stars=d.get('stars') if star_removal else None,
                           protect_arcsec=float(cfg.get('protect_arcsec', 30.0)),
                           caapr_compat=bool(cfg.get('caapr_compat', False)))
    ebv = float(d.get('ebv') or 0.0)
    for p in res['photometry']:
        zp, r_ext = S.BANDS[p['band_name']][5], S.BANDS[p['band_name']][6]
        fac = 10 ** (0.4 * r_ext * ebv)
        flux = p['ap_sum'] * fac
        err = abs(p['ap_error']) * fac if numpy.isfinite(p['ap_error']) else numpy.nan
        p['flux_extcorr'], p['error_extcorr'], p['ext_factor'] = flux, err, fac
        p['mag_ab'] = zp - 2.5 * numpy.log10(flux) if flux > 0 else None
        p['mag_err'] = 1.0857 * err / flux if flux > 0 and numpy.isfinite(err) else None
    res['id'] = d['id']
    res['seed'] = int(d['seed'])
    res['missing_layers'] = missing
    res['layers_fetched'] = sorted(cutouts)
    res['seconds']['fetch'] = t_fetch - t0
    res['seconds']['total'] = time.perf_counter() - t0
    res['versions'] = {'python': sys.version.split()[0], 'numpy': numpy.__version__, 'scipy': scipy.__version__,
                       'astropy': astropy.__version__}
    return json.dumps(S._jsonable(res))


dcp.set_slice_handler(measure)
