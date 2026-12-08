#!/usr/bin/env node
/**
 * @file    worktime-harness.js
 *          Runs work.py the way DCP's Pyodide worktime (dcp-client libexec/sandbox/pyodide-worktime.js) does:
 *          job arguments [3, 'gzImage', <tar.gz>] unpacked at / without overwriting directories, the `dcp`
 *          module registered and imported into the globals, the work function's imports found with
 *          pyodide.code.find_imports and the ones not already importable loaded as packages, then for each slice
 *          the work function run again and its slice handler awaited with the datum. Same Pyodide version as the
 *          workers (0.28.2). Inputs come from the live data URLs, as a worker would fetch them.
 *          Usage: node worktime-harness.js <work.py> <module image .tar.gz URL or path> <data base URL> <id> [<id> ...]
 *          Env: SETTINGS='{"star_removal":true}' (merged into each datum's settings).
 * @author  Dan Desjardins, with Claude
 * @date    2026-12-08
 */
'use strict';
const fs = require('fs');
const { loadPyodide } = require('pyodide');

async function bytesOf(src)
{
  if (/^https?:/.test(src))
  {
    const r = await fetch(src);
    if (!r.ok)
      throw new Error(`${src}: HTTP ${r.status}`);
    return new Uint8Array(await r.arrayBuffer());
  }
  return new Uint8Array(fs.readFileSync(src));
}

(async () =>
{
  const [workPath, imageSrc, base, ...ids] = process.argv.slice(2);
  const workFunction = fs.readFileSync(workPath, 'utf8');
  const extra = JSON.parse(process.env.SETTINGS || '{}');
  const catalogue = await (await fetch(`${base}catalogue.json`)).json();
  const t0 = Date.now();
  const pyodide = await loadPyodide();
  const jobArguments = [3, 'gzImage', await bytesOf(imageSrc)];

  // --- initSandbox, as the worktime does it ---
  const findImports = pyodide.runPython('import pyodide; pyodide.code.find_imports');
  const findSpec = pyodide.runPython('import importlib; importlib.util.find_spec');
  const prep = pyodide.runPython(`
import tarfile, io, os, sys
def prepPyodide(args):
  for image in args['images']:
    tar = tarfile.open(mode='r', fileobj=io.BytesIO(bytes(image)))
    for member in tar.getmembers():
      if member.isdir():
        p = os.path.join('/', member.name)
        if not os.path.exists(p):
          os.makedirs(p)
      else:
        tar.extract(member, '/')
  sys.argv.extend(args['sysArgv'])
prepPyodide`);
  prep(pyodide.toPy({ images: [jobArguments[2]], environmentVariables: {}, sysArgv: jobArguments.slice(jobArguments[0]) }));
  let handler = null;
  const createProxy = pyodide.runPython('import pyodide; pyodide.ffi.create_proxy');
  const progressCalls = { n: 0 };
  pyodide.registerJsModule('dcp', { set_slice_handler: (f) => { handler = createProxy(f); }, progress: () => { progressCalls.n++; return true; } });
  pyodide.runPython('import dcp');
  const imports = findImports(workFunction).toJs();
  const needed = imports.filter((x) => !findSpec(x));
  const tPkg = Date.now();
  if (needed.length)
    await pyodide.loadPackage(needed, { messageCallback: () => {} });
  const tInit = Date.now();
  console.log(JSON.stringify({ imports, loaded_as_packages: needed, init_s: (tInit - t0) / 1000, packages_s: (tInit - tPkg) / 1000 }));

  // --- processSlice, per datum ---
  for (const id of ids)
  {
    const g = catalogue.galaxies.find((x) => x.id === id);
    const urls = Object.fromEntries(Object.entries(g.files).map(([k, v]) => [k, base + v]));
    const stars = await (await fetch(base + g.stars)).json();
    const datum = { id, ra: g.ra, dec: g.dec, grz_pixscale: g.grz_pixscale, ebv: g.ebv, seed: g.seed, urls,
      stars, settings: Object.assign({ bands: catalogue.bands.map((b) => b.name), expansion_factor: 1.25, annulus_inner: 1.25,
        annulus_outer: 1.601, min_semimaj_arcsec: 6.0, star_removal: false, protect_arcsec: 30, version: '2020' }, extra) };
    const ts = Date.now();
    pyodide.runPython(workFunction);
    if (typeof handler !== 'function')
      throw new Error('ENOSLICEHANDLER');
    let out = await handler(pyodide.toPy(JSON.stringify(datum)));  // the app sends the datum as a JSON string
    if (out && out.toJs)
      out = out.toJs();
    const r = JSON.parse(out);
    const wasm = Math.round(pyodide._module.HEAP8.length / 1e6);
    const ref = g.reference;
    let bitIdentical = 0, compared = 0;
    for (const p of r.photometry)
    {
      const q = ref && ref.photometry.find((x) => x.band === p.band_name);
      if (!q)
        continue;
      compared++;
      if (p.ap_sum === q.ap_sum && p.ap_error === q.ap_error)
        bitIdentical++;
    }
    const apSame = ref && ['semimaj_arcsec', 'axial_ratio', 'pos_angle'].every((k) => r.aperture[k] === ref.aperture[k]);
    console.log(JSON.stringify({ id, slice_s: (Date.now() - ts) / 1000, seconds: r.seconds, wasm_mb: wasm,
      rss_mb: Math.round(process.memoryUsage().rss / 1e6), progress_calls: progressCalls.n, layers: r.layers_fetched,
      missing: r.missing_layers, versions: r.versions, aperture_identical_to_reference: apSame,
      bands_identical_to_reference: `${bitIdentical}/${compared}`, stars_removed: r.stars_removed }));
    if (process.env.OUT)
      fs.writeFileSync(`${process.env.OUT}/${id}.json`, out);
  }
})().catch((e) =>
{
  console.error(e);
  process.exit(1);
});
