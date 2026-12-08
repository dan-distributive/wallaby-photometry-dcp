/**
 * @file    work.js
 *          The WALLABY photometry slice as a DCP-style work function, run here under Node with Pyodide 0.29:
 *          fetch one galaxy's Legacy Surveys cutouts by URL, run wallaby_phot (CAAPR-equivalent photometry)
 *          inside Pyodide, return JSON. On DCP the Pyodide runtime and the module would come from packages;
 *          here they come from node_modules and the repo. Prints timing and memory.
 *          Usage: node work.js <slice datum json file>   (datum: id, ra, dec, grz_pixscale, ebv, urls{grz,w12,w34,galex})
 * @author  Dan Desjardins, with Claude
 * @date    2026-12-08
 */
'use strict';
const fs = require('fs');
const path = require('path');
const { loadPyodide } = require('pyodide');

async function workFunction(datum, moduleFiles, py)
{
  const t0 = Date.now();
  // the slice fetches its own inputs, as a DCP worker would (the viewer sends CORS *): two at a time, backing
  // off on HTTP 429 (four at once drew a 429); WALLABY_LOCAL=<raw dir> reads the cached cutouts instead
  const cutouts = {};
  const getOne = async (layer, url) =>
  {
    if (process.env.WALLABY_LOCAL)
    {
      cutouts[layer] = new Uint8Array(fs.readFileSync(path.join(process.env.WALLABY_LOCAL, `WALLABY_${datum.id}`, `${layer}.fits`)));
      return;
    }
    for (let attempt = 0; ; attempt++)
    {
      const res = await fetch(url);
      if (res.status === 429 && attempt < 6)
      {
        const wait = Number(res.headers.get('retry-after')) || 2 ** attempt;
        await new Promise((r) => setTimeout(r, wait * 1000));
        continue;
      }
      if (!res.ok)
        throw new Error(`fetch ${layer}: HTTP ${res.status}`);
      cutouts[layer] = new Uint8Array(await res.arrayBuffer());
      return;
    }
  };
  const queue = Object.entries(datum.urls);
  await Promise.all([0, 1].map(async () =>
  {
    while (queue.length)
    {
      const [layer, url] = queue.shift();
      await getOne(layer, url);
    }
  }));
  const tFetch = Date.now();
  py.globals.set('datum_json', JSON.stringify(datum));
  py.globals.set('cutouts_js', py.toPy(cutouts));
  const out = await py.runPythonAsync(`
import json
from wallaby_phot.slice import run_slice
cut = {k: bytes(v) for k, v in cutouts_js.items()}
json.dumps(run_slice(json.loads(datum_json), cut))
`);
  const result = JSON.parse(out);
  result.seconds.fetch = (tFetch - t0) / 1000;
  result.seconds.slice_wall = (Date.now() - t0) / 1000;
  return result;
}

(async () =>
{
  const datum = JSON.parse(fs.readFileSync(process.argv[2], 'utf8'));
  const t0 = Date.now();
  const py = await loadPyodide();
  await py.loadPackage(['numpy', 'scipy', 'astropy']);
  const tInit = Date.now();
  const modDir = process.env.WALLABY_MODULE_DIR || path.join(__dirname, '..', 'wallaby_phot');
  py.FS.mkdirTree('/home/pyodide/wallaby_phot');
  for (const f of fs.readdirSync(modDir).filter((f) => f.endsWith('.py')))
    py.FS.writeFile(`/home/pyodide/wallaby_phot/${f}`, fs.readFileSync(path.join(modDir, f)));
  py.runPython("import sys; sys.path.insert(0, '/home/pyodide')");
  const result = await workFunction(datum, null, py);
  const rss = process.memoryUsage().rss / 1e6;
  const wasmMb = Math.round(py._module.HEAP8.length / 1e6);  // WebAssembly memory: grows to the peak, never shrinks
  console.log(JSON.stringify({ id: result.id, init_s: (tInit - t0) / 1000, seconds: result.seconds, rss_mb: Math.round(rss), wasm_mb: wasmMb,
    aperture: result.aperture, photometry: result.photometry.map((p) => [p.band_name, p.ap_sum, p.ap_error, p.mag_ab]) }));
  fs.writeFileSync(path.join(process.env.WALLABY_OUT || __dirname, `${datum.id}.json`), JSON.stringify(result, null, 1));
})().catch((e) =>
{
  console.error(e);
  process.exit(1);
});
