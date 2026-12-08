/**
 * @file    app.js
 *          WALLABY photometry launcher: galaxy chooser (20 staged galaxies, or any WALLABY galaxy with live
 *          Legacy Surveys cutouts), photometry settings, DCP deployment in the Pyodide worktime (work.py, with
 *          the wallaby_phot module sent as a gzipped tar image in the job arguments), and results against CAAPR.
 *          ?simulate is a dry run whose results come from the proof of concept's own measurements.
 *          Everything a worker returns is untrusted: it is parsed as JSON, read as numbers and known band names,
 *          and reaches the page only through textContent, attributes and canvas drawing.
 * @author  Dan Desjardins, with Claude
 * @date    2026-12-08
 */
'use strict';

const $ = (id) => document.getElementById(id);
const query = new URLSearchParams(location.search);
const SIMULATE = query.has('simulate');
const ON_PEOPLE = location.hostname === 'people.distributive.network';
const DATA = new URL(query.get('data') || (ON_PEOPLE ? '../wallaby-data/'
  : 'https://people.distributive.network/dandesjardins/wallaby-data/'), location.href).href;
const WORK_URL = new URL('work.py', location.href).href;
const MAX_LIVE = 25;
// Seconds per galaxy from the proof of concept (Pyodide, one core): compute, plus fetch; plus per-sandbox startup
const SECONDS = { compute: 9, fetch: 3, startup: 8 };
const BAND_COLORS = ['#7b4bdc', '#4f5fe0', '#1f8fd0', '#1aa37f', '#6aa52a', '#d1a215', '#e9861b', '#e0532c', '#b3122e'];
const BAND_LABELS = { GALEX_FUV: 'FUV', GALEX_NUV: 'NUV', DECaLS_g: 'g', DECaLS_r: 'r', DECaLS_z: 'z', 'WISE_3.4': 'W1', 'WISE_4.6': 'W2', WISE_12: 'W3', WISE_22: 'W4' };
const LIVE_LAYERS = { grz: ['ls-dr10', null, 'grz'], w12: ['unwise-neo7', 2.75, '12'], w34: ['unwise-w3w4', 2.75, '34'], galex: ['galex', 1.5, 'nf'] };

const state = {
  catalogue: null, full: null, mode: 'demo', selected: new Set(), results: new Map(), job: null, running: false,
  active: null, views: {}, starCache: {},
};

// ---------------------------------------------------------------------------
// helpers
// ---------------------------------------------------------------------------
function el(tag, attrs, children)
{
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs || {}))
  {
    if (k === 'text')
      e.textContent = v;
    else if (k === 'class')
      e.className = v;
    else if (k.startsWith('on'))
      e.addEventListener(k.slice(2), v);
    else
      e.setAttribute(k, v);
  }
  for (const c of [].concat(children || []))
    e.append(c);
  return e;
}
const SVG_NS = 'http://www.w3.org/2000/svg';
function sv(tag, attrs, text)
{
  const e = document.createElementNS(SVG_NS, tag);
  for (const [k, v] of Object.entries(attrs || {}))
    e.setAttribute(k, v);
  if (text !== undefined)
    e.textContent = text;
  return e;
}
function fmt(x, d = 2)
{
  return Number.isFinite(x) ? x.toFixed(d) : 'n/a';
}
function sig(x, n = 3)
{
  return Number.isFinite(x) ? (Math.abs(x) >= 1e5 || Math.abs(x) < 1e-3 ? x.toExponential(n - 1) : +x.toPrecision(n) + '') : 'n/a';
}
function num(x)
{
  const v = Number(x);
  return Number.isFinite(v) ? v : NaN;
}
function log(msg, cls)
{
  const line = el('div', { class: cls || '', text: `${new Date().toLocaleTimeString()}  ${msg}` });
  $('log').append(line);
  $('log').scrollTop = $('log').scrollHeight;
}
async function getJson(url)
{
  const r = await fetch(url);
  if (!r.ok)
    throw new Error(`${url}: HTTP ${r.status}`);
  return r.json();
}
/** The proof of concept's seed: the last four characters of the galaxy id as a big-endian 32-bit integer. */
function galaxySeed(id)
{
  const s = String(id).slice(-4);
  let v = 0;
  for (let k = 0; k < s.length; k++)
    v = (v * 256 + (s.charCodeAt(k) & 255)) >>> 0;
  return v;
}
function bandInfo(name)
{
  return state.catalogue.bands.find((b) => b.name === name);
}
/** map units (after extinction) to mJy with the band's AB zero point */
function toMJy(value, band)
{
  return value * 10 ** (-0.4 * band.zp_ab) * 3631e3;
}

// ---------------------------------------------------------------------------
// step 1: galaxies
// ---------------------------------------------------------------------------
function liveGalaxy(row)
{
  const c = state.full.columns;
  const g = Object.fromEntries(c.map((k, i) => [k, row[i]]));
  return { id: g.id, name: 'WALLABY ' + g.id, field: g.field, ra: g.ra, dec: g.dec,
    hi: { maj_arcsec: g.hi_maj_arcsec, min_arcsec: g.hi_min_arcsec, pa: g.hi_pa }, flag: g.flag, ebv: g.ebv_sfd,
    field_arcsec: g.field_arcsec, gal_b: g.gal_b, live: true };
}
function liveUrls(g)
{
  // as tools_fetch.py: grz at 0.524"/px unless that needs more than 1000 px, then 0.786"/px
  const w = g.field_arcsec;
  const grzPs = w / 0.524 <= 1000 ? 0.524 : 0.786;
  const urls = {};
  for (const [name, [layer, ps0, bands]] of Object.entries(LIVE_LAYERS))
  {
    const ps = ps0 === null ? grzPs : ps0;
    const q = new URLSearchParams({ ra: g.ra.toFixed(6), dec: g.dec.toFixed(6), layer, pixscale: String(ps),
      size: String(Math.round(w / ps)), bands });
    urls[name] = `${state.catalogue.viewer}?${q}`;
  }
  return { urls, grzPs };
}
function allGalaxies()
{
  if (state.mode === 'demo')
    return state.catalogue.galaxies;
  return state.full ? state.full.rows.map(liveGalaxy) : [];
}
function galaxyById(id)
{
  return state.catalogue.galaxies.find((g) => g.id === id) || (state.full && state.liveIndex && state.liveIndex.get(id)) || null;
}
function visibleGalaxies()
{
  const field = $('fieldFilter').value;
  const minSize = parseFloat($('minSize').value) || 0;
  const q = $('search').value.trim().toLowerCase();
  let list = allGalaxies().filter((g) => (!field || g.field === field) && g.hi.maj_arcsec >= minSize
    && (!q || g.id.toLowerCase().includes(q) || String(g.field).toLowerCase().includes(q)));
  const key = { name: (g) => g.id, size: (g) => -g.hi.maj_arcsec, ebv: (g) => g.ebv }[$('sortBy').value];
  list = list.slice().sort((a, b) => (key(a) < key(b) ? -1 : key(a) > key(b) ? 1 : 0));
  return list;
}
function renderFields()
{
  const fields = [...new Set(allGalaxies().map((g) => g.field))].sort();
  const sel = $('fieldFilter');
  const keep = sel.value;
  sel.replaceChildren(el('option', { value: '', text: 'all' }), ...fields.map((f) => el('option', { value: f, text: f })));
  sel.value = fields.includes(keep) ? keep : '';
}
function toggle(id, row)
{
  if (state.selected.has(id))
    state.selected.delete(id);
  else
  {
    if (state.mode === 'live' && state.selected.size >= MAX_LIVE)
    {
      log(`live runs are limited to ${MAX_LIVE} galaxies at a time (the cutout service is shared)`, 'err');
      if (row)
        row.querySelector('input').checked = false;
      return;
    }
    state.selected.add(id);
  }
  if (row)
  {
    // live table: update the row in place so neighbouring checkboxes stay live
    row.className = state.selected.has(id) ? 'sel' : '';
    $('selCount').textContent = `${state.selected.size} selected`;
    updateEstimate();
    return;
  }
  renderChooser();
}
function renderChooser()
{
  const list = visibleGalaxies();
  const total = allGalaxies().length;
  $('catalogueSummary').textContent = `${list.length} of ${total} shown`;
  if (state.mode === 'demo')
  {
    $('grid').hidden = false;
    $('liveTable').hidden = true;
    const grid = $('grid');
    grid.replaceChildren();
    for (const g of list)
    {
      const sel = state.selected.has(g.id);
      const labels = el('div', { class: 'strip-labels' }, state.catalogue.bands.map((b) => el('span', { text: BAND_LABELS[b.name] })));
      const card = el('div', { class: 'gal' + (sel ? ' selected' : ''), role: 'checkbox', tabindex: '0', 'aria-checked': String(sel) }, [
        el('div', { class: 'top' }, [el('span', { class: 'name', text: g.id }), el('span', { class: 'field', text: g.field }),
          el('span', { class: 'tick', text: '✓' })]),
        el('img', { class: 'strip', src: DATA + g.preview, alt: `${g.name} in nine bands, ultraviolet to infrared`, loading: 'lazy', width: '592', height: '64' }),
        labels,
        el('div', { class: 'chips' }, [
          el('span', { class: 'chip', text: `HI ${fmt(g.hi.maj_arcsec, 0)}" × ${fmt(g.hi.min_arcsec, 0)}"` }),
          el('span', { class: 'chip', text: `field ${fmt(g.field_arcsec / 60, 1)}'` }),
          el('span', { class: 'chip', text: `E(B-V) ${fmt(g.ebv, 3)}` }),
          el('span', { class: 'chip', text: `${g.n_stars} Gaia stars` }),
          el('span', { class: 'chip', text: `CAAPR a = ${fmt(g.caapr.A.aperture ? g.caapr.A.aperture.semimaj_arcsec : NaN, 0)}"` }),
        ]),
      ]);
      card.addEventListener('click', () => toggle(g.id));
      card.addEventListener('keydown', (ev) => { if (ev.key === ' ' || ev.key === 'Enter') { ev.preventDefault(); toggle(g.id); } });
      grid.append(card);
    }
  }
  else
  {
    $('grid').hidden = true;
    const wrap = $('liveTable');
    wrap.hidden = false;
    const shown = list.slice(0, 200);
    const head = el('tr', {}, ['', 'id', 'field', 'RA', 'Dec', 'HI a"', 'E(B-V)', 'b', 'flag'].map((h) => el('th', { text: h })));
    const rows = shown.map((g) =>
    {
      const sel = state.selected.has(g.id);
      const cb = el('input', { type: 'checkbox', 'aria-label': `select ${g.id}` });
      cb.checked = sel;
      const tr = el('tr', { class: sel ? 'sel' : '' });
      cb.addEventListener('change', () => toggle(g.id, tr));
      tr.append(...[el('td', {}, cb), el('td', { class: 'mono', text: g.id }), el('td', { text: g.field }),
        el('td', { class: 'mono', text: fmt(g.ra, 4) }), el('td', { class: 'mono', text: fmt(g.dec, 4) }), el('td', { text: fmt(g.hi.maj_arcsec, 0) }),
        el('td', { text: fmt(g.ebv, 3) }), el('td', { text: fmt(g.gal_b, 0) + (Math.abs(g.gal_b) < 15 ? ' (low)' : '') }), el('td', { text: String(g.flag) })]);
      return tr;
    });
    wrap.replaceChildren(el('table', { class: 'live' }, [el('thead', {}, head), el('tbody', {}, rows)]),
      el('p', { class: 'note', text: list.length > shown.length ? `Showing the first ${shown.length} of ${list.length}: search or filter to narrow down.` : '' }));
  }
  $('selCount').textContent = `${state.selected.size} selected`;
  updateEstimate();
}
async function setMode(mode)
{
  if (mode === state.mode)
    return;
  if (mode === 'live' && !state.full)
  {
    $('catalogueSummary').textContent = 'loading the WALLABY catalogue...';
    state.full = await getJson(`${DATA}full.json`);
    state.liveIndex = new Map(state.full.rows.map((r) => { const g = liveGalaxy(r); return [g.id, g]; }));
  }
  state.mode = mode;
  state.selected.clear();
  $('modeDemo').setAttribute('aria-pressed', String(mode === 'demo'));
  $('modeLive').setAttribute('aria-pressed', String(mode === 'live'));
  $('liveWarn').hidden = mode !== 'live';
  $('searchWrap').hidden = mode !== 'live';
  $('stars').disabled = mode === 'live';
  if (mode === 'live')
    $('stars').value = 'off';
  $('cgLiveNote').textContent = mode === 'live' ? ' and www.legacysurvey.org (live cutouts)' : '';
  $('catalogueNote').textContent = mode === 'live'
    ? `All ${state.full.rows.length} galaxies in the WALLABY releases on this host (positions, HI ellipses); no CAAPR reference, so results show this run only. Up to ${MAX_LIVE} at a time.`
    : state.catalogue.note;
  renderFields();
  renderChooser();
}

// ---------------------------------------------------------------------------
// step 2: settings
// ---------------------------------------------------------------------------
function renderBands()
{
  $('bands').replaceChildren(...state.catalogue.bands.map((b, i) =>
  {
    const cb = el('input', { type: 'checkbox', value: b.name });
    cb.checked = true;
    cb.addEventListener('change', updateEstimate);
    return el('label', {}, [cb, el('span', { class: 'swatch', style: `background:${BAND_COLORS[i]}` }),
      el('span', { text: `${BAND_LABELS[b.name]} ${b.micron < 1 ? fmt(b.micron, 2) : fmt(b.micron, 1)} µm` })]);
  }));
}
function settings()
{
  const n = (id, d) => { const v = parseFloat($(id).value); return Number.isFinite(v) ? v : d; };
  return {
    bands: [...$('bands').querySelectorAll('input:checked')].map((c) => c.value),
    expansion_factor: n('expansion', 1.25), annulus_inner: n('annIn', 1.25), annulus_outer: n('annOut', 1.601),
    min_semimaj_arcsec: n('minSemimaj', 6), star_removal: $('stars').value === 'on' && state.mode === 'demo',
    protect_arcsec: n('protect', 30), version: $('version').value === 'master' ? 'master' : '2020',
    caapr_compat: $('caaprCompat').value === 'on',
  };
}
function replicates()
{
  return Math.max(1, Math.min(10, parseInt($('replicates').value, 10) || 1));
}

// ---------------------------------------------------------------------------
// step 3: run
// ---------------------------------------------------------------------------
function cgRow(key = '', secret = '')
{
  const row = el('div', { class: 'cg-row' }, [
    el('input', { type: 'text', placeholder: 'attachKey', value: key, autocomplete: 'off', 'aria-label': 'compute group attachKey' }),
    el('input', { type: 'password', placeholder: 'attachSecret', value: secret, autocomplete: 'off', 'aria-label': 'compute group attachSecret' }),
    el('button', { type: 'button', class: 'link', text: 'remove', onclick: () => { row.remove(); saveGroups(); } }),
  ]);
  row.addEventListener('change', saveGroups);
  $('cgRows').append(row);
}
function computeGroups()
{
  const groups = [...$('cgRows').children].map((r) => ({ attachKey: r.children[0].value.trim(), attachSecret: r.children[1].value.trim() }))
    .filter((g) => g.attachKey);
  if (!groups.length)
    return [{ attachKey: 'global' }];
  return groups.map((g) => (g.attachSecret ? g : { attachKey: g.attachKey }));
}
function saveGroups()
{
  // keys only: secrets stay in the form
  localStorage.setItem('wallaby:groups', JSON.stringify([...$('cgRows').children].map((r) => r.children[0].value.trim())));
}
function updateEstimate()
{
  const n = state.selected.size * replicates();
  $('deployBtn').disabled = !n || state.running || !state.catalogue || !settings().bands.length;
  if (!n)
  {
    $('estimate').textContent = 'Select galaxies to see the estimate.';
    return;
  }
  const nb = settings().bands.length;
  const per = SECONDS.compute * nb / 9 + SECONDS.fetch * (state.mode === 'live' ? 2 : 1);
  const coreMin = (n * per + SECONDS.startup) / 60;
  $('estimate').replaceChildren(
    document.createTextNode(`${n} slice${n > 1 ? 's' : ''} (${state.selected.size} galax${state.selected.size > 1 ? 'ies' : 'y'} × ${replicates()} seed${replicates() > 1 ? 's' : ''}, ${nb} band${nb > 1 ? 's' : ''}): about `),
    el('b', { text: `${fmt(coreMin, 1)} core-minutes` }),
    document.createTextNode(`, ~${Math.round(per)} s per galaxy on one core plus ~${SECONDS.startup} s per worker to start Python and load numpy, scipy and astropy. Large galaxies take longer (up to ~40 s).`));
}

let identityReady = null;
const dcpReady = SIMULATE ? Promise.resolve() : new Promise((resolve, reject) =>
{
  if (typeof dcp !== 'undefined')
    return resolve();
  window.addEventListener('dcpclientready', () => resolve(), { once: true });
  setTimeout(() => (typeof dcp === 'undefined' ? reject(new Error('dcp-client did not load')) : resolve()), 30000);
});
dcpReady.catch(() => {});
function ensureIdentity()
{
  if (!identityReady)
  {
    identityReady = (async () =>
    {
      await dcpReady;
      const key = $('apiKey').value.trim();
      if (key)
        await dcp.identity.set(key);
      await dcp.wallet.add(await dcp.wallet.get());
    })().catch((e) => { identityReady = null; throw e; });
  }
  return identityReady;
}

async function starsFor(g)
{
  if (!state.starCache[g.id])
    state.starCache[g.id] = await getJson(DATA + g.stars);
  return state.starCache[g.id];
}
async function buildSlices()
{
  const cfg = settings();
  const fixed = $('seedMode').value === 'fixed';
  const seed0 = parseInt($('seed').value, 10) || 0;
  const out = [];
  for (const id of [...state.selected].sort())
  {
    const g = galaxyById(id);
    if (!g)
      continue;
    let urls, grzPs, stars = null;
    if (g.live)
      ({ urls, grzPs } = liveUrls(g));
    else
    {
      urls = Object.fromEntries(Object.entries(g.files).map(([k, v]) => [k, DATA + v]));
      grzPs = g.grz_pixscale;
      if (cfg.star_removal)
        stars = await starsFor(g);
    }
    for (let k = 0; k < replicates(); k++)
    {
      const seed = ((fixed ? seed0 : galaxySeed(g.id)) + k) >>> 0;
      out.push({ id: g.id, seed, datum: JSON.stringify({ id: g.id, ra: g.ra, dec: g.dec, grz_pixscale: grzPs, ebv: g.ebv, seed, urls, stars, settings: cfg }) });
    }
  }
  return out;
}

const RealBackend = {
  async deploy(slices, h)
  {
    const [work, image] = await Promise.all([
      fetch(WORK_URL).then((r) => { if (!r.ok) throw new Error(`work.py: HTTP ${r.status}`); return r.text(); }),
      fetch(DATA + state.catalogue.module.image).then((r) => { if (!r.ok) throw new Error(`module image: HTTP ${r.status}`); return r.arrayBuffer(); }),
    ]);
    await ensureIdentity();
    // Pyodide worktime arguments: [count of command words, 'gzImage', <tar.gz bytes>]; the rest would be sys.argv
    const job = dcp.compute.for(slices.map((s) => s.datum), work, [3, 'gzImage', new Uint8Array(image)]);
    job.worktime = 'pyodide';
    job.computeGroups = computeGroups();
    job.public = { name: `WALLABY photometry: ${slices.length} galax${slices.length > 1 ? 'ies' : 'y'}`,
      description: 'CAAPR-equivalent photometry of WALLABY galaxies (CanDIAPL)', link: 'https://people.distributive.network/dandesjardins/wallaby-photometry-app/' };
    job.on('accepted', () => h.accepted(job.id));
    job.on('status', (s) => h.status(s));
    job.on('result', (ev) => h.result(ev.result, ev.sliceNumber));
    job.on('error', (ev) => h.error(ev));
    job.on('console', (ev) => h.console(ev));
    job.on('nofunds', () => h.log('no funds: top up the account or lower the offer', 'err'));
    const offer = parseFloat($('offer').value);
    return { cancel: () => job.cancel(), done: job.exec(Number.isFinite(offer) && offer >= 0 ? offer : 1) };
  },
};

// Dry run: the same events, with results built from the proof of concept's own measurements
const SimBackend = {
  async deploy(slices, h)
  {
    const timers = [];
    let left = slices.length, resolveDone;
    const done = new Promise((r) => { resolveDone = r; });
    const speed = parseFloat(query.get('simSpeed') || '0.05');
    setTimeout(() => h.accepted('sim-' + Math.random().toString(36).slice(2, 10)), 300);
    slices.forEach((s, n) =>
    {
      const t = (SECONDS.startup + (n % 4 + 1) * (SECONDS.compute + SECONDS.fetch) + Math.random() * 6) * 1000 * speed;
      timers.push(setTimeout(() => h.started(n + 1), t * 0.4));
      timers.push(setTimeout(() =>
      {
        h.result(JSON.stringify(fakeResult(JSON.parse(s.datum))), n + 1);
        if (--left === 0)
          resolveDone();
      }, t));
    });
    return { cancel: () => { timers.forEach(clearTimeout); resolveDone(); }, done };
  },
};
function gauss()
{
  let u = 0, v = 0;
  while (!u)
    u = Math.random();
  while (!v)
    v = Math.random();
  return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
}
function fakeResult(d)
{
  const g = galaxyById(d.id);
  const phot = [];
  let aperture;
  if (g.reference)
  {
    aperture = Object.assign({}, g.reference.aperture);
    aperture.semimaj_arcsec *= d.settings.expansion_factor / 1.25;
    for (const p of g.reference.photometry)
    {
      if (!d.settings.bands.includes(p.band))
        continue;
      const b = bandInfo(p.band);
      const noise = d.seed === g.seed ? 0 : gauss() * 0.15;  // replicates: the noise estimate's own scatter
      const err = p.ap_error * (1 + noise);
      const fac = 10 ** (0.4 * b.ext_r * d.ebv);
      phot.push({ band_name: p.band, ap_sum: p.ap_sum, ap_error: err, flux_extcorr: p.ap_sum * fac, error_extcorr: Math.abs(err) * fac,
        ext_factor: fac, mag_ab: b.zp_ab - 2.5 * Math.log10(p.ap_sum * fac), noise_method: p.noise_method });
    }
  }
  else
  {
    // live galaxies have no reference: a smooth late-type SED scaled with the HI size, clearly simulated
    aperture = { semimaj_arcsec: g.hi.maj_arcsec * 0.8, axial_ratio: Math.max(1, g.hi.maj_arcsec / Math.max(g.hi.min_arcsec, 1)), pos_angle: 90 - g.hi.pa };
    const peak = 0.05 * g.hi.maj_arcsec ** 2;
    for (const name of d.settings.bands)
    {
      const b = bandInfo(name);
      const mjy = peak * Math.exp(-0.5 * (Math.log10(b.micron / 1.6) / 0.55) ** 2) * (b.micron > 8 ? 2.5 : 1);
      const v = mjy / (10 ** (-0.4 * b.zp_ab) * 3631e3);
      phot.push({ band_name: name, ap_sum: v, ap_error: v * 0.05, flux_extcorr: v, error_extcorr: v * 0.05, ext_factor: 1, mag_ab: b.zp_ab - 2.5 * Math.log10(v), noise_method: 'simulated' });
    }
  }
  return { id: d.id, seed: d.seed, aperture, photometry: phot, stars_removed: {}, layers_fetched: Object.keys(d.urls), missing_layers: {},
    seconds: { aperture: 1 + Math.random() * 3, photometry: 4 + Math.random() * 9, fetch: 1 + Math.random() * 3, total: 7 + Math.random() * 12 },
    versions: { python: '3.13.2', numpy: '2.2.5', scipy: '1.14.1', astropy: '7.0.1' }, simulated: true };
}

async function deploy()
{
  const slices = await buildSlices();
  if (!slices.length)
    return;
  state.running = true;
  state.results.clear();
  state.active = null;
  renderResults();
  $('deployBtn').disabled = true;
  $('cancelBtn').disabled = false;
  const map = $('sliceMap');
  map.replaceChildren(...slices.map((s) => el('span', { title: `${s.id}, seed ${s.seed}` })));
  let done = 0;
  const setBar = () => { $('barFill').style.width = `${(100 * done / slices.length).toFixed(1)}%`; };
  setBar();
  const cfg = settings();
  log(`deploying ${slices.length} slice(s): ${cfg.bands.length} bands, expansion ${cfg.expansion_factor}, annulus ${cfg.annulus_inner} to ${cfg.annulus_outer}, stars ${cfg.star_removal ? 'removed' : 'kept'}${cfg.caapr_compat ? ', CAAPR-compatible' : ''}${state.mode === 'live' ? ', live cutouts' : ''}${SIMULATE ? ' (dry run)' : ''}`);
  const backend = SIMULATE ? SimBackend : RealBackend;
  try
  {
    const h = {
      accepted: (id) => log(`job accepted: ${String(id)}`, 'ok'),
      status: (s) => { if (s && Number.isFinite(s.distributed)) log(`status: ${s.distributed} distributed, ${s.computed || 0} computed`); },
      started: (n) => { const c = map.children[n - 1]; if (c && !c.className) c.className = 'run'; },
      result: (raw, n) =>
      {
        const c = map.children[n - 1];
        const e = addResult(raw, cfg);
        if (c)
          c.className = e ? 'done' : 'bad';
        done++;
        setBar();
        if (e)
          log(`result: ${e.gal.id} seed ${e.seed}, a = ${fmt(e.aperture.semimaj_arcsec, 1)}", ${fmt(e.seconds.total, 1)} s${e.simulated ? ' (simulated)' : ''}`, 'ok');
      },
      error: (ev) => log(`slice error: ${ev && ev.message ? String(ev.message).slice(0, 300) : 'unknown'}`, 'err'),
      console: (ev) => log(`[worker] ${ev && ev.message ? String(ev.message).slice(0, 300) : ''}`),
      log,
    };
    state.job = await backend.deploy(slices, h);
    await state.job.done;
    log(`finished: ${done} of ${slices.length} slices`, 'ok');
  }
  catch (e)
  {
    log(`deploy failed: ${e && e.message ? e.message : e}`, 'err');
  }
  finally
  {
    state.running = false;
    state.job = null;
    $('cancelBtn').disabled = true;
    updateEstimate();
  }
}

// ---------------------------------------------------------------------------
// step 4: results
// ---------------------------------------------------------------------------
function addResult(raw, cfg)
{
  let r;
  try
  {
    r = typeof raw === 'string' ? JSON.parse(raw) : raw;
  }
  catch (e)
  {
    log('a result was not valid JSON', 'err');
    return null;
  }
  if (!r || typeof r !== 'object' || !Array.isArray(r.photometry))
  {
    log('a result had no photometry', 'err');
    return null;
  }
  const gal = galaxyById(String(r.id));
  if (!gal)
  {
    log('a result named an unknown galaxy', 'err');
    return null;
  }
  const phot = {};
  for (const p of r.photometry)
  {
    const b = p && bandInfo(String(p.band_name));
    if (!b)
      continue;
    phot[b.name] = { ap_sum: num(p.ap_sum), ap_error: num(p.ap_error), flux: num(p.flux_extcorr), err: num(p.error_extcorr),
      ext: num(p.ext_factor), mag: num(p.mag_ab), method: String(p.noise_method || '') };
  }
  const ap = r.aperture || {};
  const e = { gal, seed: num(r.seed), phot, aperture: { semimaj_arcsec: num(ap.semimaj_arcsec), axial_ratio: num(ap.axial_ratio), pos_angle: num(ap.pos_angle) },
    seconds: { total: num(r.seconds && r.seconds.total), fetch: num(r.seconds && r.seconds.fetch), aperture: num(r.seconds && r.seconds.aperture),
      photometry: num(r.seconds && r.seconds.photometry) },
    stars: r.stars_removed && typeof r.stars_removed === 'object' ? Object.values(r.stars_removed).map(num).filter(Number.isFinite) : [],
    missing: r.missing_layers && typeof r.missing_layers === 'object' ? Object.keys(r.missing_layers).map(String) : [],
    versions: r.versions && typeof r.versions === 'object' ? Object.entries(r.versions).map(([k, v]) => `${String(k)} ${String(v)}`).join(', ') : '',
    simulated: Boolean(r.simulated), cfg, raw: r };
  state.results.set(`${gal.id}#${e.seed}`, e);
  if (!state.active)
    state.active = `${gal.id}#${e.seed}`;
  renderResults();
  return e;
}
function caaprFor(gal, bandName, run = 'A')
{
  const c = gal.caapr && gal.caapr[run] && gal.caapr[run].photom;
  if (!c)
    return null;
  const v = num(c[bandName]), err = num(c[bandName + '_ERR']);
  return Number.isFinite(v) ? { ap_sum: v, ap_error: err } : null;
}

function axes(svg, W, H, m, xd, yd, opts = {})
{
  const X = (v) => m.l + (W - m.l - m.r) * (opts.xlog ? (Math.log10(v) - Math.log10(xd[0])) / (Math.log10(xd[1]) - Math.log10(xd[0])) : (v - xd[0]) / (xd[1] - xd[0]));
  const Y = (v) => H - m.b - (H - m.t - m.b) * (opts.ylog ? (Math.log10(v) - Math.log10(yd[0])) / (Math.log10(yd[1]) - Math.log10(yd[0])) : (v - yd[0]) / (yd[1] - yd[0]));
  svg.append(sv('rect', { x: m.l, y: m.t, width: W - m.l - m.r, height: H - m.t - m.b, fill: '#fbfbfa', stroke: '#dde3e8' }));
  const ticks = (d, log) =>
  {
    if (log)
    {
      const out = [];
      for (let p = Math.floor(Math.log10(d[0])); p <= Math.ceil(Math.log10(d[1])); p++)
        for (const k of [1, 2, 5])
        {
          const v = k * 10 ** p;
          if (v >= d[0] * 0.999 && v <= d[1] * 1.001)
            out.push(v);
        }
      return out;
    }
    const step = (d[1] - d[0]) / 5;
    return Array.from({ length: 6 }, (_, i) => d[0] + i * step);
  };
  for (const v of opts.xticks || ticks(xd, opts.xlog))
  {
    svg.append(sv('line', { x1: X(v), x2: X(v), y1: m.t, y2: H - m.b, stroke: '#eef1f3' }));
    svg.append(sv('text', { x: X(v), y: H - m.b + 13, 'text-anchor': 'middle' }, opts.xfmt ? opts.xfmt(v) : sig(v, 2)));
  }
  for (const v of opts.yticks || ticks(yd, opts.ylog))
  {
    svg.append(sv('line', { x1: m.l, x2: W - m.r, y1: Y(v), y2: Y(v), stroke: '#eef1f3' }));
    svg.append(sv('text', { x: m.l - 5, y: Y(v) + 3.5, 'text-anchor': 'end' }, opts.yfmt ? opts.yfmt(v) : sig(v, 2)));
  }
  if (opts.xlabel)
    svg.append(sv('text', { x: (W + m.l - m.r) / 2, y: H - 3, 'text-anchor': 'middle' }, opts.xlabel));
  if (opts.ylabel)
    svg.append(sv('text', { x: 11, y: (H - m.b + m.t) / 2, 'text-anchor': 'middle', transform: `rotate(-90 11 ${(H - m.b + m.t) / 2})` }, opts.ylabel));
  return { X, Y };
}
function sedChart(e)
{
  const W = 560, H = 300, m = { l: 56, r: 12, t: 12, b: 34 };
  const svg = sv('svg', { viewBox: `0 0 ${W} ${H}`, role: 'img', 'aria-label': `Spectral energy distribution of ${e.gal.id}` });
  const pts = [];
  for (const b of state.catalogue.bands)
  {
    const p = e.phot[b.name];
    if (p && Number.isFinite(p.flux) && p.flux > 0)
      pts.push({ b, y: toMJy(p.flux, b), e: toMJy(p.err, b), kind: 'run' });
    const c = caaprFor(e.gal, b.name);
    if (c && c.ap_sum > 0)
    {
      const fac = 10 ** (0.4 * b.ext_r * e.gal.ebv);
      pts.push({ b, y: toMJy(c.ap_sum * fac, b), e: toMJy(Math.abs(c.ap_error) * fac, b), kind: 'caapr' });
    }
  }
  if (!pts.length)
  {
    svg.append(sv('text', { x: W / 2, y: H / 2, 'text-anchor': 'middle' }, 'no positive fluxes'));
    return svg;
  }
  const ys = pts.flatMap((p) => [p.y, Math.max(p.y - (p.e || 0), p.y * 0.5)]).filter((v) => v > 0);
  const lo = 10 ** Math.floor(Math.log10(Math.min(...ys)));
  const hi = 10 ** Math.ceil(Math.log10(Math.max(...pts.map((p) => p.y + (p.e || 0)))));
  const { X, Y } = axes(svg, W, H, m, [0.1, 30], [lo, hi], { xlog: true, ylog: true, xticks: [0.1, 0.2, 0.5, 1, 2, 5, 10, 20],
    xlabel: 'wavelength (µm)', ylabel: 'flux density (mJy)' });
  for (const p of pts)
  {
    const x = X(p.b.micron) + (p.kind === 'caapr' ? 5 : -5);
    const col = BAND_COLORS[state.catalogue.bands.indexOf(p.b)];
    if (Number.isFinite(p.e) && p.e > 0)
      svg.append(sv('line', { x1: x, x2: x, y1: Y(Math.max(p.y - p.e, lo)), y2: Y(Math.min(p.y + p.e, hi)), stroke: p.kind === 'caapr' ? '#9aa6b1' : col, 'stroke-width': 1.5 }));
    if (p.kind === 'run')
      svg.append(sv('circle', { cx: x, cy: Y(p.y), r: 4.5, fill: col }, undefined));
    else
      svg.append(sv('rect', { x: x - 4, y: Y(p.y) - 4, width: 8, height: 8, fill: '#fff', stroke: '#5b6772', 'stroke-width': 1.4 }));
  }
  svg.append(sv('circle', { cx: m.l + 14, cy: m.t + 12, r: 4.5, fill: BAND_COLORS[4] }));
  svg.append(sv('text', { x: m.l + 24, y: m.t + 15.5 }, 'this run'));
  if (pts.some((p) => p.kind === 'caapr'))
  {
    svg.append(sv('rect', { x: m.l + 86, y: m.t + 8, width: 8, height: 8, fill: '#fff', stroke: '#5b6772', 'stroke-width': 1.4 }));
    svg.append(sv('text', { x: m.l + 100, y: m.t + 15.5 }, 'CAAPR 4adead7'));
  }
  return svg;
}
function ratioChart(entries)
{
  const W = 440, H = 300, m = { l: 46, r: 10, t: 12, b: 34 };
  const svg = sv('svg', { viewBox: `0 0 ${W} ${H}`, role: 'img', 'aria-label': 'Flux ratio to CAAPR per band' });
  const bands = state.catalogue.bands;
  const yd = [0.8, 1.25];
  const { X, Y } = axes(svg, W, H, m, [-0.5, bands.length - 0.5], yd, { xticks: bands.map((_, i) => i), xfmt: (v) => BAND_LABELS[bands[Math.round(v)].name],
    yticks: [0.8, 0.9, 1.0, 1.1, 1.2], yfmt: (v) => v.toFixed(2), ylabel: 'this run / CAAPR' });
  svg.append(sv('line', { x1: m.l, x2: W - m.r, y1: Y(1), y2: Y(1), stroke: '#0b7a75', 'stroke-dasharray': '4 3' }));
  let n = 0;
  const seenB = new Set();
  for (const e of entries)
    bands.forEach((b, i) =>
    {
      const p = e.phot[b.name], c = caaprFor(e.gal, b.name), cB = caaprFor(e.gal, b.name, 'B');
      if (cB && c && !seenB.has(e.gal.id + b.name))
      {
        seenB.add(e.gal.id + b.name);
        const rb = cB.ap_sum / c.ap_sum;
        if (Number.isFinite(rb))
          svg.append(sv('line', { x1: X(i) - 8, x2: X(i) - 4, y1: Y(Math.min(Math.max(rb, yd[0]), yd[1])), y2: Y(Math.min(Math.max(rb, yd[0]), yd[1])), stroke: '#b3bcc4', 'stroke-width': 2 }));
      }
      if (!p || !c || !(c.ap_sum !== 0))
        return;
      const r = p.ap_sum / c.ap_sum;
      if (!Number.isFinite(r))
        return;
      n++;
      const clipped = r < yd[0] || r > yd[1];
      const y = Y(Math.min(Math.max(r, yd[0]), yd[1]));
      const jitter = ((e.gal.id.charCodeAt(e.gal.id.length - 1) % 7) - 3) * 1.6;
      const dot = sv('circle', { cx: X(i) + 3 + jitter, cy: y, r: 3.4, fill: BAND_COLORS[i], 'fill-opacity': 0.85, stroke: clipped ? '#b3261e' : 'none', 'stroke-width': 1.5 });
      dot.append(sv('title', {}, `${e.gal.id} ${BAND_LABELS[b.name]}: ${r.toFixed(4)}`));
      svg.append(dot);
    });
  if (!n)
    svg.append(sv('text', { x: (W + m.l) / 2, y: H / 2, 'text-anchor': 'middle' }, 'no CAAPR reference for these galaxies'));
  svg.append(sv('text', { x: W - m.r - 4, y: m.t + 14, 'text-anchor': 'end' }, 'grey ticks: CAAPR run B / run A'));
  return svg;
}
function drawEllipse(ctx, cx, cy, a, q, angleDeg, style)
{
  if (!(a > 0))
    return;
  ctx.save();
  ctx.strokeStyle = style.color;
  ctx.lineWidth = style.width || 1.6;
  ctx.setLineDash(style.dash || []);
  ctx.beginPath();
  // the module's angle runs from +column toward +row with rows south to north; on screen rows run downward
  ctx.ellipse(cx, cy, a, a / Math.max(q, 1e-3), -angleDeg * Math.PI / 180, 0, 2 * Math.PI);
  ctx.stroke();
  ctx.restore();
}
async function renderView(e)
{
  const cv = $('view');
  const ctx = cv.getContext('2d');
  const N = cv.width;
  ctx.fillStyle = '#05080b';
  ctx.fillRect(0, 0, N, N);
  let scale;
  if (e.gal.view)
  {
    const src = DATA + e.gal.view.src;
    if (!state.views[src])
      state.views[src] = new Promise((resolve) => { const im = new Image(); im.crossOrigin = 'anonymous'; im.onload = () => resolve(im); im.onerror = () => resolve(null); im.src = src; });
    const im = await state.views[src];
    if (state.active !== `${e.gal.id}#${e.seed}`)
      return;
    if (im)
      ctx.drawImage(im, 0, 0, N, N);
    scale = e.gal.view.arcsec_per_px * e.gal.view.px / N;
  }
  else
    scale = e.gal.field_arcsec / N;
  const c = N / 2, a = e.aperture.semimaj_arcsec / scale;
  // WALLABY HI ellipse (PA east of north) for context
  const hiA = e.gal.hi.maj_arcsec / scale, hiB = e.gal.hi.min_arcsec / scale, pa = e.gal.hi.pa * Math.PI / 180;
  ctx.save();
  ctx.strokeStyle = 'rgba(120,200,255,.7)';
  ctx.setLineDash([2, 4]);
  ctx.beginPath();
  ctx.ellipse(c, c, hiA, hiB, Math.atan2(-Math.cos(pa), -Math.sin(pa)), 0, 2 * Math.PI);
  ctx.stroke();
  ctx.restore();
  drawEllipse(ctx, c, c, a, e.aperture.axial_ratio, e.aperture.pos_angle, { color: '#ffffff', width: 2 });
  drawEllipse(ctx, c, c, a * e.cfg.annulus_inner, e.aperture.axial_ratio, e.aperture.pos_angle, { color: 'rgba(255,255,255,.55)', width: 1 });
  drawEllipse(ctx, c, c, a * e.cfg.annulus_outer, e.aperture.axial_ratio, e.aperture.pos_angle, { color: 'rgba(255,255,255,.55)', width: 1 });
  const ca = e.gal.caapr && e.gal.caapr.A && e.gal.caapr.A.aperture;
  if (ca)
    drawEllipse(ctx, c, c, ca.semimaj_arcsec / scale, ca.axial_ratio, ca.pos_angle, { color: '#ffb547', width: 1.6, dash: [6, 4] });
  ctx.fillStyle = 'rgba(255,255,255,.85)';
  ctx.font = '11px ui-monospace, Menlo, monospace';
  ctx.fillText(`${e.gal.id}   ${Math.round(N * scale)}" field`, 8, N - 10);
  ctx.textAlign = 'center';
  ctx.fillText('N', N / 2, 14);
  ctx.textAlign = 'left';
  ctx.fillText('E', 6, N / 2 + 4);
}
function renderDetail(e)
{
  $('sedTitle').textContent = `Spectral energy distribution: ${e.gal.id}, seed ${e.seed}${e.simulated ? ' (simulated)' : ''}`;
  $('sed').replaceChildren(sedChart(e));
  renderView(e);
  const ca = e.gal.caapr && e.gal.caapr.A && e.gal.caapr.A.aperture;
  const lines = [
    `galaxy    ${e.gal.name} (${e.gal.field})`,
    `aperture  a = ${fmt(e.aperture.semimaj_arcsec, 1)}", b/a = ${fmt(1 / e.aperture.axial_ratio, 3)}, angle ${fmt(e.aperture.pos_angle, 1)}°`,
    ca ? `CAAPR     a = ${fmt(ca.semimaj_arcsec, 1)}" (ratio ${fmt(e.aperture.semimaj_arcsec / ca.semimaj_arcsec, 4)})` : 'CAAPR     no reference (live galaxy)',
    `seed      ${e.seed}`,
    `time      ${fmt(e.seconds.total, 1)} s (fetch ${fmt(e.seconds.fetch, 1)}, aperture ${fmt(e.seconds.aperture, 1)}, photometry ${fmt(e.seconds.photometry, 1)})`,
    `stars     ${e.stars.length ? `${Math.max(...e.stars)} removed per band` : 'not removed'}`,
    `E(B-V)    ${fmt(e.gal.ebv, 4)}`,
    e.missing.length ? `missing   ${e.missing.join(', ')}` : 'layers    all fetched',
    `runtime   ${e.versions || 'n/a'}`,
  ];
  $('runInfo').replaceChildren(...lines.map((t) => el('div', { text: t })));
}
function renderResults()
{
  const entries = [...state.results.values()];
  $('dlJson').disabled = $('dlCsv').disabled = !entries.length;
  $('ratio').replaceChildren(ratioChart(entries));
  const t = $('resTable');
  if (!entries.length)
  {
    t.replaceChildren();
    $('sed').replaceChildren();
    $('runInfo').textContent = 'Results appear here as slices come back.';
    const cv = $('view');
    cv.getContext('2d').clearRect(0, 0, cv.width, cv.height);
    return;
  }
  const bands = state.catalogue.bands;
  t.replaceChildren(
    el('thead', {}, el('tr', {}, [el('th', { text: 'galaxy' }), el('th', { text: 'seed' }), el('th', { text: 'a (")' }), el('th', { text: 'a / CAAPR' }),
      ...bands.map((b) => el('th', { text: `${BAND_LABELS[b.name]} mag` })), el('th', { text: 'median ratio' }), el('th', { text: 's' })])),
    el('tbody', {}, entries.map((e) =>
    {
      const key = `${e.gal.id}#${e.seed}`;
      const ca = e.gal.caapr && e.gal.caapr.A && e.gal.caapr.A.aperture;
      const ratios = bands.map((b) => { const p = e.phot[b.name], c = caaprFor(e.gal, b.name); return p && c ? p.ap_sum / c.ap_sum : NaN; }).filter(Number.isFinite).sort((x, y) => x - y);
      const med = ratios.length ? ratios[Math.floor(ratios.length / 2)] : NaN;
      const tr = el('tr', { class: key === state.active ? 'active' : '' }, [
        el('td', { text: e.gal.id + (e.simulated ? ' *' : '') }), el('td', { text: String(e.seed) }),
        el('td', { text: fmt(e.aperture.semimaj_arcsec, 1) }), el('td', { text: ca ? fmt(e.aperture.semimaj_arcsec / ca.semimaj_arcsec, 3) : 'n/a' }),
        ...bands.map((b) => el('td', { text: e.phot[b.name] ? fmt(e.phot[b.name].mag, 2) : '' })),
        el('td', { text: Number.isFinite(med) ? med.toFixed(4) : 'n/a' }), el('td', { text: fmt(e.seconds.total, 1) }),
      ]);
      tr.addEventListener('click', () => { state.active = key; renderResults(); });
      return tr;
    })));
  const act = state.results.get(state.active) || entries[0];
  renderDetail(act);
}
function download(name, text, type)
{
  const a = el('a', { href: URL.createObjectURL(new Blob([text], { type })), download: name });
  document.body.append(a);
  a.click();
  a.remove();
}
function downloadJson()
{
  const out = [...state.results.values()].map((e) => ({ galaxy: e.gal.id, field: e.gal.field, ra: e.gal.ra, dec: e.gal.dec, ebv: e.gal.ebv,
    seed: e.seed, settings: e.cfg, simulated: e.simulated, result: e.raw }));
  download(`wallaby-photometry-${Date.now()}.json`, JSON.stringify({ module: state.catalogue.module, results: out }, null, 1), 'application/json');
}
function downloadCsv()
{
  const rows = ['galaxy,seed,band,micron,ap_sum,ap_error,flux_mjy,error_mjy,mag_ab,noise_method,caapr_ap_sum,caapr_ap_error,ratio_to_caapr,semimaj_arcsec,axial_ratio,pos_angle,simulated'];
  for (const e of state.results.values())
    for (const b of state.catalogue.bands)
    {
      const p = e.phot[b.name];
      if (!p)
        continue;
      const c = caaprFor(e.gal, b.name);
      rows.push([e.gal.id, e.seed, b.name, b.micron, p.ap_sum, p.ap_error, toMJy(p.flux, b), toMJy(p.err, b), p.mag, p.method,
        c ? c.ap_sum : '', c ? c.ap_error : '', c ? p.ap_sum / c.ap_sum : '', e.aperture.semimaj_arcsec, e.aperture.axial_ratio, e.aperture.pos_angle, e.simulated]
        .map((v) => (typeof v === 'number' ? (Number.isFinite(v) ? +v.toPrecision(9) : '') : String(v).replace(/[",\n]/g, ' '))).join(','));
    }
  download(`wallaby-photometry-${Date.now()}.csv`, rows.join('\n') + '\n', 'text/csv');
}

// ---------------------------------------------------------------------------
// start
// ---------------------------------------------------------------------------
async function start()
{
  $('modePill').hidden = !SIMULATE;
  if (SIMULATE)
    $('deployBtn').textContent = 'Deploy (dry run)';
  for (const id of ['fieldFilter', 'minSize', 'sortBy', 'search'])
    $(id).addEventListener('input', renderChooser);
  $('modeDemo').addEventListener('click', () => setMode('demo').catch((e) => log(String(e.message), 'err')));
  $('modeLive').addEventListener('click', () => setMode('live').catch((e) => log(`could not load the catalogue: ${e.message}`, 'err')));
  $('selAll').addEventListener('click', () =>
  {
    for (const g of visibleGalaxies())
    {
      if (state.mode === 'live' && state.selected.size >= MAX_LIVE)
        break;
      state.selected.add(g.id);
    }
    renderChooser();
  });
  $('selNone').addEventListener('click', () => { state.selected.clear(); renderChooser(); });
  $('seedMode').addEventListener('change', () => { $('seed').disabled = $('seedMode').value !== 'fixed'; });
  for (const id of ['replicates', 'expansion', 'annIn', 'annOut', 'minSemimaj', 'protect', 'stars', 'version', 'caaprCompat'])
    $(id).addEventListener('input', updateEstimate);
  $('addCg').addEventListener('click', () => cgRow());
  $('deployBtn').addEventListener('click', deploy);
  $('cancelBtn').addEventListener('click', () => { if (state.job) { state.job.cancel(); log('cancel requested', 'err'); } });
  $('dlJson').addEventListener('click', downloadJson);
  $('dlCsv').addEventListener('click', downloadCsv);
  let saved = [];
  try { saved = JSON.parse(localStorage.getItem('wallaby:groups') || '[]'); }
  catch (e) { saved = []; }
  (Array.isArray(saved) && saved.length ? saved : ['']).forEach((k) => cgRow(String(k)));
  try
  {
    state.catalogue = await getJson(`${DATA}catalogue.json`);
    $('catalogueNote').textContent = state.catalogue.note;
    renderBands();
    renderFields();
    renderChooser();
    renderResults();
  }
  catch (e)
  {
    $('catalogueSummary').textContent = `Could not load the catalogue: ${e.message}`;
  }
}
start();
