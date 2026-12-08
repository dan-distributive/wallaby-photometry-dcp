"""
@file    build_data.py
         Builds the launcher's data folder (people public_html/wallaby-data/): the 20 proof-of-concept galaxies'
         Legacy Surveys cutouts and Gaia star lists, catalogue.json (those 20 with their CAAPR results from both
         reference runs and the port's own results), full.json (every WALLABY galaxy with offline SFD E(B-V) and
         the cutout geometry, for live runs), and the wallaby_phot module as the gzipped tar image the Pyodide
         worktime unpacks. The module comes from a git commit (default HEAD), never from the working tree.
         Usage: python -I build_data.py <out dir> <SFD maps dir> [commit]
@author  Dan Desjardins, with Claude
@date    2026-12-08
"""
import csv
import glob
import gzip
import io
import json
import math
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DATA = os.path.join(REPO, 'data')
VIEWER = 'https://www.legacysurvey.org/viewer/fits-cutout'
# effective wavelengths (micron): GALEX (Morrissey et al. 2007), DECam grz, WISE (Wright et al. 2010)
WAVELENGTH = {'GALEX_FUV': 0.1528, 'GALEX_NUV': 0.2271, 'DECaLS_g': 0.4770, 'DECaLS_r': 0.6420, 'DECaLS_z': 0.9260,
              'WISE_3.4': 3.368, 'WISE_4.6': 4.618, 'WISE_12': 12.082, 'WISE_22': 22.194}


def module_at(commit, dest):
    """Extract wallaby_phot at a commit into dest; returns the full commit hash."""
    full = subprocess.check_output(['git', '-C', REPO, 'rev-parse', commit], text=True).strip()
    tar = subprocess.check_output(['git', '-C', REPO, 'archive', full, 'wallaby_phot'])
    with tarfile.open(fileobj=io.BytesIO(tar)) as t:
        t.extractall(dest, filter='data')
    return full


# DCP workers cannot load astropy-iers-data from the package manager (they try a placeholder URL), and astropy
# needs it; the image carries it (wheel from PyPI, matching Pyodide 0.28's astropy 7.0.1)
IERS_WHEEL = os.environ.get('IERS_WHEEL')


def add_iers(t):
    """astropy_iers_data from IERS_WHEEL into the image under home/pyodide/ (tests left out)."""
    import zipfile
    if not IERS_WHEEL:
        raise SystemExit('set IERS_WHEEL to astropy_iers_data-0.2025.3.10.0.29.26-py3-none-any.whl')
    with zipfile.ZipFile(IERS_WHEEL) as z:
        for n in z.namelist():
            if n.startswith('astropy_iers_data/') and not n.endswith('/') and '/tests/' not in n:
                data = z.read(n)
                info = tarfile.TarInfo('home/pyodide/' + n)
                info.size, info.mode = len(data), 0o644
                t.addfile(info, io.BytesIO(data))


def image_tar(src_dir, out_path):
    """wallaby_phot as a gzipped tar rooted at home/pyodide/ (the Pyodide worktime extracts images at /)."""
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode='w', format=tarfile.USTAR_FORMAT) as t:
        for f in sorted(os.listdir(src_dir)):
            if f.endswith('.py') or f.startswith('LICENSE'):
                info = t.gettarinfo(os.path.join(src_dir, f), arcname=f'home/pyodide/wallaby_phot/{f}')
                info.uid = info.gid = 0
                info.uname = info.gname = ''
                info.mtime = 0
                with open(os.path.join(src_dir, f), 'rb') as fh:
                    t.addfile(info, fh)
        add_iers(t)
    with open(out_path, 'wb') as fh:
        fh.write(gzip.compress(buf.getvalue(), mtime=0))


def field_arcsec(ell_maj_pix):
    """As tools_fetch.py: 8 HI semi-major axes (6 arcsec pixels), between 300 and 720 arcsec."""
    return min(720.0, max(300.0, 8.0 * ell_maj_pix * 6.0))


def galactic_b(ra, dec):
    ra, dec = math.radians(ra), math.radians(dec)
    ra_gp, dec_gp = math.radians(192.85948), math.radians(27.12825)
    sb = math.sin(dec) * math.sin(dec_gp) + math.cos(dec) * math.cos(dec_gp) * math.cos(ra - ra_gp)
    return math.degrees(math.asin(sb))


def caapr_out(d):
    out = {}
    for g in sorted(glob.glob(os.path.join(d, '*'))):
        if not os.path.isdir(g):
            continue
        rec = {}
        for kind, pat in (('aperture', 'CAAPR_Aperture_Table_*.csv'), ('photom', 'CAAPR_Photom_Table_*.csv')):
            f = glob.glob(os.path.join(g, pat))
            rows = list(csv.DictReader(open(f[0]))) if f else []
            if rows:
                rec[kind] = {k: (float(v) if v not in ('', 'nan', 'NaN') else None) for k, v in rows[0].items() if k != 'name'}
        out[os.path.basename(g)] = rec
    return out


def clean(x):
    if isinstance(x, float):
        return None if not math.isfinite(x) else float(f'{x:.10g}')
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, list):
        return [clean(v) for v in x]
    return x


def main(out, sfd_dir, commit='HEAD'):
    os.makedirs(out, exist_ok=True)
    tmp = tempfile.mkdtemp()
    full_commit = module_at(commit, tmp)
    sys.path.insert(0, tmp)
    from wallaby_phot.slice import BANDS
    from wallaby_phot.stars import stars_from_gaia_json
    short = full_commit[:7]
    os.makedirs(os.path.join(out, 'module'), exist_ok=True)
    image = f'module/wallaby_phot-{short}-iers.tar.gz'
    image_tar(os.path.join(tmp, 'wallaby_phot'), os.path.join(out, image))

    from sfdmap2 import sfdmap
    sfd = sfdmap.SFDMap(sfd_dir, scaling=1.0)

    wcat = json.load(open(os.path.join(DATA, 'catalogue.json')))
    by_id = {g['id']: g for g in wcat['galaxies']}
    caapr = {k: caapr_out(os.path.join(DATA, 'caapr', 'run' + k, 'out')) for k in 'AB'}

    bands = [{'name': n, 'layer': b[0], 'plane': b[1], 'beam_arcsec': b[2], 'calib_error': b[3],
              'consider_aperture': b[4], 'zp_ab': b[5], 'ext_r': b[6], 'micron': WAVELENGTH[n]} for n, b in BANDS.items()]

    demo = []
    for d in sorted(glob.glob(os.path.join(DATA, 'raw', 'WALLABY_*'))):
        meta = json.load(open(os.path.join(d, 'meta.json')))
        wid = meta['id']
        name = wid.replace('WALLABY_', '')
        g = by_id[wid]
        dst = os.path.join(out, 'raw', name)
        os.makedirs(dst, exist_ok=True)
        files = {}
        for layer in ('grz', 'w12', 'w34', 'galex'):
            src = os.path.join(d, layer + '.fits')
            if os.path.exists(src):
                shutil.copyfile(src, os.path.join(dst, layer + '.fits'))
                files[layer] = f'raw/{name}/{layer}.fits'
        stars = stars_from_gaia_json(json.load(open(os.path.join(d, 'gaia.json'))))
        json.dump(clean(stars), open(os.path.join(dst, 'stars.json'), 'w'), separators=(',', ':'))
        import re
        ebv = float(re.search(r'<refPixelValueSFD>\s*([0-9.]+)', open(os.path.join(d, 'dust.xml')).read()).group(1))
        ref_path = os.path.join(DATA, 'bench-final', name + '.json')
        ref = json.load(open(ref_path)) if os.path.exists(ref_path) else None
        demo.append(clean({
            'id': name, 'name': g['name'], 'field': g['field'], 'ra': meta['ra'], 'dec': meta['dec'],
            'hi': {'maj_arcsec': g['ellMaj'] * 6.0, 'min_arcsec': g['ellMin'] * 6.0, 'pa': g['ellPa']},
            'vsys': g.get('vsys'), 'flux_hi': g.get('fSum'), 'field_arcsec': meta['field_arcsec'],
            'grz_pixscale': meta['layers']['grz']['pixscale'], 'ebv': ebv, 'ebv_source': 'IRSA SFD reference pixel',
            'seed': int.from_bytes(name.encode()[-4:], 'big'), 'files': files, 'stars': f'raw/{name}/stars.json',
            'n_stars': len(stars), 'urls': {k: v['url'] for k, v in meta['layers'].items()},
            'caapr': {k: caapr[k].get(name, {}) for k in 'AB'},
            'reference': None if ref is None else {
                'aperture': ref['aperture'],
                'photometry': [{'band': p['band_name'], 'ap_sum': p['ap_sum'], 'ap_error': p['ap_error'],
                                'noise_method': p.get('noise_method')} for p in ref['photometry']]},
        }))

    full = []
    for g in wcat['galaxies']:
        w = field_arcsec(g['ellMaj'])
        full.append([g['id'].replace('WALLABY_', ''), g['field'], round(g['ra'], 6), round(g['dec'], 6),
                     round(g['ellMaj'] * 6.0, 2), round(g['ellMin'] * 6.0, 2), round(g['ellPa'], 1), g.get('flag', 0),
                     round(float(sfd.ebv(g['ra'], g['dec'])), 4), round(w, 1), round(galactic_b(g['ra'], g['dec']), 1)])
    json.dump({'columns': ['id', 'field', 'ra', 'dec', 'hi_maj_arcsec', 'hi_min_arcsec', 'hi_pa', 'flag', 'ebv_sfd',
                           'field_arcsec', 'gal_b'],
               'ebv_source': 'SFD (1998) maps via sfdmap2, original scale (as IRSA refPixelValueSFD, within 0.0013 mag)',
               'releases': wcat.get('releases'), 'rows': full},
              open(os.path.join(out, 'full.json'), 'w'), separators=(',', ':'))

    cat = {'created': subprocess.check_output(['date', '-u', '+%Y-%m-%dT%H:%M:%SZ'], text=True).strip(),
           'module': {'commit': full_commit, 'image': image}, 'viewer': VIEWER, 'bands': bands,
           'note': ('20 WALLABY galaxies from the proof of concept: Legacy Surveys cutouts (DECaLS DR10 grz, unWISE W1 to W4, '
                    'GALEX NUV/FUV) staged on this host, with CAAPR 4adead7 results from two runs for comparison.'),
           'galaxies': demo}
    json.dump(cat, open(os.path.join(out, 'catalogue.json'), 'w'), separators=(',', ':'))
    print(f'module {short} -> {image}; {len(demo)} demo galaxies; {len(full)} in full.json')


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else 'HEAD')
