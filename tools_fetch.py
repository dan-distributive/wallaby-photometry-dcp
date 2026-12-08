"""Client-side inputs for the PoC: Legacy Surveys cutouts (DECaLS grz, unWISE W1-W4, GALEX NUV/FUV), a Gaia DR3
star list and SFD E(B-V) per galaxy. Polite: one request at a time, 2 s apart, cached under data/raw/<id>/."""
import json, os, sys, time, urllib.parse, urllib.request
VIEWER = 'https://www.legacysurvey.org/viewer/fits-cutout'
GAIA = 'https://gea.esac.esa.int/tap-server/tap/sync'
IRSA = 'https://irsa.ipac.caltech.edu/cgi-bin/DUST/nph-dust'
UA = {'User-Agent': 'wallaby-photometry-poc/0.1'}

def get(url, path):
    if os.path.exists(path) and os.path.getsize(path) > 0:
        return False
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=120) as r, open(path + '.part', 'wb') as fh:
        fh.write(r.read())
    os.replace(path + '.part', path)
    time.sleep(2)
    return True

def field_arcsec(g):
    return min(720.0, max(300.0, 8.0 * g['ellMaj'] * 6.0))

def main(cands, outdir):
    for g in json.load(open(cands)):
        d = os.path.join(outdir, g['id'])
        os.makedirs(d, exist_ok=True)
        w = field_arcsec(g)
        grz_ps = 0.524 if w / 0.524 <= 1000 else 0.786
        layers = {'grz': ('ls-dr10', grz_ps, 'grz'), 'w12': ('unwise-neo7', 2.75, '12'),
                  'w34': ('unwise-w3w4', 2.75, '34'), 'galex': ('galex', 1.5, 'nf')}
        meta = {'id': g['id'], 'ra': g['ra'], 'dec': g['dec'], 'field_arcsec': w, 'layers': {}}
        for name, (layer, ps, bands) in layers.items():
            size = int(round(w / ps))
            q = urllib.parse.urlencode({'ra': f"{g['ra']:.6f}", 'dec': f"{g['dec']:.6f}", 'layer': layer,
                                        'pixscale': ps, 'size': size, 'bands': bands})
            get(f'{VIEWER}?{q}', os.path.join(d, name + '.fits'))
            meta['layers'][name] = {'layer': layer, 'pixscale': ps, 'size': size, 'bands': bands, 'url': f'{VIEWER}?{q}'}
        r_deg = w / 3600.0 / 2 ** 0.5
        adql = ("SELECT source_id, ra, dec, phot_g_mean_mag, parallax_over_error, pmra, pmra_error, pmdec, pmdec_error "
                "FROM gaiadr3.gaia_source "
                f"WHERE 1=CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{g['ra']:.6f},{g['dec']:.6f},{r_deg:.5f})) "
                "AND phot_g_mean_mag < 21")
        get(GAIA + '?' + urllib.parse.urlencode({'REQUEST': 'doQuery', 'LANG': 'ADQL', 'FORMAT': 'json', 'QUERY': adql}),
            os.path.join(d, 'gaia.json'))
        get(IRSA + '?' + urllib.parse.urlencode({'locstr': f"{g['ra']:.6f} {g['dec']:.6f} equ j2000", 'regSize': '5.0'}),
            os.path.join(d, 'dust.xml'))
        json.dump(meta, open(os.path.join(d, 'meta.json'), 'w'), indent=1)
        print(g['id'], w, grz_ps, flush=True)

if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
