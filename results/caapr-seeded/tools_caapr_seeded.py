# Python 2.7: real CAAPR 4adead7, seeded and deterministic, on the prepared maps (tools_prep.py layout).
# Usage (in the run dir): python tools_caapr_seeded.py <out dir> [shard k/n]
# Changes to how CAAPR runs, none to what it computes:
# - np.random.seed(seed) before each galaxy, seed = the last 4 bytes of the name as a big-endian integer (the
#   port's seed); CAAPR's random calls are all np.random (legacy MT19937 RandomState);
# - serial mode (parallel=False): the bands run in the band dictionary's order, so the random stream is
#   consumed in a fixed order (in parallel mode each pool worker has its own copy of the stream);
# - each band's aperture and photometry subpipelines are wrapped so an exception drops the band, as CAAPR's
#   parallel pool does silently (serial CAAPR would instead stop the galaxy); every exception is logged;
# - time.sleep is a no-op (its 5*np.random.rand() argument is still drawn);
# - the IRSA extinction step is a no-op (4adead7 ignores extinction_corr=False and NaNs bands when IRSA fails);
# - every aperture and photometry result is also written at full precision (repr) to results.json.
import os, sys, time, json, traceback, shutil
import numpy as np
import CAAPR.CAAPR_Main
import CAAPR.CAAPR_Aperture.CAAPR_Aperture as AP
import CAAPR.CAAPR_Photom.CAAPR_Photom as PH
import CAAPR.CAAPR_Pipeline.CAAPR_Pipeline as PL
import CAAPR.CAAPR_IO.CAAPR_IO as IO

for m in (AP, PH):
    m.time.sleep = lambda s: None
PH.ExtCorrrct = lambda pod, source_dict, band_dict, kwargs_dict: pod
EXC = []
FULL = {}


def guarded(fn, stage):
    def g(source_dict, band_dict, kwargs_dict):
        try:
            out = fn(source_dict, band_dict, kwargs_dict)
        except Exception:
            EXC.append({'stage': stage, 'band': band_dict['band_name'], 'traceback': traceback.format_exc()})
            return None
        FULL.setdefault(stage, []).append(dict((k, repr(v)) for k, v in (out or {}).items()))
        return out
    return g
PL.CAAPR.CAAPR_Aperture.SubpipelineAperture = guarded(AP.SubpipelineAperture, 'aperture')
PL.CAAPR.CAAPR_Photom.SubpipelinePhotom = guarded(PH.SubpipelinePhotom, 'photom')
_rec_ap = IO.RecordAperture
def rec_ap(aperture_combined, source_dict, kwargs_dict):
    FULL['combined'] = [repr(x) for x in aperture_combined[:3]]
    return _rec_ap(aperture_combined, source_dict, kwargs_dict)
IO.RecordAperture = rec_ap
PL.CAAPR.CAAPR_IO.RecordAperture = rec_ap

out = os.path.abspath(sys.argv[1])
lines = open('CAAPR_Source_Table.csv').read().strip().split('\n')
if len(sys.argv) > 2:
    k, n = [int(x) for x in sys.argv[2].split('/')]
    lines = [lines[0]] + [r for i, r in enumerate(lines[1:]) if i % n == k]
try:
    os.makedirs(out)
except OSError:
    pass
for row in lines[1:]:
    name = row.split(',')[0]
    odir = os.path.join(out, name)
    if os.path.exists(os.path.join(odir, 'done')):
        continue
    if os.path.isdir(odir):
        shutil.rmtree(odir)
    os.makedirs(odir)
    tab = os.path.join(odir, 'source.csv')
    open(tab, 'w').write(lines[0] + '\n' + row + '\n')
    seed = int(name[-4:].encode('hex'), 16)
    np.random.seed(seed)
    del EXC[:]
    FULL.clear()
    t = time.time()
    status = 'ok'
    try:
        CAAPR.CAAPR_Main.Run(bands_table_path='CAAPR_Band_Table.csv', sources_table_path=tab,
                             output_dir_path=odir, temp_dir_path=odir + '-temp', fit_apertures=True, polysub=True,
                             starsub=False, do_photom=True, extinction_corr=False, parallel=False, n_proc=1,
                             thumbnails=False, verbose=True, debug=False)
    except Exception:
        status = 'error: ' + traceback.format_exc().strip().split('\n')[-1]
        traceback.print_exc()
    json.dump({'seed': seed, 'status': status, 'seconds': time.time() - t, 'exceptions': EXC, 'full': FULL},
              open(os.path.join(odir, 'results.json'), 'w'), indent=1)
    open(os.path.join(odir, 'done'), 'w').write('%s\t%.1f\n' % (status, time.time() - t))
    print('CAAPR-GALAXY %s %s %.1f s exceptions=%d' % (name, status, time.time() - t, len(EXC)))
    sys.stdout.flush()
print('CAAPR-DONE')
