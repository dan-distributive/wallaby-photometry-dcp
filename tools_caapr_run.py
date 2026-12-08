# Python 2.7: run real CAAPR on the prepared maps (tools_prep.py layout), as DustPedia ran it but without star
# subtraction or extinction correction, so both pipelines see the same maps. One CAAPR run per galaxy (its own
# one-row source table and output dir), so a crash costs one galaxy. Usage (in the run dir):
#   python tools_caapr_run.py <out dir> <parallel 0|1> [starsub 0|1] [shard k/n]
import os, sys, time, resource, traceback, shutil
import CAAPR.CAAPR_Main
import CAAPR.CAAPR_Photom.CAAPR_Photom as CAAPR_Photom_module
# 4adead7 runs the IRSA extinction correction whatever extinction_corr says, and sets the band to NaN when IRSA is
# unreachable (as here: this Python 2.7 stack fails IRSA's certificate). Extinction is applied outside CAAPR in
# this comparison, so make the step a no-op, as extinction_corr=False intends.
CAAPR_Photom_module.ExtCorrrct = lambda pod, source_dict, band_dict, kwargs_dict: pod
out = os.path.abspath(sys.argv[1])
parallel = sys.argv[2] == '1'
starsub = len(sys.argv) > 3 and sys.argv[3] == '1'
lines = open('CAAPR_Source_Table.csv').read().strip().split('\n')
if len(sys.argv) > 4:
    k, n = [int(x) for x in sys.argv[4].split('/')]
    lines = [lines[0]] + [r for i, r in enumerate(lines[1:]) if i % n == k]
try:
    os.makedirs(out)
except OSError:
    pass  # another shard made it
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
    t = time.time()
    status = 'ok'
    try:
        CAAPR.CAAPR_Main.Run(bands_table_path='CAAPR_Band_Table.csv', sources_table_path=tab,
                             output_dir_path=odir, temp_dir_path=odir + '-temp', fit_apertures=True, polysub=True,
                             starsub=starsub, do_photom=True, extinction_corr=False, parallel=parallel, n_proc=4,
                             thumbnails=False, verbose=True, debug=False)
    except Exception:
        status = 'error: ' + traceback.format_exc().strip().split('\n')[-1]
        traceback.print_exc()
    open(os.path.join(odir, 'done'), 'w').write('%s\t%.1f\t%.0f\n' % (status, time.time() - t,
        resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1e3 + 0 * resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
    print('CAAPR-GALAXY %s %s %.1f s' % (name, status, time.time() - t))
    sys.stdout.flush()
print('CAAPR-DONE')
