# WALLABY photometry on DCP

Multiwavelength aperture photometry of WALLABY galaxies (GALEX FUV/NUV, DECaLS g/r/z, WISE W1 to W4), one
galaxy per task on the [Distributive Compute Protocol](https://dcp.dev). The measurement core is CAAPR's
method (Clark et al. 2018, [CAAPR](https://github.com/Stargrazer82301/CAAPR), the 2020 DustPedia version)
rewritten in Python 3 using only numpy, scipy and astropy, so it runs unchanged on a laptop and in
Pyodide inside DCP workers.

- **Launcher:** https://people.distributive.network/dandesjardins/wallaby-photometry-app/
  (`?simulate` for a dry run without DCP)
- **Write-up:** https://people.distributive.network/dandesjardins/wallaby-photometry/
- **Results and method details:** [RESULTS.md](RESULTS.md)

## Results in brief

On 20 WALLABY galaxies in 9 bands, against real CAAPR run under Python 2.7:

- Median flux ratio 1.000 in every band, within CAAPR's own run-to-run scatter.
- With both sides seeded (`caapr_compat=True`): 173 of 176 fluxes bit-identical to CAAPR, the other 3
  within 1 ulp; the remaining differences trace to native libraries (glibc log10, MINPACK, LAPACK).
- About 9 s per galaxy on one core in Pyodide, against ~19 core-minutes for the original setup.

## Layout

- `wallaby_phot/`: the photometry module (`pipeline.py`, `slice.py` is one DCP slice: cutout bytes in,
  AB magnitudes out).
- `app/`: the launcher (`index.html`, `app.js`) and the Pyodide work function (`work.py`);
  `app/tools/build_data.py` stages cutouts, the catalogue and the module image.
- `tools_*.py`, `compare*.py`, `run_local.py`: sample selection, cutout fetch, map prep, CAAPR runs and
  comparisons. `pyodide-test/`: the work function under Node + Pyodide.
- `results/`: CAAPR and port outputs used in RESULTS.md.

## Running a job

From Python, with the [DCP Python SDK](https://docs.dcp.dev) (`pip install dcp`, keystores in `~/.dcp`):

```sh
python launch_dcp.py J130555+033208 J130315-193958      # or --all for the 20 demo galaxies
```

The work function is plain Python; `wallaby_phot` travels in `job.fs`, and the client sends each galaxy's
cutout bytes in its slice, so workers need no network access. Set `DCP_GROUP=<attachKey>:<attachSecret>`
for a compute group. Results land in `results-dcp/`.

From the browser launcher: choose galaxies, set bands and aperture options, give a compute group, deploy. Jobs
use DCP's Pyodide worktime (`job.worktime = 'pyodide'`), with `wallaby_phot` shipped as a gzipped tar
image in the job arguments. Workers need `people.distributive.network` in their allowed origins (and
`www.legacysurvey.org` for live cutouts).

Imaging: Legacy Surveys (DECaLS, unWISE, GALEX). MIT licensed; see [LICENSE](LICENSE).
