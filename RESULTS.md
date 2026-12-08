# WALLABY photometry on DCP: results

2026-12-08. Follows ASSESSMENT.md, route (c3): CAAPR's photometry core rewritten as lean Python 3 that uses
only packages Pyodide ships, checked against real CAAPR on the same maps, and run as a DCP-style work
was published.

**Bottom line.** The port (`wallaby_phot/`, about 1,100 lines against CAAPR's 4,100 plus its vendored PTS)
reproduces CAAPR on 20 WALLABY galaxies in 9 bands about as closely as CAAPR reproduces itself between two
runs. After the performance work it runs unchanged in Pyodide 0.29 at 2.7 to 18.6 s per galaxy (mean 8.8 s)
with a wasm heap under 390 MB, and natively uses 40 to 50 times less CPU than CAAPR on the same maps. Four apertures out of 20 differ, three of them because CAAPR silently
drops a band (a CAAPR bug, below).

## What was built

- **Sample.** 20 flag-0 WALLABY galaxies from our catalogue (Hydra, NGC 4636, NGC 4808 and NGC 5044
  fields, inside DECaLS DR10), five HI-size quintiles by two flux halves (`tools_select.py`). HI semi-major
  axes 4.4 to 19 px (26 to 115").
- **Cutouts** (`tools_fetch.py`). Legacy Surveys viewer, one field of 8 HI semi-major axes (300 to 720"):
  DECaLS grz (`ls-dr10`, 0.524 or 0.786"/px), unWISE W1-W4 (`unwise-neo7`, `unwise-w3w4`, 2.75"/px), GALEX
  NUV/FUV (`galex`, 1.5"/px). Plus a Gaia DR3 list (TAP) and SFD E(B-V) (IRSA) per galaxy. 136 MB in all.
- **Maps** (`tools_prep.py`). One 2-D map per band, in per-pixel units, zero-padding set to NaN, CDELT-only
  WCS. Both pipelines read exactly these 174 files (6 band maps are empty: no GALEX coverage for 2
  galaxies, no g or r for 2 others).
- **The port** (`wallaby_phot/`). `geometry.py` is ChrisFuncs' ellipse and annulus sums, masks,
  contiguous-pixel search, ellipse fit and sigma clip. `pipeline.py` follows CAAPR 4adead7 step by step:
  shape from contiguous >4 sigma pixels, 5th-order polynomial sky, SNR=2 size by coarse scan plus
  differential evolution on a map smoothed to 2 beams, beam deconvolution, band combination with the 1.25
  expansion, beam-convolved photometric aperture, 1.25 to 1.601 annulus, 100 random sky apertures with the
  mini-aperture power-law extrapolation as fallback. Seeded. `stars.py` removes Gaia stars (optional).
  `slice.py` is one DCP slice: raw cutout bytes in, AB magnitudes with Galactic extinction out.
- **Reference.** Real CAAPR 4adead7 (Chris Clark, May 2020: the DustPedia method) with ChrisFuncs 906ae10,
  Python 2.7 from conda-forge (numpy 1.16, scipy 1.2, astropy 2.0, photutils 0.4), on an x86 VM, DustPedia
  band settings, 4 processes per galaxy, star subtraction and extinction off on both sides
  (`tools_caapr_run.py`). Run twice (A and B) to measure CAAPR's own scatter.
- **Pyodide** (`pyodide-test/work.js`). Node 22 with Pyodide 0.29 (numpy 2.2.5, scipy 1.14.1, astropy
  7.0.1): fetch the four cutouts by URL, run `slice.run_slice`, return JSON.

## Comparison (results/)

Flux, error and pull = (port - CAAPR) / CAAPR error, per band, 20 galaxies:

| band | n | median flux ratio | median abs pull | within 1 sigma | median error ratio |
|---|---|---|---|---|---|
| GALEX FUV | 17 | 1.000 | 0.04 | 0.94 | 0.99 |
| GALEX NUV | 17 | 1.000 | 0.04 | 0.94 | 1.04 |
| DECaLS g | 20 | 1.000 | 0.03 | 0.85 | 1.04 |
| DECaLS r | 18 | 1.000 | 0.01 | 0.94 | 0.97 |
| DECaLS z | 20 | 1.000 | 0.01 | 0.85 | 1.09 |
| W1 | 20 | 1.000 | 0.02 | 0.95 | 1.06 |
| W2 | 20 | 1.000 | 0.02 | 0.95 | 0.96 |
| W3 | 20 | 1.000 | 0.05 | 0.95 | 0.99 |
| W4 | 20 | 1.000 | 0.01 | 1.00 | 0.99 |

Baselines with the same statistics:
- **CAAPR against itself** (run B vs A): flux ratio 1.000 in every band, median abs pull 0.00 to 0.04,
  95 to 100% within 1 sigma, error ratio 0.95 to 1.07, aperture ratio 0.997 to 1.027.
- **The port against itself** (another seed): median abs pull 0.01 to 0.02, aperture ratio 0.989 to 1.009,
  error ratio 0.94 to 1.06.

**Apertures.** 15 of 20 agree within 1% in semi-major axis (16 within 2%), with the same axial ratio and
angle. The four that differ:
- J130718 (+15%), J131858 (+10%) and J133819 (+10%): CAAPR's W1 shape fit died inside the multiprocessing
  pool. Its log has "Fitting ellipse" but no "Ellipse angle" line, so W1 never reached the band
  combination, and the final aperture came from a smaller band. The same happened to W1 in two more
  galaxies, where it did not change the result. All five are galaxies where W1 has no contiguous detection
  and CAAPR fits an ellipse to its round erosion structure; the exact Python 2.7 failure was not pinned
- J130413 (-10%): the one galaxy where the polynomial sky was applied in the shape step; CAAPR fits it with
  LevMarLSQFitter, the port with LinearLSQFitter.

On the 16 galaxies with matching apertures (138 band measurements): median abs pull 0.012, 98.6% within
1 sigma, worst 1.5 sigma, flux ratio 0.987 to 1.008 (5th to 95th percentile). Nearly all the larger pulls
come from the four aperture cases (worst: J130718 z, flux x2.4 in the larger aperture).

**Pyodide vs native port**, same galaxies and seeds: apertures within 0.4%, fluxes within the seed-to-seed
scatter (scipy 1.14 in Pyodide vs 1.18 natively draws differential evolution differently).

## Deliberate deviations from CAAPR

- No PTS AstroMagic. Optional Gaia DR3 star removal instead (`stars.py`: stars by parallax or proper motion
  over 3 sigma, or G < 17; masks scaled with G; refilled by Gaussian NaN interpolation). On J130315 it removed
  31 stars and lowered grz fluxes by 8 to 10%. Not validated against PTS, because PTS cannot run (below).
- Polynomial sky with LinearLSQFitter instead of LevMarLSQFitter (the model is linear in its coefficients).
- Seeded random numbers (CAAPR is unseeded); `skimage.measure.block_reduce` replaced by an identical numpy
  block mean, so scikit-image (which pulls in matplotlib and 20 other packages) is not needed.
- No multiprocessing, no thumbnails, no CSV tables; JSON out.
- Extinction from E(B-V) passed in the slice, with fixed coefficients (Legacy Surveys DR10 for grz and WISE,
  Wyder et al. 2007 for GALEX), instead of a per-band IRSA query during the run.
- Kept on purpose, as CAAPR does: the polynomial-sky mask is centred with a hard-coded factor 0.5 whatever
  the downsampling; `gaussian_filter` is given a FWHM as its sigma; NaN fractions that can never trigger.
  Fixing these would change results; they are listed for the team to decide.
- CAAPR master's behaviour is available with `version='master'` (see below).

## Findings about CAAPR, and the data

- **CAAPR master (since c2f593e, a 2020 contributor commit, merged 2022) cannot fit apertures on flat
  skies.** On that branch PolySub no longer sets `pod['sky_poly']` when the polynomial does not help, and
  the aperture step then raises KeyError. In parallel mode the band disappears silently; in serial mode CAAPR
  crashes. On the viewer cutouts (already sky-subtracted) that is every band. Chris Clark's 4adead7 is
  unaffected. Which commit a team runs matters.
- **4adead7 ignores `extinction_corr=False`** and queries IRSA per band anyway; when IRSA is unreachable
  (as from this 2.7 stack, which fails IRSA's TLS certificate) it retries 10 times, sets the band to NaN and
  crashes formatting the NaN, so GALEX and W1/W2 silently vanish. Patched to a no-op for the comparison.
- **PTS star subtraction no longer runs**: its VizieR queries (astroquery 0.3, retired u-strasbg.fr domain)
  return nothing, so CAAPR stops in `PreCatalogue` on every galaxy.
- **CAAPR reads the pixel size from `wcs.cdelt`**, which astropy sets to 1 degree when the header has a CD
  matrix: with CD-matrix maps every source looks unresolved and the photometry is NaN.
- **Legacy Surveys viewer**: resampled grz cutouts preserve surface brightness, not flux (at 0.524"/px
  multiply by 4); the GALEX layer is a coadd of background-subtracted count rate per pixel (zero points
  20.08 NUV, 18.82 FUV); unWISE is Vega nanomaggies. Four parallel requests drew an HTTP 429 (rate
  limit); sequential with back-off was fine.
- **Field size drives the error bars.** With fields of 8 HI semi-major axes, over half the band measurements
  could not place 100 full-size sky apertures and fell back to extrapolation, in CAAPR as in the port.

## Cost per galaxy

| | per galaxy | memory |
|---|---|---|
| Port, native (1 core, laptop), optimised | 0.9 to 7.9 s, mean 3.7 s (process 4.5 s with start-up) | 193 to 408 MB RSS |
| Port in Pyodide (Node, 1 core), optimised | 2.7 to 18.6 s compute, mean 8.8 s; plus 2.5 s Pyodide start, ~2.5 s imports, 2 to 6 s fetch | wasm heap 225 to 389 MB |
| CAAPR 4adead7 (4 processes) | 423 CPU-s for two galaxies that take the optimised port 8.5 s (10.0 s with process start) | 375 MB per process |
| The team's figure today | ~19 core-min (8 h on 8 cores for 200) | |

In Pyodide, 10,000 galaxies is about 25 core-hours of compute (about 45 with start-up and fetch per slice),
against ~3,000 for the team's current setup (his maps and fields are likely bigger, so this is a lower bound until
timed on his inputs).

## Performance work (2026-12-08)

All 20 galaxies, same seeds. Every output field is bit-identical to the unoptimised port (b1c041b), natively
and in Pyodide (`diff_outputs.py`: 0 differing fields), so the CAAPR comparison above is unchanged
(`compare.py` summary identical). No optimisation changed a floating-point operation or its order.

| | before (b1c041b) | after | |
|---|---|---|---|
| Native, measurement, 20 galaxies | 840 s (3.8 to 122 s each) | 74 s (0.9 to 7.9 s) | x11.4 |
| Native, process wall, 20 galaxies | 862 s | 89 s | x9.7 |
| Native, peak RSS (worst galaxy) | 599 MB | 408 MB | -32% |
| Pyodide, compute, 20 galaxies | 1,607 s (11.8 to 215 s each) | 176 s (2.7 to 18.6 s) | x9.1 |
| Pyodide, wasm heap (worst of the 5 largest) | 561 MB | 389 MB | -31% |
| Pyodide, start-up (load Pyodide + numpy, scipy, astropy) | 2.6 to 3.5 s | 2.5 s | |
| Fetch, 4 cutouts (3 galaxies) | 3.2 to 24.8 s (sequential, 429 back-off) | 1.9 to 6.2 s (2 at a time) | |

What changed (commits af69c15, 4348a5f, 3a34665):
- **Random-aperture noise** (98% of the time before). CAAPR copies and scans the whole flag map for every trial
  aperture. The port keeps a running count of pixels holding exactly each flag (with CAAPR's float64 sums,
  rounding past 2**53 included) and looks only at the trial's window; one window serves all four checks per
  trial; the source mask and coverage extent are computed once per band, not once per mini-aperture radius.
  The random draws, their order and the acceptance rules are untouched, so the same apertures are chosen.
  Checked against the direct port (`ap_noise_reference`) on 162 band cases (`test_ap_noise.py`).
- **Sigma clipping** with medians: one sort per call; each iteration's kept values are a contiguous run of it.
  np.median still decides when the middle value is a signed zero. Bit-identical on 19,044 cases.
- **Masks**: boolean, evaluated on their bounding window; offsets broadcast instead of meshgrid; labels int32.
  Bit-identical on 7,000 random geometries.
- **Memory**: astropy's NaN-interpolating `convolve_fft` keeps about nine padded complex arrays alive; a copy
  of the same operations (`fftconv.py`) frees each once used (192 -> 81 MB on a 972 px map, bit-identical on
  64 cases). Maps stay float32 until used; CAAPR's unused `label` call is skipped.
- **Pyodide**: scikit-image no longer loaded (it pulled matplotlib and 20 other packages); cutouts fetched two
  at a time with back-off on HTTP 429.
- Not done: removing astropy from the slice (its WCS, FITS reader and linear fitter would need bit-exact
  replacements); the noise loop's remaining cost is Python per trial (about 115,000 trials over 20 galaxies),
  and vectorising across trials would change which apertures are accepted.

## Parity with seeded CAAPR (2026-12-08)

CAAPR is made deterministic and the port made to follow it draw for draw, so the comparison is per bit, not
per sigma. Results in `results/parity/`, CAAPR outputs in `results/caapr-seeded/`.

**How CAAPR was run** (`tools_caapr_seeded.py`, CAAPR 4adead7, Python 2.7, numpy 1.16.5, scipy 1.2.1, astropy
2.0.16): `np.random.seed(s)` before each galaxy (s = the last 4 bytes of the name, the port's seed); serial
mode (in parallel mode every pool worker has its own copy of the stream); each band's subpipelines guarded so
an exception drops the band, as the parallel pool does; `time.sleep` a no-op (its random draw still taken);
the IRSA extinction step a no-op. Run twice: **every field of all 20 galaxies bit-identical between the two
runs**, so seeded CAAPR is deterministic.

**What the port now does the same way**
- Random numbers: one legacy `RandomState` per galaxy (MT19937; numpy 1.16 and 2.x give the same stream),
  consumed in CAAPR's order: bands in CAAPR's dictionary order, one draw per band per stage for CAAPR's
  sleep, then that band's draws. Mini-apertures are now placed around the mini radius / axial ratio, as
  CAAPR does (the port used the full aperture's semi-minor axis: a port bug, fixed).
- Aperture size search: scipy 1.2.1's differential evolution vendored (`de_scipy12.py`, BSD), bit-identical
  to scipy 1.2.1 under a seed (newer scipy draws differently).
- Sky polynomial: astropy 2.0's LevMarLSQFitter reproduced on `scipy.optimize.leastsq` (`levmar.py`):
  bit-identical to astropy 2.0 in CAAPR's environment (25 of 25 maps). This removed the J130413 aperture
  difference (59.7" vs CAAPR 59.6", was 53.8").
- Arithmetic: maps stay float32 and big-endian, as CAAPR reads them (numpy reduces non-native arrays in
  buffered 8,192-element chunks, which changes the rounding of large means); numpy 1.16's type promotion
  reproduced where numpy 2 changed it (a float32 scalar with a Python number becomes float64; a float64
  threshold is rounded to float32 before comparing with float32 pixels); sums in Python's sequential order
  where ChrisFuncs uses `sum()`.
- CAAPR's W1 drop (`caapr_compat=True`): when no contiguous W1 detection survives erosion, CAAPR fits an
  ellipse to its 13-pixel erosion structure; on its LAPACK the fit is NaN, ChrisFuncs' `ToPrecision` raises on
  it while logging, and the pool silently drops W1 (all 8 such galaxies). The port's LAPACK gives a finite
  fit, so compat mode uses the values CAAPR got for each erosion structure (recorded, 5 shapes). Default
  mode instead treats "no detection" as a round, beam-sized aperture, CAAPR's own failed-fit values.

**Port (`caapr_compat=True`) vs seeded CAAPR, 20 galaxies:**

| band | n | flux bit-identical | error bit-identical | max relative flux diff | max relative error diff |
|---|---|---|---|---|---|
| GALEX FUV | 18 | 18 | 9 | 0 | 2.2e-09 |
| GALEX NUV | 18 | 18 | 8 | 0 | 1.2e-08 |
| DECaLS g | 20 | 20 | 10 | 0 | 1.8e-08 |
| DECaLS r | 18 | 18 | 7 | 0 | 2.6e-05 |
| DECaLS z | 20 | 20 | 9 | 0 | 9.4e-05 |
| W1 | 20 | 19 | 6 | 3.5e-16 | 1.4e-08 |
| W2 | 20 | 18 | 6 | 7.6e-16 | 1.1e-08 |
| W3 | 20 | 20 | 7 | 0 | 6.3e-09 |
| W4 | 20 | 20 | 4 | 0 | 1.8e-08 |

Fluxes: 173 of 176 bit-identical. Errors from full-size random apertures: 64 of 66 bit-identical. Errors from
the mini-aperture extrapolation: 0 of 106, typically 1e-8 apart. Master apertures: semi-major axes
bit-identical in 5 of 20, all within 1e-9.

**What is left, and why it cannot close from Python 3:**
- **Extrapolated errors** go through `np.log10` and `scipy.optimize.curve_fit`. CAAPR's `log10` is glibc's
  (numpy 1.16); numpy 2 has its own, and the two differ by 1 ulp in 3.5% of values (2,000 tested). Its
  `curve_fit` runs MINPACK (scipy 1.2 Fortran) and ours runs scipy 1.18's C translation: all 40 test fits
  differ, by up to 1.3e-8, inside MINPACK's own 1.5e-8 tolerance. The two outliers (2.6e-5, 9.4e-5) are
  extrapolations whose fit amplifies these.
- **Master apertures** come from the ellipse fit's 6x6 eigenproblem (`np.linalg.eig`, LAPACK dgeev): CAAPR's
  OpenBLAS and ours differ at 1e-10 to 1e-15. The aperture pixels are the same, so fluxes still match.
- **Three fluxes** (1 ulp) are bands where the sky polynomial is subtracted: the same LevMar code gives a sky
  4.7e-13 apart across MINPACK builds.
- Getting these bit-identical would need ports of glibc's log10, MINPACK and LAPACK's dgeev to Python, operation
  for operation.

**Speed:** the seeded port runs the 20 galaxies in 109 s natively (89 s before: the extra 20 s is CAAPR's
iterative LevMar sky fit, which the linear fit skipped; astropy's own fitter took it to 146 s, the replica
computes the Jacobian once). Pyodide: J130555 4.3 s, J130413 17.1 s (were 2.7 s and 13.7 s), wasm heap 270 to
389 MB.

## What a DCP job looks like

- One slice per galaxy. Datum (~1 KB plus the star list): id, ra, dec, grz pixel scale, E(B-V), cutout URLs,
  Gaia stars, seed. Result: ~5 KB JSON (aperture, per-band flux, error, noise method, AB magnitude).
- The work function loads Pyodide with numpy, scipy and astropy (about 40 MB of wheels, cached per
  worker) and the 830-line module, and fetches four cutouts (0.3 to 5 MB each) one at a time.
- Workers need `www.legacysurvey.org` in their `allowOrigins`, or the cutouts get pre-staged on our host;
  a 10k run is ~40k viewer requests, so ask the Legacy Surveys team first.
- The client side does the per-galaxy Gaia and E(B-V) queries, and could reuse the 3KIDNAS catalogue page.


