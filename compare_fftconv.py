"""convolve_fft_interp against astropy.convolution.convolve_fft (CAAPR's arguments): bitwise, random maps with
NaNs and the real maps. Usage: python -I compare_fftconv.py"""
import glob, os, sys, tracemalloc
import numpy as np
import astropy.convolution as AC
from astropy.io import fits
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from wallaby_phot.fftconv import convolve_fft_interp
rng = np.random.default_rng(5)
bad = 0
cases = []
for t in range(60):
    a = rng.normal(size=(int(rng.integers(5, 300)), int(rng.integers(5, 300))))
    a[rng.random(a.shape) < rng.choice([0.0, 0.01, 0.3])] = np.nan
    cases.append((a, AC.Gaussian2DKernel(float(rng.uniform(0.5, 12)))))
for f in sorted(glob.glob('data/run/maps/*/*.fits'))[::9]:
    a = fits.getdata(f).astype(np.float64)
    if np.isnan(a).any():
        cases.append((a, AC.Gaussian2DKernel(3.3)))
for a, k in cases:
    x = AC.convolve_fft(a, k, nan_treatment='interpolate', normalize_kernel=True, allow_huge=True)
    y = convolve_fft_interp(a, k)
    bad += not (x.shape == y.shape and x.tobytes() == y.tobytes())
print(f'{len(cases)} cases, {bad} not bit-identical')
a = fits.getdata('data/run/maps/DECaLS_g/J130350-163312_DECaLS_g.fits').astype(np.float64)
k = AC.Gaussian2DKernel(3.3)
for name, fn in (('astropy', lambda: AC.convolve_fft(a, k, nan_treatment='interpolate', normalize_kernel=True, allow_huge=True)),
                 ('lean', lambda: convolve_fft_interp(a, k))):
    tracemalloc.start(); fn(); print(name, 'peak MB', round(tracemalloc.get_traced_memory()[1] / 1e6)); tracemalloc.stop()
