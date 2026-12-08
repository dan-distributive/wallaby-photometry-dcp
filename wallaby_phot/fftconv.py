"""
@file    fftconv.py
         astropy.convolution.convolve_fft for the one case CAAPR uses (2-D, boundary='fill', fill_value=0,
         nan_treatment='interpolate', normalize_kernel=True, crop=True): the same operations in the same order,
         but each padded complex array is freed once used and products are taken in place. astropy keeps about
         nine padded arrays alive at once (2048 x 2048 complex128 is 67 MB each for a 972 px map); this keeps
         about four. Results are bit-identical (test in compare_fftconv.py).
@author  Dan Desjardins, with Claude
@date    2026-12-08
"""
import numpy as np

try:
    from astropy.convolution.convolve import _next_fast_lengths
except ImportError:  # astropy versions without it pad to powers of two
    def _next_fast_lengths(shape):
        return np.array([int(2 ** np.ceil(np.log2(n))) for n in shape])


def convolve_fft_interp(array, kernel):
    kernel = getattr(kernel, 'array', kernel)
    array = np.array(array, dtype=complex, order='C', copy=True)
    kernel = np.array(kernel, dtype=complex, order='C', copy=True)
    arrayshape, kernshape = array.shape, kernel.shape
    nanmaskarray = np.isnan(array) | np.isinf(array)
    array[nanmaskarray] = 0
    kernel[np.isnan(kernel) | np.isinf(kernel)] = 0
    normalized_kernel = kernel / kernel.sum()
    del kernel
    newshape = _next_fast_lengths(np.array(arrayshape) + np.array(kernshape))  # psf_pad and fft_pad
    arrayslices, kernslices = [], []
    for newdimsize, arraydimsize, kerndimsize in zip(newshape, arrayshape, kernshape):
        center = newdimsize - (newdimsize + 1) // 2
        arrayslices += [slice(center - arraydimsize // 2, center + (arraydimsize + 1) // 2)]
        kernslices += [slice(center - kerndimsize // 2, center + (kerndimsize + 1) // 2)]
    arrayslices, kernslices = tuple(arrayslices), tuple(kernslices)
    bigarray = np.ones(newshape, dtype=complex) * 0.0
    bigarray[arrayslices] = array
    del array
    fftmult = np.fft.fftn(bigarray)
    del bigarray
    bigkernel = np.zeros(newshape, dtype=complex)
    bigkernel[kernslices] = normalized_kernel
    kernfft = np.fft.fftn(np.fft.ifftshift(bigkernel))
    del bigkernel
    fftmult *= kernfft  # astropy: fftmult = arrayfft * kernfft
    bigimwt = np.ones(newshape, dtype=complex)
    bigimwt[arrayslices] = 1.0 - nanmaskarray * True
    wtfft = np.fft.fftn(bigimwt)
    wtfft *= kernfft  # astropy: wtfftmult = wtfft * kernfft
    del kernfft
    wtsm = np.fft.ifftn(wtfft)
    del wtfft
    bigimwt[arrayslices] = wtsm.real[arrayslices]
    del wtsm
    if np.isnan(fftmult).any():
        raise ValueError('Encountered NaNs in convolve.  This is disallowed.')
    fftmult *= 1  # astropy: fftmult *= kernel_scale (1 once normalised)
    with np.errstate(divide='ignore', invalid='ignore'):
        rifft = np.fft.ifftn(fftmult)
        del fftmult
        rifft /= bigimwt
    rifft[bigimwt < 10 * np.finfo(bigimwt.dtype).eps] = 0.0
    return rifft[arrayslices].real
