"""
@file    geometry.py
         Ellipse and annulus sums, masks, contiguous-pixel search, ellipse fit and sigma clipping, ported from
         ChrisFuncs (Chris Clark, MIT, github.com/Stargrazer82301/ChrisFuncs, Photom.py and ChrisFuncs.py) as CAAPR
         calls them. Same pixel conventions (i = row, j = column, angle in degrees) and the same inclusive
         ellipse test, so apertures select the same pixels as CAAPR.
@author  Dan Desjardins, with Claude
@date    2026-12-08
"""
import numpy as np
import scipy.ndimage
import scipy.spatial
import scipy.stats


def f64(x):
    """numpy 1.16 (CAAPR's) promotes a float32 scalar mixed with a Python number to float64; numpy 2 keeps
    float32. Widen first (exact) so the arithmetic is CAAPR's."""
    return np.float64(x)


def cmp_threshold(arr, t):
    """numpy 1.16 compares a float32 array with a float64 scalar in float32 (value-based casting rounds the
    scalar to float32); numpy 2 compares in float64. Round the threshold as CAAPR's numpy does."""
    return np.float32(t) if arr.dtype == np.float32 else t


def seq_sum(pix):
    """Python's builtin sum(pix) as ChrisFuncs uses it: left to right from 0 (numpy's np.sum adds pairwise and
    rounds differently). cumsum is the same sequential recurrence; the leading 0.0 reproduces 0 + x0."""
    if not pix.size:
        return 0.0
    return float(np.cumsum(np.concatenate(([0.0], pix)))[-1])


def _trans(shape, angle_deg, i_centre, j_centre):
    # broadcast a column of row offsets against a row of column offsets: the same per-pixel arithmetic as
    # ChrisFuncs' meshgrid, without building the two full index grids
    angle = np.radians(float(angle_deg))
    di = np.arange(shape[0], dtype=float)[:, None] - float(i_centre)
    dj = np.arange(shape[1], dtype=float)[None, :] - float(j_centre)
    s, c = np.sin(angle), np.cos(angle)
    i_trans = -dj * s + di * c
    j_trans = dj * c + di * s
    return i_trans, j_trans


def _slice(array, i_centre, j_centre, rad):
    # ChrisFuncs crops to the bounding box (inclusive upper edge) before the ellipse test
    i0 = int(np.floor(max(0, i_centre - rad)))
    i1 = int(np.ceil(min(array.shape[0], i_centre + rad)))
    j0 = int(np.floor(max(0, j_centre - rad)))
    j1 = int(np.ceil(min(array.shape[1], j_centre + rad)))
    return array[i0:i1 + 1, j0:j1 + 1], i_centre - i0, j_centre - j0, (i0, i1, j0, j1)


def ellipse_sum(array, rad, axial_ratio, angle, i_centre, j_centre):
    """[sum, count, pixels, nan_where] inside the ellipse (NaN pixels excluded from sum and count)."""
    sub, ic, jc, _ = _slice(array, i_centre, j_centre, rad)
    semi_maj, semi_min = float(rad), float(rad) / float(axial_ratio)
    i_t, j_t = _trans(sub.shape, angle, ic, jc)
    check = (j_t ** 2 / semi_maj ** 2) + (i_t ** 2 / semi_min ** 2)
    good = (check <= 1) & ~np.isnan(sub)
    pix = sub[good]
    return [seq_sum(pix), int(pix.size), pix, np.where((check <= 1) & np.isnan(sub))]


def annulus_sum(array, rad_inner, width, axial_ratio, angle, i_centre, j_centre):
    sub, ic, jc, _ = _slice(array, i_centre, j_centre, rad_inner + width)
    i_t, j_t = _trans(sub.shape, angle, ic, jc)
    maj_in, maj_out = float(rad_inner), float(rad_inner) + float(width)
    check_in = (j_t ** 2 / maj_in ** 2) + (i_t ** 2 / (maj_in / axial_ratio) ** 2)
    check_out = (j_t ** 2 / maj_out ** 2) + (i_t ** 2 / (maj_out / axial_ratio) ** 2)
    ring = (check_out <= 1) & (check_in > 1)
    pix = sub[ring & ~np.isnan(sub)]
    return [seq_sum(pix), int(pix.size), pix, np.where(ring & np.isnan(sub))]


def annulus_quick_prepare(array, angle, i_centre, j_centre):
    return _trans(array.shape, angle, i_centre, j_centre)


def annulus_quick_sum(array, rad_inner, width, axial_ratio, angle, i_centre, j_centre, i_trans, j_trans):
    sub, _, _, (i0, i1, j0, j1) = _slice(array, i_centre, j_centre, rad_inner + width)
    i_t, j_t = i_trans[i0:i1 + 1, j0:j1 + 1], j_trans[i0:i1 + 1, j0:j1 + 1]
    maj_in, maj_out = float(rad_inner), float(rad_inner) + float(width)
    check_in = (j_t ** 2 / maj_in ** 2) + (i_t ** 2 / (maj_in / axial_ratio) ** 2)
    check_out = (j_t ** 2 / maj_out ** 2) + (i_t ** 2 / (maj_out / axial_ratio) ** 2)
    pix = sub[(check_out <= 1) & (check_in > 1) & ~np.isnan(sub)]
    return [seq_sum(pix), int(pix.size), pix]


def ellipse_quick_sum(array, rad, axial_ratio, angle, i_centre, j_centre, i_trans, j_trans):
    sub, _, _, (i0, i1, j0, j1) = _slice(array, i_centre, j_centre, rad)
    i_t, j_t = i_trans[i0:i1 + 1, j0:j1 + 1], j_trans[i0:i1 + 1, j0:j1 + 1]
    check = (j_t ** 2 / float(rad) ** 2) + (i_t ** 2 / (float(rad) / axial_ratio) ** 2)
    pix = sub[(check <= 1) & ~np.isnan(sub)]
    return [seq_sum(pix), int(pix.size), pix]


def ellipse_mask(array, rad, axial_ratio, angle, i_centre, j_centre):
    """Boolean mask of the pixels inside the ellipse (ChrisFuncs returns 0.0/1.0 floats; every caller compares
    with 1 or sums, so booleans give the same results). Evaluated only on the ellipse's bounding window: outside
    it the test cannot pass, and inside the per-pixel arithmetic is the full-image arithmetic."""
    semi_maj = float(rad)
    with np.errstate(divide='ignore', invalid='ignore'):
        semi_min = float(rad) / float(axial_ratio)
    reach = max(abs(semi_maj), abs(semi_min)) + 2.0
    mask = np.zeros((array.shape[0], array.shape[1]), dtype=bool)
    if np.isfinite(reach):
        i0 = max(0, int(np.floor(i_centre - reach)))
        i1 = min(array.shape[0], int(np.ceil(i_centre + reach)) + 1)
        j0 = max(0, int(np.floor(j_centre - reach)))
        j1 = min(array.shape[1], int(np.ceil(j_centre + reach)) + 1)
        if i0 >= i1 or j0 >= j1:
            return mask
    else:
        i0, i1, j0, j1 = 0, array.shape[0], 0, array.shape[1]
    angle_r = np.radians(float(angle))
    di = np.arange(i0, i1, dtype=float)[:, None] - float(i_centre)
    dj = np.arange(j0, j1, dtype=float)[None, :] - float(j_centre)
    s, c = np.sin(angle_r), np.cos(angle_r)
    i_t = -dj * s + di * c
    j_t = dj * c + di * s
    with np.errstate(divide='ignore', invalid='ignore'):
        check = (j_t ** 2 / semi_maj ** 2) + (i_t ** 2 / semi_min ** 2)
    mask[i0:i1, j0:j1] = check <= 1
    return mask


def _mode(values):
    return scipy.stats.mode(values, keepdims=False).mode


def contiguous_pixels(cutout, rad_initial, i_centre, j_centre, cutoff, structure=None):
    # ChrisFuncs builds these as float64 images; a boolean map and int32 labels hold the same values
    with np.errstate(invalid='ignore'):
        binary = cutout >= cmp_threshold(cutout, cutoff)
    if structure is None:
        structure = np.array([[0, 1, 0], [1, 1, 1], [0, 1, 0]])
    labels = np.zeros(cutout.shape, dtype=np.int32)
    scipy.ndimage.label(binary, structure=structure, output=labels)
    search = labels[ellipse_mask(labels, rad_initial, 1.0, 0.0, i_centre, j_centre)]

    def cross():
        c = np.zeros(cutout.shape)
        ic, jc = int(round(i_centre)), int(round(j_centre))
        for di, dj in ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)):
            c[ic + di, jc + dj] = 1
        return c
    if int(np.sum(search, dtype=np.float64)) == 0:  # float64, as the original float labels (no int32 overflow on wasm32)
        return cross()
    target = _mode(search[search > 0])
    out = (labels == target).astype(float)
    return cross() if np.sum(out) < 5 else out


def _ellipse_centre(a):
    b, c, d, f, g, a = a[1] / 2, a[2], a[3] / 2, a[4] / 2, a[5], a[0]
    num = b * b - a * c
    return np.array([(c * d - b * f) / num, (a * f - b * d) / num])


def _ellipse_axes(a):
    b, c, d, f, g, a = a[1] / 2, a[2], a[3] / 2, a[4] / 2, a[5], a[0]
    up = 2 * (a * f * f + c * d * d + g * b * b - 2 * b * d * f - a * c * g)
    down1 = (b * b - a * c) * ((c - a) * np.sqrt(1 + 4 * b * b / ((a - c) * (a - c))) - (c + a))
    down2 = (b * b - a * c) * ((a - c) * np.sqrt(1 + 4 * b * b / ((a - c) * (a - c))) - (c + a))
    return np.array([np.sqrt(up / down1), np.sqrt(up / down2)])


def _ellipse_angle(a):
    b, c, a = a[1] / 2, a[2], a[0]
    return 0.5 * np.arctan(2 * b / (a - c))


def ellipse_fit(x, y):
    """Fitzgibbon direct least-squares ellipse through the convex hull of the points; angle in degrees."""
    p = np.column_stack([x, y]).astype(float)
    h = []
    for s in scipy.spatial.ConvexHull(p).simplices:
        h.append(p[s[0]])
        h.append(p[s[1]])
    h = np.array(h)
    x, y = h[:, 0][:, None], h[:, 1][:, None]
    D = np.hstack((x * x, x * y, y * y, x, y, np.ones_like(x)))
    S = D.T @ D
    C = np.zeros([6, 6])
    C[0, 2] = C[2, 0] = 2
    C[1, 1] = -1
    E, V = np.linalg.eig(np.linalg.inv(S) @ C)
    a = V[:, np.argmax(np.abs(E))]
    centre = np.real(_ellipse_centre(a))
    axes = np.real(_ellipse_axes(a))
    angle = (180 / 3.14159) * np.real(_ellipse_angle(a))  # ChrisFuncs uses 3.14159
    if axes[0] < axes[1]:
        angle += 90.0
    return centre, axes, angle


def sigma_clip(values, tolerance=0.001, median=False, sigma_thresh=3.0):
    """[sigma, average, kept values], iterated until sigma changes by less than tolerance (ChrisFuncs.SigmaClip).
    Arithmetic as CAAPR's numpy 1.16 does it: the values keep their dtype (CAAPR's maps are float32, so the means
    and standard deviations are float32), the clipping bounds are computed in float64 (float32 scalar times a
    Python float) and compared with float32 values in float32.
    With median=True the median of each iteration's kept values is read from one sorted copy: every iteration
    keeps the values within [average - k sigma, average + k sigma], a contiguous run of the sorted array (the
    bounds only tighten), and the median of a run is its middle element or np.mean of the middle two, as
    np.median takes it; np.median itself decides when a middle value is a signed zero."""
    values = np.asarray(values)
    if values.dtype.kind != 'f':
        values = values.astype(float)
    values = values[~np.isnan(values)]
    srt = np.sort(values) if median else None
    lo_i, hi_i = 0, values.size  # srt[lo_i:hi_i] are the kept values, sorted
    diff = 10e10
    average = sigma_old = sigma_new = np.nan
    while diff > tolerance:
        if median:
            n = hi_i - lo_i
            mid = srt[lo_i + (n - 1) // 2:lo_i + n // 2 + 1] if n else srt[:0]
            if n == 0 or not mid.all():
                average = np.median(values)
            elif n % 2:
                average = mid[0]
            else:
                average = np.mean(mid)
        else:
            average = np.mean(values)
        sigma_old = np.std(values)
        lo = cmp_threshold(values, f64(average) - sigma_thresh * f64(sigma_old))
        hi = cmp_threshold(values, f64(average) + sigma_thresh * f64(sigma_old))
        keep = (values <= hi) & (values >= lo)
        values = values[keep]
        if median:
            lo_i = max(lo_i, int(np.searchsorted(srt, lo, 'left')))
            hi_i = min(hi_i, int(np.searchsorted(srt, hi, 'right')))
        sigma_new = np.std(values)
        diff = abs(sigma_old - sigma_new) / sigma_old if sigma_old > 0 else 0.0
    lo = cmp_threshold(values, f64(average) - sigma_thresh * f64(sigma_old))
    hi = cmp_threshold(values, f64(average) + sigma_thresh * f64(sigma_old))
    keep = (values <= hi) & (values >= lo)
    return [sigma_new, average, values[keep]]


def downsample(arr, factor):
    """Block mean ignoring NaNs, trimming the remainder (ChrisFuncs.Downsample)."""
    factor = int(factor)
    ys, xs = arr.shape
    cr = arr[:ys - (ys % factor), :xs - (xs % factor)]
    with np.errstate(invalid='ignore'), np.testing.suppress_warnings() as sup:
        sup.filter(RuntimeWarning)
        return np.nanmean(np.concatenate([[cr[i::factor, j::factor] for i in range(factor)] for j in range(factor)]), axis=0)
