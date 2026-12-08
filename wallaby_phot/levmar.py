"""
@file    levmar.py
         astropy 2.0's LevMarLSQFitter on a Polynomial2D, the fit CAAPR's PolySub makes: the same coefficient
         order, the same multivariate Horner evaluation, the same Vandermonde Jacobian (astropy multiplies it by
         weights 1.0 and transposes it twice into a list of N rows; the values are unchanged, so it is computed
         once here and handed over as one array), and the same scipy.optimize.leastsq call (start at zero,
         maxfev 100, epsfcn sqrt(eps), xtol 1e-7). Python 2.7 and 3 compatible, so it can be checked inside
         CAAPR's own environment.
@author  Dan Desjardins, with Claude
@date    2026-12-08
"""
import numpy as np
import scipy.optimize

DEFAULT_MAXITER = 100
DEFAULT_EPS = np.sqrt(np.finfo(float).eps)
DEFAULT_ACC = 1e-07


def _names(degree):
    # astropy Polynomial2D._generate_coeff_names: x powers, y powers, then mixed terms
    names = ['c%d_0' % i for i in range(degree + 1)]
    names += ['c0_%d' % j for j in range(1, degree + 1)]
    for i in range(1, degree):
        for j in range(1, degree):
            if i + j <= degree:
                names.append('c%d_%d' % (i, j))
    return names


def _invlex(degree):
    c = []
    for i in range(degree + 1):
        for j in range(degree + 1):
            if i + j <= degree:
                c.append((j, i))
    return c[::-1]


class Poly2D(object):
    def __init__(self, degree):
        self.degree = degree
        self.names = _names(degree)
        # invlex_coeff: the parameter index of each coefficient, in inverse lexical order
        order = []
        for i in range(degree + 1):
            for j in range(degree + 1):
                if i + j <= degree:
                    order.append(self.names.index('c%d_%d' % (j, i)))
        self.invlex_index = order[::-1]
        self.karr = np.diff(np.array(_invlex(degree)), axis=0)

    def evaluate(self, x, y, params):
        """Polynomial2D.multivariate_horner(x, y, invlex_coeff(params))."""
        coeffs = [params[k] for k in self.invlex_index]
        r0 = coeffs[0]
        r1 = r0 * 0.0
        r2 = r0 * 0.0
        for n in range(len(self.karr)):
            if self.karr[n, 1] != 0:
                r2 = y * (r0 + r1 + r2)
                r1 = np.zeros_like(coeffs[0], subok=False)
            else:
                r1 = x * (r0 + r1)
            r0 = coeffs[n + 1]
        return r0 + r1 + r2

    def fit_deriv(self, x, y):
        """Polynomial2D.fit_deriv: the Vandermonde matrix, N x n_params, in parameter order."""
        designx = x[:, None] ** np.arange(self.degree + 1)
        designy = y[:, None] ** np.arange(1, self.degree + 1)
        designmixed = []
        for i in range(1, self.degree):
            for j in range(1, self.degree):
                if i + j <= self.degree:
                    designmixed.append((x ** i) * (y ** j))
        designmixed = np.array(designmixed).T
        if designmixed.any():
            return np.hstack([designx, designy, designmixed])
        return np.hstack([designx, designy])


def fit_levmar(degree, x, y, z):
    """Coefficients (astropy parameter order) of LevMarLSQFitter()(Polynomial2D(degree), x, y, z)."""
    model = Poly2D(degree)
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    z = np.asarray(z, dtype=float)
    jac = model.fit_deriv(x, y)
    if jac.ndim == 2:
        jac = np.ravel(1.0) * jac.T  # astropy's weights multiply (exact), then back to N rows
        jac = jac.T

    def objective(p):
        return np.ravel(model.evaluate(x, y, p) - z)

    # MINPACK wants the Jacobian column-major: (N, n) row-major with col_deriv=False makes scipy copy it on
    # every call; its transpose, contiguous, with col_deriv=True is the same matrix in MINPACK's layout
    jac_t = np.ascontiguousarray(jac.T)
    del jac

    def dfun(p):
        return jac_t

    p0 = np.zeros(len(model.names))
    p, _cov, _info, _msg, _ier = scipy.optimize.leastsq(objective, p0, Dfun=dfun, col_deriv=True,
                                                       maxfev=DEFAULT_MAXITER, epsfcn=DEFAULT_EPS,
                                                       xtol=DEFAULT_ACC, full_output=True)
    return model, p
