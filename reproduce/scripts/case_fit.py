"""Field-case engine for Section 9: staged loading on a layered column by superposition of
the exact layered series (bounded_hybrid.BoundedModel, 400 modes), a priori prediction from
published parameters, and a two-parameter calibration:
    alpha  scales every m_v  (final settlement),
    kappa  scales every c_v  (time), so U_kappa(t) = U(kappa t) and one eigen setup suffices.
The conventional comparison is the transformed-thickness single layer
    H' = sum_i h_i sqrt(c_v,ref / c_v,i),   U from Terzaghi's homogeneous series with c_v,ref,
with the same S_f, which is the textbook route for layered deposits."""
import numpy as np
from scipy.optimize import minimize_scalar, least_squares
from bounded_hybrid import BoundedModel
DAY = 1/365.25


def secant_mv(sig0, dsig, sigp, e0, Cc, Cr):
    """Secant m_v (1/kPa) over sig0 -> sig0+dsig from e-log sigma' with preconsolidation."""
    sf = sig0+dsig
    if sf <= sigp:
        de = Cr*np.log10(sf/sig0)
    elif sig0 >= sigp:
        de = Cc*np.log10(sf/sig0)
    else:
        de = Cr*np.log10(sigp/sig0)+Cc*np.log10(sf/sigp)
    return de/(1+e0)/dsig


def terzaghi_U(T, n=400):
    """Homogeneous single-drainage degree of consolidation, T = c t / H^2."""
    T = np.atleast_1d(np.asarray(T, float))
    M = (2*np.arange(n)+1)*np.pi/2
    out = 1-np.sum((2/M[None, :]**2)*np.exp(-M[None, :]**2*np.maximum(T[:, None], 0)), axis=1)
    out[T <= 0] = 0.
    return out


class Case:
    def __init__(self, name, h, cv, mv, steps, bottom='sealed', modes=400):
        """h (m), cv (m2/yr), mv (1/kPa), steps = [(t_days, dq_kPa), ...]; ramps should be pre-split."""
        self.name = name
        self.h, self.cv, self.mv = (np.asarray(a, float) for a in (h, cv, mv))
        self.steps = list(steps); self.bottom = bottom
        self.model = BoundedModel(self.h, self.cv*self.mv, self.mv, modes=modes, bottom=bottom)
        self.mass = float(np.dot(self.mv, self.h))
        # transformed-thickness equivalent layer, referenced to the thickest layer
        self.ref = int(np.argmax(self.h))
        self.Heq = float(np.sum(self.h*np.sqrt(self.cv[self.ref]/self.cv)))
        if bottom == 'drained': self.Heq /= 2

    def U_layered(self, t_yr, kappa=1.):
        t = np.atleast_1d(t_yr)
        return np.array([self.model.reference(kappa*tt) if tt > 0 else 0. for tt in t])

    def U_equiv(self, t_yr, kappa=1.):
        return terzaghi_U(kappa*self.cv[self.ref]*np.atleast_1d(t_yr)/self.Heq**2)

    def settlement(self, days, alpha=1., kappa=1., method='layered'):
        """Settlement in mm at the given days."""
        days = np.asarray(days, float); s = np.zeros(len(days))
        U = self.U_layered if method == 'layered' else self.U_equiv
        for t0, dq in self.steps:
            act = days > t0
            if act.any():
                s[act] += 1000*alpha*dq*self.mass*U((days[act]-t0)*DAY, kappa)
        return s

    def fit(self, days, meas, method='layered', fix_alpha=None):
        days, meas = np.asarray(days, float), np.asarray(meas, float)
        def res(p):
            a = fix_alpha if fix_alpha is not None else p[0]
            k = np.exp(p[-1])
            return self.settlement(days, a, k, method)-meas
        if fix_alpha is None:
            best = None
            for lk in np.log([.05, .2, 1., 5., 20.]):
                r = least_squares(res, [1., lk], bounds=([.05, np.log(1e-3)], [20., np.log(1e3)]))
                if best is None or r.cost < best.cost: best = r
            a, k = best.x[0], np.exp(best.x[1])
        else:
            best = None
            for lk in np.log([.05, .2, 1., 5., 20.]):
                r = least_squares(res, [lk], bounds=([np.log(1e-3)], [np.log(1e3)]))
                if best is None or r.cost < best.cost: best = r
            a, k = fix_alpha, np.exp(best.x[0])
        rmse = float(np.sqrt(np.mean(res(best.x)**2)))
        # approximate standard errors from the Jacobian
        J = best.jac; dof = max(len(days)-J.shape[1], 1)
        try:
            cov = np.linalg.inv(J.T@J)*np.sum(best.fun**2)/dof; se = np.sqrt(np.diag(cov)).tolist()
        except np.linalg.LinAlgError:
            se = [float('nan')]*J.shape[1]
        return dict(alpha=float(a), kappa=float(k), rmse_mm=rmse, se=se, method=method)
