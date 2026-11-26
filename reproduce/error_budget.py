"""Error budget of a settlement-rate prediction (revision for Computers and Geotechnics).
Compares the truncation bound with the errors it does not enclose: eigenvalue root-finding,
floating-point evaluation, discretisation of ramp loading, and soil-parameter uncertainty.
Writes reproduce/results/error_budget.json."""
import json, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
OUT = Path(__file__).resolve().parent/'results'; OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(ROOT/'src'))
from terzaghi_layered import Column, Layer
from terzaghi_layered.model import Case, LoadStage
import terzaghi_layered.core as core
from scipy.optimize import brentq as _brentq

P = {'two': dict(h=[4, 6], cv=[1, 4], mv=[2e-3, .5e-3], base='sealed'),
     'crust': dict(h=[2, 8], cv=[5, 1], mv=[.4e-3, 2.5e-3], base='sealed'),
     'ska': dict(h=[1, .5, 1.5, 2, 2, 2, 2, 1], cv=[29, 3.4, .58, .41, .35, .43, .51, .56],
                 mv=list(np.array([.10, .87, 3.44, 3.80, 3.77, 3.14, 2.35, 1.90])*1e-3), base='drained')}

def col(p, cvf=1.0, mvf=1.0, modes=400):
    return Column([Layer(h, c*cvf, m*mvf) for h, c, m in zip(p['h'], p['cv'], p['mv'])], base=p['base'], modes=modes)

def loose_root(xtol):
    def f(fun, a, b, xtol_=None, rtol=None, **kw):
        return _brentq(fun, a, b, xtol=xtol, rtol=4*np.finfo(float).eps)
    return f

out = {}
for key, p in P.items():
    c = col(p)
    t50, t90 = c.time_to(.5), c.time_to(.9)
    T = np.geomspace(1e-3, 3, 80) * c.ell.sum()**2
    r = {'t50': t50, 't90': t90}
    # (1) eigenvalue root tolerance: loosen the root solver 10^4-fold and see how far U_s moves
    core.brentq = loose_root(2e-9)
    cl = col(p)
    core.brentq = _brentq
    tt = T[T > 0.05*t50]
    r['root_sensitivity_per_1e4_looser'] = float(np.max(np.abs([cl.reference(t) - c.reference(t) for t in tt])))
    # (2) spectral (eigenvalue-based) vs explicit series (eigenvalue-free), at overlapping times
    if p['base'] == 'sealed':
        d = []
        for t in T:
            k = c.required_modes(t, 1e-12)
            q = c.paths(t, 1e-12)
            if k is not None and q is not None:
                lo, hi = c.spectral_interval(t, k)
                d.append(abs(0.5*(lo+hi) - q[0]))
        r['spectral_vs_explicit_max'] = float(max(d)); r['overlap_points'] = len(d)
    # (3) ramp discretisation: construction over 0.2 t90, 40 substeps vs 640 substeps
    ramp = 0.2*t90
    def case(n):
        return Case('x', c, [LoadStage(0.0, ramp, 100.0)], [], substeps=n)
    A, B = case(40), case(640)
    S = A.final_settlement_mm
    tr = np.linspace(0.01*t90, 2*t90, 60)
    r['ramp_40_vs_640_dU'] = float(max(abs(A.settlement(t, 1e-9)[0] - B.settlement(t, 1e-9)[0]) for t in tr)/S)
    # (4) parameter uncertainty: all c_v scaled by 1/1.5 and 1.5 (k or c_v off by 50 percent)
    lo_c, hi_c = col(p, 1/1.5), col(p, 1.5)
    r['cv_x1.5_dU_at_t50'] = float(max(abs(lo_c.degree(t50).value - .5), abs(hi_c.degree(t50).value - .5)))
    r['cv_x1.5_t90_ratio'] = [float(lo_c.time_to(.9)/t90), float(hi_c.time_to(.9)/t90)]
    # (5) truncation bound used in the paper
    r['truncation_tol'] = 1e-6
    out[key] = r
    print(key, json.dumps(r, indent=1))
(OUT/'error_budget.json').write_text(json.dumps(out, indent=1))
