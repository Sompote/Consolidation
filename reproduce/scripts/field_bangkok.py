"""Section 9, Bangkok case: RTN Dockyard test embankment, Pom Prachul, no-drain section
(Balasubramaniam 2021, Soils and Rocks 44(4); data in case_studies/bangkok/BANGKOK.md).
Stratigraphy, unit weights and load history are from the source [D]; CR, RR, OCR and laboratory
c_v are SURROGATES from the Suvarnabhumi profile (Saowapakpiboon et al. 2010) [A]; immediate
settlement is the source's own elastic computation (36 mm after stage 1, 115 mm after stage 2) [X].
Settlement by superposition of the exact layered series; pore pressure at 7.5 m from the
finite-difference field of the same column (unit step, superposed)."""
import json, csv
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from bounded_hybrid import BoundedModel
from finite_difference import march
ROOT = Path(__file__).resolve().parents[1]; B = ROOT/'case_studies'/'bangkok'
DAY = 1/365.25; GW = 9.81

# layer: top, bottom, gamma [D, mid of range; crust assumed], CR, RR, OCR, c_v (SBIA surrogates [A])
LAY = [(0., 1.5, 16.5, .35, .035, 45/13.6, 1.095, 'weathered clay'),
       (1.5, 3., 14.2, .50, .050, 37/28.3, 1.022, 'very soft clay'),
       (3., 8., 15.4, .42, .042, 59/44.7, 1.606, 'soft clay'),
       (8., 14., 15.4, .40, .040, 100/63.0, 1.314, 'soft to medium clay'),
       (14., 17., 16.8, .30, .030, 110/76.7, 1.314, 'soft to medium clay, lower')]
DQ = 40.
h = np.array([b-a for a, b, *_ in LAY])
def sig0():
    out = []; tot = 0.
    for a, b, g, *_ in LAY:
        zm = (a+b)/2; out.append(tot+g*(zm-a)-GW*zm); tot += g*(b-a)
    return np.array(out)
s0 = sig0()
mv = []
for (a, b, g, CR, RR, OCR, cv, nm), sv in zip(LAY, s0):
    sp = OCR*sv; sf = sv+DQ
    eps = RR*np.log10(sp/sv)+CR*np.log10(sf/sp) if sf > sp else RR*np.log10(sf/sv)
    mv.append(eps/DQ)
mv = np.array(mv); cv = np.array([L[6] for L in LAY])
LOAD = [(80, 0.), (86, 5.), (99, 5.), (119, 25.), (189, 25.), (216, 40.)]        # [D] Fig. 6
def q_of(t): return np.interp(t, [x for x, _ in LOAD], [y for _, y in LOAD], left=0.)
def s_imm(q): return np.interp(q, [0., 25., 40.], [0., 36., 115.])               # [X] source elastic
def _num(path):
    out = []
    for r in csv.reader(open(path)):
        try: out.append([float(x) for x in r[:2]])
        except (ValueError, IndexError): pass
    return np.array(out)
S4 = _num(B/'rtn_S4_settlement_digitised.csv')
S4[:, 1] *= 10.   # cm -> mm
P13 = _num(B/'rtn_P13_porepressure_digitised.csv')
u_base = P13[(P13[:, 0] >= 60) & (P13[:, 0] <= 98), 1].mean()

DT = 1.; T = np.arange(0, 301, DT); dq = np.diff(q_of(T), prepend=0.)
def settlement(alpha, kappa, bottom='sealed', imm=True):
    m = BoundedModel(h, cv*mv, mv, modes=400, bottom=bottom)
    U = 1-np.exp(-np.outer(kappa*T*DAY, m.lam))@m.weights
    s = 1000*alpha*float(np.dot(mv, h))*np.array([np.dot(dq[:i+1], U[i-np.arange(i+1)]) for i in range(len(T))])
    return s+(s_imm(q_of(T)) if imm else 0.)
def excess_at(z, kappa, bottom='sealed', cells=64):
    """Excess pore pressure at depth z from the FD field (sealed base only), staged by superposition."""
    lags = np.unique(np.round(kappa*np.arange(1, 301)*DAY, 12))
    _, zc, F = march(h, cv*mv, mv, cells, lags, steps_per_decade=4*cells, return_fields=True)
    ufield = {round(l, 12): np.interp(z, zc, f) for l, f in zip(lags, F)}
    u1 = np.array([0.]+[ufield[round(kappa*t*DAY, 12)] for t in np.arange(1, 301)])
    return np.array([np.dot(dq[:i+1], u1[i-np.arange(i+1)]) for i in range(len(T))])

d, sm = S4[:, 0], S4[:, 1]
def at(s): return np.interp(d, T, s)
out = dict(layers=[dict(name=L[7], top=L[0], bottom=L[1], gamma=L[2], sig0=float(sv), mv=float(m_), cv=L[6])
                   for L, sv, m_ in zip(LAY, s0, mv)],
           Sf_consolidation_mm=float(1000*DQ*np.dot(mv, h)), u_base_P13=float(u_base))
for bottom in ('sealed', 'drained'):
    p0 = at(settlement(1., 1., bottom)); out[f'apriori_{bottom}'] = dict(pred=p0.tolist(), rmse=float(np.sqrt(np.mean((p0-sm)**2))),
                                                                      end_pred=float(p0[-1]), end_meas=float(sm[-1]))
    def r1(p): return at(settlement(1., np.exp(p[0]), bottom))-sm
    f1 = least_squares(r1, [np.log(3.)], bounds=([np.log(.1)], [np.log(1e3)]))
    def r2(p): return at(settlement(p[0], np.exp(p[1]), bottom))-sm
    f2 = min((least_squares(r2, [1., np.log(k0)], bounds=([.2, np.log(.1)], [5., np.log(1e3)])) for k0 in (1., 10., 100.)), key=lambda r: r.cost)
    out[f'fit_kappa_{bottom}'] = dict(kappa=float(np.exp(f1.x[0])), rmse=float(np.sqrt(np.mean(f1.fun**2))))
    out[f'fit_both_{bottom}'] = dict(alpha=float(f2.x[0]), kappa=float(np.exp(f2.x[1])), rmse=float(np.sqrt(np.mean(f2.fun**2))))
# pore pressure test at 7.5 m (sealed base, FD)
pd = P13[P13[:, 0] >= 98]
for tag, k in (('apriori', 1.), ('fitted', out['fit_kappa_sealed']['kappa'])):
    ue = excess_at(7.5, k)
    out[f'P13_{tag}'] = dict(kappa=k, model_excess=np.interp(pd[:, 0], T, ue).tolist(), meas_excess=(pd[:, 1]-u_base).tolist(),
                             days=pd[:, 0].tolist(), model_end=float(np.interp(289, T, ue)), meas_end=float(289 and pd[-1, 1]-u_base))
out['S4'] = S4.tolist(); out['P13'] = P13.tolist()
(ROOT/'results/field_bangkok.json').write_text(json.dumps(out, indent=2)+'\n')
for k, v in out.items():
    if k in ('S4', 'P13'): continue
    if isinstance(v, dict): print(k, {kk: (round(vv, 3) if isinstance(vv, float) else (np.round(vv, 1).tolist() if isinstance(vv, list) else vv)) for kk, vv in v.items()})
    else: print(k, v if not isinstance(v, list) else '')
for L in out['layers']: print(L)
