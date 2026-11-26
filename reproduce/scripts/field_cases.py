"""Section 9 field cases: exact layered series against measured settlement of untreated test fills.
Load history on a uniform grid; submergence reduces the load by beta kPa per metre of settlement
(Larsson 1986), entered as negative steps -- exact for the linear model because U(0)=0 makes the
march explicit.  Fits: alpha scales all m_v, kappa scales all c_v.  Comparators: the transformed-
thickness single layer and the single-layer fits published for each site.
Data: case_studies/CASES.md (provenance tags there)."""
import json, csv
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from bounded_hybrid import BoundedModel
from case_fit import terzaghi_U
ROOT = Path(__file__).resolve().parents[1]; CS = ROOT/'case_studies'
DAY = 1/365.25; GW = 9.81

def read_csv(name, cols):
    rows = [r for r in csv.reader(open(CS/'digitised'/name)) if r and not r[0].startswith('#')]
    head = rows[0]; idx = [head.index(c) for c in cols]
    out = []
    for r in rows[1:]:
        try: out.append([float(r[i]) for i in idx])
        except ValueError: pass
    return np.array(out)

CASES = {}
# ---- A. Lilla Mellösa undrained fill: Chang (1981) Table 1 [T]; m_v m2/t -> 1/kPa, c_v cm2/s -> m2/yr
hA = [2.2, 1.6, 1.9, 1.6, 3.8, 0.7, 1.7]
mvA = np.array([.050, .050, .037, .035, .032, .026, .028])/9.81
cvA = np.array([1.7e-3, 6.5e-4, 2e-4, 2e-4, 5e-4, 9e-4, 9e-4])*1e-4*365.25*86400
CASES['mellosa'] = dict(label='Lilla Mellösa', h=hA, mv=mvA.tolist(), cv=cvA.tolist(), bottom='drained',
    q=40.6, ramp_days=25., beta=8., t_shift=0.,
    single=dict(source='Chang (1981)', cv=4.0e-4*1e-4*365.25*86400, Hdr=7.0, Sf_mm=1800.),
    note='t = 0 at start of loading (27 Oct 1947), ramp 25 d; Report 63 origin not stated')
# ---- A2. same m_v, c_v from Larsson (1986) Fig. 30 permeability k_i [Dvis], harmonic mean over each Chang layer
_kz = [(0, .5, 5.3e-10), (.5, 1.5, 6.6e-10), (1.5, 3., 8.2e-10), (3., 5., 6.4e-10), (5., 7., 4.9e-10),
       (7., 9., 7.8e-10), (9., 10., 9.5e-10), (10., 11., 1e-9), (11., 13., 1e-9), (13., 14., 1e-9)]
def _kharm(a, b):
    num, den = 0., 0.
    for z0, z1, k in _kz:
        lo, hi = max(a, z0), min(b, z1)
        if hi > lo: num += hi-lo; den += (hi-lo)/k
    return num/den
_zb = np.concatenate([[0.], np.cumsum(hA)])
kA = np.array([_kharm(_zb[i], _zb[i+1]) for i in range(len(hA))])
cvA2 = kA/(mvA*GW)*365.25*86400
CASES['mellosa_k'] = dict(CASES['mellosa'], label='Lilla Mellösa, c_v from Larsson k', cv=cvA2.tolist(), k=kA.tolist())
# ---- B. Skå-Edeby Area IV: Larsson (1986) Fig. 44 [Dvis] -> secant m_v, c_v [C] (CASES.md, checked by hand for 3-5 m)
CASES['skaedeby'] = dict(label='Skå-Edeby', h=[1., .5, 1.5, 2., 2., 2., 2., 1.],
    mv=(np.array([.10, .87, 3.44, 3.80, 3.77, 3.14, 2.35, 1.90])*1e-3).tolist(),
    cv=[29., 3.4, .58, .41, .35, .43, .51, .56], bottom='drained', q=27., ramp_days=30., beta=10., t_shift=0.,
    single=dict(source='Mesri and Huvaj-Sarihan (2009)', cv=.93, Hdr=6.0, Sf_mm=1070.),
    note='t = 0 on 31 May 1957, ramp about 30 d')

def measured(key):
    key = key.split('_')[0]
    """Surface settlement at the centre: Lilla Mellösa = mean of the four surface markers at each
    reading (times agree to 1 d); Skå-Edeby = the surface (depth 0) series."""
    if key == 'mellosa':
        rows = [r for r in csv.reader(open(CS/'digitised'/'lillamellosa_undrainedfill_fig5_settlement.csv')) if r and r[0].startswith('surface')]
        t = np.array([float(r[1]) for r in rows]); v = np.array([float(r[2]) for r in rows])
        o = np.argsort(t); t, v = t[o], v[o]; out = []; grp = [0]
        for i in range(1, len(t)+1):
            if i == len(t) or t[i] > t[grp[0]]*1.03+3:
                if len(grp) >= 3: out.append([t[grp].mean(), v[grp].mean()])
                grp = [i]
            else: grp.append(i)
        return np.array(out)
    rows = [r for r in csv.reader(open(CS/'digitised'/'skaedeby_areaIV_fig19a_settlement.csv')) if r and r[0] == '0.0']
    a = np.array([[float(r[1]), float(r[2])] for r in rows]); return a[a[:, 0] >= 20]

class Column:
    def __init__(self, c, dt=10.):
        self.c = c; self.h = np.array(c['h']); self.mv = np.array(c['mv']); self.cv = np.array(c['cv'])
        self.model = BoundedModel(self.h, self.cv*self.mv, self.mv, modes=400, bottom=c['bottom'])
        self.mass = float(np.dot(self.mv, self.h)); self.dt = dt
        ref = int(np.argmax(self.h)); self.cref = self.cv[ref]
        self.Heq = float(np.sum(self.h*np.sqrt(self.cref/self.cv)))/(2 if c['bottom'] == 'drained' else 1)
    def U(self, t_yr, kappa, method):
        t = np.maximum(t_yr, 0.)
        if method == 'layered':
            return 1-np.exp(-np.outer(kappa*t, self.model.lam))@self.model.weights
        return terzaghi_U(kappa*self.cref*t/self.Heq**2)
    def march(self, tmax_days, alpha=1., kappa=1., beta=None, method='layered'):
        beta = self.c['beta'] if beta is None else beta
        n = int(np.ceil(tmax_days/self.dt))+1; t = np.arange(n)*self.dt
        Ulag = self.U(t*DAY, kappa, method)
        dq_c = np.diff(np.minimum(t/self.c['ramp_days'], 1.)*self.c['q'], prepend=0.)
        s = np.zeros(n); dq = np.zeros(n); K = 1000*alpha*self.mass
        for i in range(n):
            if i: s[i] = K*np.dot(dq[:i], Ulag[i-np.arange(i)])
            dq[i] = dq_c[i]-beta*((s[i]-(s[i-1] if i else 0.))/1000)
        return t, s
    def at(self, days, **kw):
        t, s = self.march(max(days)+self.dt, **kw); return np.interp(days, t, s)

def fit(col, days, meas, method='layered', beta=None, fix_alpha=None):
    def res(p):
        a = fix_alpha if fix_alpha is not None else p[0]
        return col.at(days, alpha=a, kappa=np.exp(p[-1]), beta=beta, method=method)-meas
    best = None
    for lk in np.log([.3, 1., 3., 10.]):
        x0 = [lk] if fix_alpha is not None else [1., lk]
        lb = [np.log(1e-3)] if fix_alpha is not None else [.2, np.log(1e-3)]
        ub = [np.log(1e3)] if fix_alpha is not None else [20., np.log(1e3)]
        r = least_squares(res, x0, bounds=(lb, ub))
        if best is None or r.cost < best.cost: best = r
    a = fix_alpha if fix_alpha is not None else best.x[0]
    return dict(alpha=float(a), kappa=float(np.exp(best.x[-1])), rmse_mm=float(np.sqrt(np.mean(best.fun**2))))

if __name__ == '__main__':
    out = {}
    for key, c in CASES.items():
        print('cv', key, np.round(c['cv'], 3).tolist())
        col = Column(c); M = measured(key); d, s = M[:, 0], M[:, 1]
        early = d <= 10*365.25
        r = dict(label=c['label'], n_points=int(len(d)), t_max_yr=float(d.max()*DAY), mass=col.mass,
                 Sf_mm_q0=1000*c['q']*col.mass, Heq=col.Heq, cref=col.cref, note=c['note'])
        r['t50_yr_layered'] = float(np.interp(.5, col.U(np.geomspace(.01, 500, 4000), 1., 'layered'), np.geomspace(.01, 500, 4000)))
        r['t50_yr_equiv'] = float(np.interp(.5, col.U(np.geomspace(.01, 500, 4000), 1., 'equiv'), np.geomspace(.01, 500, 4000)))
        def rm(pred, sel=slice(None)): return float(np.sqrt(np.mean((pred[sel]-s[sel])**2)))
        for meth in ('layered', 'equiv'):
            p0 = col.at(d, method=meth); p0c = col.at(d, method=meth, beta=0.)
            r[f'apriori_{meth}'] = dict(rmse_all=rm(p0), rmse_10yr=rm(p0, early), rmse_10yr_constload=rm(p0c, early),
                                       ratio_at_1yr=float(np.interp(365.25, d, p0)/np.interp(365.25, d, s)),
                                       ratio_at_10yr=float(np.interp(3652.5, d, p0)/np.interp(3652.5, d, s)),
                                       ratio_at_end=float(p0[-1]/s[-1]))
            r[f'fit_full_{meth}'] = fit(col, d, s, meth)
            r[f'fit_time_only_{meth}'] = fit(col, d, s, meth, fix_alpha=1.)
            r[f'fit_10yr_{meth}'] = fit(col, d[early], s[early], meth)
            f = r[f'fit_10yr_{meth}']
            pe = col.at(d, alpha=f['alpha'], kappa=f['kappa'], method=meth)
            r[f'fit_10yr_{meth}']['forecast_rmse_after_10yr'] = rm(pe, ~early)
            r[f'fit_10yr_{meth}']['forecast_end_mm'] = float(pe[-1])
        # published single-layer comparator
        sg = c['single']; Tv = sg['cv']*np.maximum(d*DAY, 0)/sg['Hdr']**2
        r['published_single'] = dict(source=sg['source'], cv=sg['cv'], Hdr=sg['Hdr'], Sf_mm=sg['Sf_mm'],
                                     rmse_all=rm(sg['Sf_mm']*terzaghi_U(Tv)))
        out[key] = r
        print(json.dumps(r, indent=1))
    (ROOT/'results/field_cases.json').write_text(json.dumps(out, indent=2)+'\n')
