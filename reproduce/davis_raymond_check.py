"""Check that the layered solution gives U_s exactly for Davis-Raymond (1965) nonlinear
consolidation in each layer (e-log sigma' line, constant c_v, k proportional to 1/sigma'),
when the layer compressibility m_v is replaced by beta = 0.434 Cc/(1+e0).
Nonlinear reference: finite volumes in sigma' (method of lines, stiff BDF). Writes reproduce/results/davis_raymond_check.json."""
import json, sys
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import diags
ROOT = Path(__file__).resolve().parents[1]
OUT = Path(__file__).resolve().parent/'results'; OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(ROOT/'src'))
from terzaghi_layered import Column, Layer

def run(h, cv, Cc, e0, s0, ds, base='sealed', cells=200):
    beta = 0.434294482*np.asarray(Cc)/(1+np.asarray(e0))
    col = Column([Layer(a, b, c) for a, b, c in zip(h, cv, beta)], base=base, modes=400)
    z, dz, lay = [], [], []
    for i, hi in enumerate(h):
        n = cells; d = hi/n
        z0 = sum(h[:i]); z += list(z0 + (np.arange(n)+.5)*d); dz += [d]*n; lay += [i]*n
    dz = np.array(dz); lay = np.array(lay); B = beta[lay]; C = np.asarray(cv)[lay]
    sf = s0+ds
    def rhs(t, s):
        K = C*B/s                      # k/gamma_w = c_v * m_v, m_v = beta/sigma'
        # face conductances (series resistance), drained top: sigma' = sf at z=0
        g = 1/(dz[:-1]/(2*K[:-1]) + dz[1:]/(2*K[1:]))
        q = np.zeros(len(s)+1)
        q[1:-1] = g*(s[1:]-s[:-1])     # flux of sigma' gradient (positive downward gradient)
        q[0] = (s[0]-sf)/(dz[0]/(2*K[0]))
        if base == 'drained':
            q[-1] = (sf-s[-1])/(dz[-1]/(2*K[-1]))
        deps = (q[1:]-q[:-1])/dz       # eps_t = d/dz(K dsigma'/dz)
        return deps*s/B                # sigma'_t = eps_t * sigma'/beta
    T = col.ell.sum()**2*np.geomspace(1e-3, 1.5, 40)
    sol = solve_ivp(rhs, (0, T[-1]), np.full(len(dz), s0, float), method='BDF', t_eval=T, jac_sparsity=diags([1, 1, 1], [-1, 0, 1], shape=(len(dz), len(dz))), rtol=1e-9, atol=1e-9)
    eps = B[:, None]*np.log(sol.y/s0)
    Us_nl = (eps*dz[:, None]).sum(0)/(B*dz).sum()/np.log(sf/s0)
    Us_lin = np.array([col.degree(t, 1e-8).value for t in T])
    return float(np.max(np.abs(Us_nl-Us_lin)))

out = {}
out['two_sealed'] = run([4, 6], [1, 4], [0.6, 0.2], [1.8, 1.0], 50., 100.)
out['crust_sealed'] = run([2, 8], [5, 1], [0.1, 0.9], [0.8, 2.2], 30., 120.)
out['two_drained'] = run([4, 6], [1, 4], [0.6, 0.2], [1.8, 1.0], 50., 100., base='drained')
out['two_sealed_cells400'] = run([4, 6], [1, 4], [0.6, 0.2], [1.8, 1.0], 50., 100., cells=400)
print(json.dumps(out, indent=1))
(OUT/'davis_raymond_check.json').write_text(json.dumps(out, indent=1))
