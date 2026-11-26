"""Section 8 design charts for two layers, drained top, sealed base, uniform load.
U_s depends only on f = l1/(l1+l2), eps = e2/e1 and T = t/(l1+l2)^2 (because m_i h_i = e_i l_i),
so the exact series is tabulated once.  Outputs figures/chart_t50_t90.pdf, figures/chart_Us.pdf,
results/chart_two_layer.json.  Every value is the 400-mode exact series (bounded_hybrid)."""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from bounded_hybrid import BoundedModel
ROOT = Path(__file__).resolve().parents[1]

def model(f, eps):
    # l1 = f, l2 = 1-f (so sum l = 1), c = 1, m = e
    return BoundedModel([f, 1-f], [1., eps], [1., eps], modes=400)
def tU(m, U):
    return brentq(lambda T: m.reference(T)-U, 1e-6, 50.)

EPS = [0.1, 0.2, 0.5, 1., 2., 5., 10.]
F = np.r_[0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10, 0.11, 0.12, 0.13, 0.15, 0.17, 0.2, 0.25, np.arange(.3, .96, .05), .98, .99]
out = {'eps': EPS, 'f': F.tolist(), 'T50': {}, 'T90': {}, 'Lam1': {}, 'w1': {}}
for eps in EPS:
    a50, a90, L1, W1 = [], [], [], []
    for f in F:
        m = model(f, eps); a50.append(tU(m, .5)); a90.append(tU(m, .9)); L1.append(float(m.lam[0])); W1.append(float(m.weights[0]))
    out['T50'][str(eps)] = a50; out['T90'][str(eps)] = a90; out['Lam1'][str(eps)] = L1; out['w1'][str(eps)] = W1


# U_s curves for the panels
TT = np.geomspace(1e-3, 3., 160)
PAN = [0.2, 0.5, 2., 5.]; FC = [0.1, 0.3, 0.5, 0.7, 0.9]
out['Us'] = {'T': TT.tolist()}
for eps in PAN+[1.]:
    for f in (FC if eps != 1. else [0.5]):
        m = model(f, eps); out['Us'][f'{eps}_{f}'] = [m.reference(T) for T in TT]
(ROOT/'results/chart_two_layer.json').write_text(json.dumps(out)+'\n')

plt.rcParams.update({'font.family': 'serif', 'font.size': 9.5})
cols = plt.cm.viridis(np.linspace(0, .9, len(EPS)))
fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.4), constrained_layout=True)
for k, (key, lab) in enumerate((('T50', '$T_{50}=t_{50}/(\\ell_1+\\ell_2)^2$'), ('T90', '$T_{90}=t_{90}/(\\ell_1+\\ell_2)^2$'))):
    a = ax[k]
    for eps, c in zip(EPS, cols):
        a.plot(F, out[key][str(eps)], '-', color=c, lw=1.8 if eps == 1 else 1.3, label=f'$\\varepsilon=e_2/e_1={eps:g}$')
    a.set(xlabel='$f=\\ell_1/(\\ell_1+\\ell_2)$', ylabel=lab, xlim=(0, 1), yscale='log',
          title=f"({'ab'[k]}) Time factor for {key[1:]} percent consolidation")
    a.grid(True, which='both', alpha=.3)
    from matplotlib.ticker import FormatStrFormatter, LogLocator
    a.yaxis.set_major_locator(LogLocator(base=10, subs=(1.,))); a.yaxis.set_minor_locator(LogLocator(base=10, subs=(2., 3., 5.)))
    a.yaxis.set_major_formatter(FormatStrFormatter('%g')); a.yaxis.set_minor_formatter(FormatStrFormatter('%g'))
    a.tick_params(axis='y', which='minor', labelsize=8); a.set_xticks(np.arange(0, 1.01, .1))
ax[0].legend(frameon=False, fontsize=8, loc='upper left')
ax[0].text(.98, .03, 'drained top, sealed base\n$\\varepsilon=1$: homogeneous, $T_{50}=0.197$', transform=ax[0].transAxes, ha='right', fontsize=8)
ax[1].text(.98, .03, '$\\varepsilon=1$: homogeneous, $T_{90}=0.848$', transform=ax[1].transAxes, ha='right', fontsize=8)
fig.savefig(ROOT/'figures/chart_t50_t90.pdf'); fig.savefig(ROOT/'figures/chart_t50_t90.png', dpi=100)

fig, ax = plt.subplots(2, 2, figsize=(10.5, 8.0), constrained_layout=True); ax = ax.ravel()
fc = plt.cm.plasma(np.linspace(0, .85, len(FC)))
for a, eps in zip(ax, PAN):
    a.semilogx(TT, out['Us']['1.0_0.5'], 'k--', lw=1.1, label='homogeneous ($\\varepsilon=1$)')
    for f, c in zip(FC, fc):
        a.semilogx(TT, out['Us'][f'{eps}_{f}'], '-', color=c, lw=1.4, label=f'$f={f:g}$')
    a.set(xlabel='$T=t/(\\ell_1+\\ell_2)^2$', ylabel='$U_s$', ylim=(1, 0), xlim=(1e-3, 3), title=f'$\\varepsilon=e_2/e_1={eps:g}$')
    a.grid(True, which='both', alpha=.3); a.set_yticks(np.arange(0, 1.01, .1))
ax[0].legend(frameon=False, fontsize=8, loc='lower left')
fig.savefig(ROOT/'figures/chart_Us.pdf'); fig.savefig(ROOT/'figures/chart_Us.png', dpi=100)
print('done')
