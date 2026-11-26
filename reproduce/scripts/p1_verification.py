"""paper1, Section 4: certified hybrid solution against finite differences (linear model).
Writes results/p1_verify.json, results/p1_verify_table.tex, figures/p1_verify.pdf."""
import json, sys, time
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT.parent/'src')); sys.path.insert(0, str(ROOT.parent/'tests'))
from terzaghi_layered import Column, Layer
from fd_reference import fd_degree

PROF = {
 'P1': dict(label='Homogeneous, 1 layer', h=[10], cv=[2], mv=[1e-3], base='sealed'),
 'P2': dict(label='Soft over stiffer, 2 layers', h=[4, 6], cv=[1, 4], mv=[2e-3, .5e-3], base='sealed'),
 'P3': dict(label='Crust over soft, 2 layers', h=[2, 8], cv=[5, 1], mv=[.4e-3, 2.5e-3], base='sealed'),
 'P4': dict(label='High contrast, 4 layers', h=[1, 2, 3, 2], cv=[10, .1, 2, .05], mv=[.2e-3, 3e-3, 1e-3, 2e-3], base='sealed'),
 'P5': dict(label='Skå-Edeby, 8 layers, drained base', h=[1, .5, 1.5, 2, 2, 2, 2, 1], cv=[29, 3.4, .58, .41, .35, .43, .51, .56],
            mv=list(np.array([.10, .87, 3.44, 3.80, 3.77, 3.14, 2.35, 1.90])*1e-3), base='drained'),
}
TAU = np.array([1e-4, 1e-3, 1e-2, .1, .3, 1.])
CELLS = [8, 32, 128, 512]
out = {}
for key, p in PROF.items():
    col = Column([Layer(*x) for x in zip(p['h'], p['cv'], p['mv'])], base=p['base'], modes=400)
    L2 = col.ell.sum()**2; t = TAU*L2
    t0 = time.perf_counter(); iv = [col.degree(x, 1e-6) for x in t]; dt_h = time.perf_counter()-t0
    ref = np.array([col.degree(x, 1e-11).value for x in t])
    hw = max(v.half_width for v in iv); err_h = max(abs(v.value-r) for v, r in zip(iv, ref))
    contained = all(v.lower-1e-12 <= r <= v.upper+1e-12 for v, r in zip(iv, ref))
    methods = sorted(set(v.method for v in iv))
    fd = []
    for n in CELLS:
        t0 = time.perf_counter(); U = fd_degree(p['h'], p['cv'], p['mv'], t, base=p['base'], cells=n, steps_per_decade=4*n); dt = time.perf_counter()-t0
        fd.append(dict(cells=n, max_err=float(np.max(np.abs(U-ref))), seconds=dt))
        print(key, n, f"{fd[-1]['max_err']:.2e} {dt:.2f}s", flush=True)
    e = [f['max_err'] for f in fd]
    out[key] = dict(label=p['label'], n_layers=len(p['h']), base=p['base'], hybrid_half_width=hw, hybrid_err=err_h,
                    contained=contained, methods=methods, hybrid_seconds_7times=dt_h, fd=fd,
                    order=float(np.log(e[-2]/e[-1])/np.log(4)))
    print(key, 'hybrid hw %.1e err %.1e %.3fs contained %s %s order %.2f' % (hw, err_h, dt_h, contained, methods, out[key]['order']))
(ROOT/'results/p1_verify.json').write_text(json.dumps(out, indent=1)+'\n')

def sci(x):
    if x == 0: return '0'
    ex = int(np.floor(np.log10(abs(x)))); return f"${x/10**ex:.1f}\\times10^{{{ex}}}$"
L = [r'\begin{tabular}{lcrrrrrrr}', r'\toprule',
     r'Profile & Base & \multicolumn{4}{c}{Finite differences, max.\ $|\Delta U_s|$} & Order & \multicolumn{2}{c}{Certified solution} \\',
     r'\cmidrule(lr){3-6}\cmidrule(lr){8-9}',
     r' & & 8 & 32 & 128 & 512 cells & & half-width & time (ms) \\', r'\midrule']
for k, r in out.items():
    lab = r['label'].replace('\u00e5', '\\aa ')
    L.append(f"{lab} & {r['base']} & " + ' & '.join(sci(f['max_err']) for f in r['fd']) + f" & {r['order']:.2f} & {sci(r['hybrid_half_width'])} & {1000*r['hybrid_seconds_7times']:.0f}" + r' \\')
L.append(r'\midrule')
L.append(r'FD time at 512 cells (s) & & \multicolumn{4}{l}{' + ', '.join(f"{r['fd'][-1]['seconds']:.1f}" for r in out.values()) + r'} & & & \\')
L += [r'\bottomrule', r'\end{tabular}']
(ROOT/'results/p1_verify_table.tex').write_text('\n'.join(L)+'\n')

plt.rcParams.update({'font.family': 'serif', 'font.size': 9.5})
fig, ax = plt.subplots(figsize=(6.4, 4.0), constrained_layout=True)
for k, r in out.items():
    ax.loglog(CELLS, [f['max_err'] for f in r['fd']], 'o-', ms=4, label=r['label'])
ax.loglog(CELLS, 0.6*np.array(CELLS, float)**-2., 'k--', lw=.8, label='second order')
ax.axhline(1e-6, color='k', lw=1.4, label='truncation tolerance $10^{-6}$')
ax.set(xlabel='cells per layer', ylabel='max. $|U_s^{\\mathrm{FD}}-U_s|$ over six times', ylim=(1e-8, 1e-1))
ax.grid(True, which='both', alpha=.25); ax.legend(frameon=False, fontsize=7.5, loc='lower left')
fig.savefig(ROOT/'figures/p1_verify.pdf'); fig.savefig(ROOT/'figures/p1_verify.png', dpi=100)
print('\n'.join(L))
