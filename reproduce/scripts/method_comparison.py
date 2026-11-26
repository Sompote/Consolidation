"""Section 7.4: the certified layered solution against conventional and advanced methods for
multilayer consolidation, on three profiles. Writes figures/method_comparison.pdf and
results/method_comparison.json.

Conventional (single equivalent layer, Terzaghi's homogeneous series):
  TT-top   transformed thickness, NAVFAC DM-7.01 (1986): H' = sum h_i sqrt(c_ref/c_i), c_ref = top layer
  TT-main  the same, referred to the thickest layer
  EQ       equivalent layer: harmonic-mean D = k/gamma_w, thickness-weighted m_v, total thickness
  AVG      thickness-weighted average c_v, total thickness
Advanced:
  SS-N     multilayer eigenfunction series (Schiffman and Stein 1970; Lee et al. 1992) with N modes,
           no truncation bound
  FD-n     finite differences (Crank-Nicolson, cell-centred) with n cells per layer
Reference: this paper's certified hybrid series (tolerance 1e-8)."""
import json, sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT.parent/'src')); sys.path.insert(0, str(ROOT.parent/'tests'))
from terzaghi_layered import Column, Layer
from fd_reference import fd_degree

def terz(T, n=600):
    T = np.atleast_1d(T); M = (2*np.arange(n)+1)*np.pi/2
    return 1-np.sum(2/M[None, :]**2*np.exp(-M[None, :]**2*T[:, None]), axis=1)

PROFILES = {
    'two': dict(label='(a) Soft clay over stiffer clay', h=[4, 6], cv=[1, 4], mv=[2e-3, .5e-3], base='sealed'),
    'crust': dict(label='(b) Stiff crust over soft clay', h=[2, 8], cv=[5, 1], mv=[.4e-3, 2.5e-3], base='sealed'),
    'ska': dict(label='(c) Skå-Edeby, 8 layers, drained both ends', h=[1, .5, 1.5, 2, 2, 2, 2, 1],
                cv=[29, 3.4, .58, .41, .35, .43, .51, .56], mv=list(np.array([.10, .87, 3.44, 3.80, 3.77, 3.14, 2.35, 1.90])*1e-3), base='drained'),
}

def methods(p, t):
    h, cv, mv = (np.array(p[k], float) for k in ('h', 'cv', 'mv'))
    H = h.sum(); Hdr = H/2 if p['base'] == 'drained' else H
    out = {}
    for tag, ref in (('TT', 0),):
        Hp = np.sum(h*np.sqrt(cv[ref]/cv)); Hp = Hp/2 if p['base'] == 'drained' else Hp
        out[tag] = terz(cv[ref]*t/Hp**2)
    D = cv*mv; Deq = H/np.sum(h/D); meq = np.dot(mv, h)/H
    out['EQ'] = terz(Deq/meq*t/Hdr**2)
    out['AVG'] = terz(np.dot(cv, h)/H*t/Hdr**2)
    col = Column([Layer(*x) for x in zip(h, cv, mv)], base=p['base'], modes=400)
    for N in (3, 10):
        out[f'SS-{N}'] = 1-np.exp(-np.outer(t, col.lam[:N]))@col.weights[:N]
    for n in (4, 32):
        out[f'FD-{n}'] = fd_degree(h, cv, mv, t, base=p['base'], cells=n, steps_per_decade=8*n)
    ex = np.array([col.degree(x, 1e-8).value for x in t])
    L2 = col.ell.sum()**2
    t50, t90 = col.time_to(.5), col.time_to(.9)
    return ex, out, L2, t50, t90

STYLE = {'TT': ('C0', '-', 'transformed thickness (NAVFAC), any reference layer'),
         'EQ': ('C1', '--', 'equivalent layer, harmonic $k$'),
         'AVG': ('C1', ':', 'thickness-averaged $c_v$'),
         'SS-3': ('C2', '--', 'eigenfunction series, 3 modes'),
         'SS-10': ('C2', ':', 'eigenfunction series, 10 modes'),
         'FD-4': ('C4', '--', 'finite differences, 4 cells/layer'),
         'FD-32': ('C4', ':', 'finite differences, 32 cells/layer')}

res = {}
# transformed thickness does not depend on the reference layer: T = t/(sum l)^2 for any choice
for p in PROFILES.values():
    h, cv = np.array(p['h'], float), np.array(p['cv'], float)
    Ts = [cv[r]/np.sum(h*np.sqrt(cv[r]/cv))**2 for r in range(len(h))]
    assert np.allclose(Ts, 1/np.sum(h/np.sqrt(cv))**2, rtol=1e-12)
plt.rcParams.update({'font.family': 'serif', 'font.size': 9})
fig, ax = plt.subplots(2, 3, figsize=(12.5, 7.4), constrained_layout=True, sharex='col')
for j, (key, p) in enumerate(PROFILES.items()):
    col = Column([Layer(*x) for x in zip(p['h'], p['cv'], p['mv'])], base=p['base'])
    L2 = col.ell.sum()**2
    T = np.geomspace(1e-3, 2, 60); t = T*L2
    ex, out, L2, t50, t90 = methods(p, t)
    r = dict(label=p['label'], t50=t50, t90=t90, methods={})
    a, b = ax[0, j], ax[1, j]
    a.semilogx(T, ex, 'k-', lw=2.2, label='this paper (bounded)')
    for k, U in out.items():
        c, ls, lab = STYLE[k]
        a.semilogx(T, U, color=c, ls=ls, lw=1.2, label=lab)
        err = np.abs(U-ex); b.loglog(T, np.maximum(err, 1e-9), color=c, ls=ls, lw=1.2)
        # time to 50/90 by interpolation on a fine grid
        Tf = np.geomspace(1e-4, 5, 3000); tf = Tf*L2
        if k.startswith('FD'):
            ncell = int(k[3:]); Tq = np.geomspace(1e-3, 3, 400); tq = Tq*L2
            Uq = fd_degree(p['h'], p['cv'], p['mv'], tq, base=p['base'], cells=ncell, steps_per_decade=8*ncell)
            t50m, t90m = float(np.interp(.5, Uq, tq)), float(np.interp(.9, Uq, tq))
        else:
            if k.startswith('SS'):
                N = int(k[3:]); Uf = 1-np.exp(-np.outer(tf, col.lam[:N]))@col.weights[:N]
            else:
                h, cv, mv = (np.array(p[x], float) for x in ('h', 'cv', 'mv'))
                Uf = np.interp(tf, t, U) if False else None
                H = h.sum(); Hdr = H/2 if p['base'] == 'drained' else H
                if k == 'TT':
                    ref = 0; Hp = np.sum(h*np.sqrt(cv[ref]/cv)); Hp = Hp/2 if p['base'] == 'drained' else Hp
                    Uf = terz(cv[ref]*tf/Hp**2)
                elif k == 'EQ':
                    Uf = terz((h.sum()/np.sum(h/(cv*mv)))/(np.dot(mv, h)/h.sum())*tf/Hdr**2)
                else:
                    Uf = terz(np.dot(cv, h)/h.sum()*tf/Hdr**2)
            t50m, t90m = float(np.interp(.5, Uf, tf)), float(np.interp(.9, Uf, tf))
        r['methods'][k] = dict(max_abs_error=float(np.max(np.abs(U-ex))), err_at_T=[float(np.interp(x, T, np.abs(U-ex))) for x in (.01, .1, .5)],
                               t50=t50m, t90=t90m)
    b.axhline(1e-6, color='k', lw=1.4, label='this paper: tolerance $10^{-6}$')
    a.set(ylim=(1, 0), title=p['label'], ylabel='$U_s$' if j == 0 else None)
    b.set(xlabel='$T=t/(\\sum_i\\ell_i)^2$', ylabel='$|U_s-U_s^{\\mathrm{exact}}|$' if j == 0 else None, ylim=(1e-8, 1))
    a.grid(True, which='both', alpha=.25); b.grid(True, which='both', alpha=.25)
    res[key] = r
ax[0, 0].legend(frameon=False, fontsize=7, loc='lower left')
ax[1, 0].legend(frameon=False, fontsize=7, loc='lower left')
fig.savefig(ROOT/'figures/method_comparison.pdf'); fig.savefig(ROOT/'figures/method_comparison.png', dpi=100)
(ROOT/'results/method_comparison.json').write_text(json.dumps(res, indent=1)+'\n')
for k, r in res.items():
    print('==', k, 't50 %.3f t90 %.3f' % (r['t50'], r['t90']))
    for m, v in r['methods'].items():
        print('  %-8s maxerr %.3f  err@T=.01/.1/.5 %s  t50 %s t90 %s' % (m, v['max_abs_error'], [round(x, 4) for x in v['err_at_T']],
              None if v['t50'] is None else round(v['t50'], 3), None if v['t90'] is None else round(v['t90'], 3)))

# ---------------------------------------------------------------- error table
NAMES = [('TT', 'Transformed thickness (NAVFAC)'), ('EQ', 'Equivalent layer, harmonic $k$'),
         ('AVG', 'Thickness-averaged $c_v$'), ('SS-3', 'Eigenfunction series, 3 modes'),
         ('SS-10', 'Eigenfunction series, 10 modes'), ('FD-4', 'Finite differences, 4 cells/layer'),
         ('FD-32', 'Finite differences, 32 cells/layer')]
def pct(v, ref):
    x = 100*(v/ref-1)
    return "0.0" if abs(x) < 0.05 else (f"$-${abs(x):.1f}" if x < 0 else f"$+${x:.1f}")
def err(v): return f"{v:.3f}" if v >= 5e-4 else f"${v:.0e}$".replace('e-0', '\\times10^{-').replace('$', '$') if False else (f"{v:.3f}" if v >= 5e-4 else "$<5\\times10^{-4}$")
L = [r'\begin{tabular}{l' + 'rrr'*3 + '}', r'\toprule',
     r'Method & \multicolumn{3}{c}{(a) Soft over stiffer} & \multicolumn{3}{c}{(b) Crust over soft} & \multicolumn{3}{c}{(c) Sk\aa-Edeby, 8 layers} \\',
     r'\cmidrule(lr){2-4}\cmidrule(lr){5-7}\cmidrule(lr){8-10}',
     r' & $\max|\Delta U_s|$ & $t_{50}$ (\%) & $t_{90}$ (\%) & $\max|\Delta U_s|$ & $t_{50}$ (\%) & $t_{90}$ (\%) & $\max|\Delta U_s|$ & $t_{50}$ (\%) & $t_{90}$ (\%) \\', r'\midrule',
     r'\multicolumn{10}{l}{\emph{Conventional: one equivalent layer}} \\']
for i, (k, nm) in enumerate(NAMES):
    if k == 'SS-3': L.append(r'\midrule'); L.append(r'\multicolumn{10}{l}{\emph{Advanced: layered solution without error bound}} \\')
    cells = []
    for prof in ('two', 'crust', 'ska'):
        m = res[prof]['methods'][k]
        cells += [err(m['max_abs_error']), pct(m['t50'], res[prof]['t50']), pct(m['t90'], res[prof]['t90'])]
    L.append(nm + ' & ' + ' & '.join(cells) + r' \\')
L.append(r'\midrule')
L.append(r'This paper, certified & \multicolumn{3}{c}{$\leq10^{-6}$, exact} & \multicolumn{3}{c}{$\leq10^{-6}$, exact} & \multicolumn{3}{c}{$\leq10^{-6}$, exact} \\')
L.append(r'\midrule')
L.append(r'Certified $t_{50}$, $t_{90}$ (yr)' + ''.join(' & & %.2f & %.2f' % (res[q]['t50'], res[q]['t90']) for q in ('two', 'crust', 'ska')) + r' \\')
L += [r'\bottomrule', r'\end{tabular}']
(ROOT/'results/method_comparison_table.tex').write_text('\n'.join(L)+'\n')
print('\n'.join(L))
