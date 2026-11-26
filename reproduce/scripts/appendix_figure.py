"""Appendix C figure: one panel per hand-calculation step for the two-layer example."""
import json
from pathlib import Path
import numpy as np
from scipy.special import erfc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import hand_example as he
ROOT = Path(__file__).resolve().parents[1]
import os, re
AUX = ROOT/os.environ.get('PAPER_AUX', 'paper.aux'); SUF = os.environ.get('FIG_SUFFIX', '')
_aux = AUX.read_text() if AUX.exists() else ''
_m = re.search(r'\\newlabel\{eq:echo\}\{\{([^}]+)', _aux); EQ_ECHO = _m.group(1) if _m else '?'
def tex(x):
    ex = int(np.floor(np.log10(abs(x)))); return f"{x/10**ex:.3f}\\times10^{{{ex}}}"
D = json.load(open(ROOT/'results/appC.json'))
ell, e, M, r, tau, ref = he.ell, he.e, he.M, he.r, he.tau, he.ref
ECH = [(r, 2*ell[0], 'echo 1'), (tau**2, 2*ell[0]+2*ell[1], 'echo 2'), (-r**2, 4*ell[0], 'echo 3')]
F = lambda L, t: L*erfc(L/(2*np.sqrt(t)))-2*np.sqrt(t/np.pi)*np.exp(-L*L/(4*t))
P = 2*e[0]/M
def Ue(t, k): return P*(np.sqrt(t/np.pi)+sum(C*F(L, t) for C, L, _ in ECH[:k]))
w1, lam1, lam2 = D['weight']['w1'], D['roots']['lam1'], D['roots']['lam2']
plt.rcParams.update({'font.family': 'serif', 'font.size': 9})
fig, axs = plt.subplots(3, 2, figsize=(10, 11.2), constrained_layout=True); ax = axs.ravel()

# (a) build-up of U_s from the echoes
a = ax[0]; T = np.geomspace(.3, 20, 300)
a.semilogx(T, [ref.reference(t) for t in T], 'k-', lw=2.2, alpha=.35, label='reference (800 modes)')
for k, (ls, col, lab) in enumerate((('--', 'C3', 'one-layer term only'), ('-.', 'C1', '+ echo 1 ($C=r$, $L=8$)'),
                                    (':', 'C0', '+ echo 2 ($C=\\tau^2$, $L=14$)'), ('-', 'C2', '+ echo 3 ($C=-r^2$, $L=16$)'))):
    a.semilogx(T, [Ue(t, k) for t in T], ls, color=col, lw=1.3, label=lab)
for t in (1, 5, 10):
    a.plot(t, D[f'{float(t)}']['U'], 'ko', ms=5); a.annotate(f"$U_s={D[f'{float(t)}']['U']:.4f}$", (t, D[f'{float(t)}']['U']), xytext=(-8, 8), textcoords='offset points', ha='right', fontsize=8)
a.set(xlabel='$t$ (years)', ylabel='$U_s$', ylim=(0, 1), title='(a) Step 3: settlement built up from the echoes')
a.grid(True, alpha=.25); a.legend(frameon=False, fontsize=7.5, loc='upper left')

# (b) waterfall of the bracket at t = 10 yr
a = ax[1]; d10 = D['10.0']; parts = [('$\\sqrt{t/\\pi}$', d10['sqrt_t_pi'])]+[(f'{n}\n$C_kF_t$', row[7]) for n, row in zip(('echo 1', 'echo 2', 'echo 3'), d10['rows'])]
x = 0; base = 0.
for i, (lab, v) in enumerate(parts):
    if i == 0:
        a.bar(i, v, color='C3', alpha=.7); top = v
    else:
        a.bar(i, v, bottom=top, color='C0' if v < 0 else 'C2', alpha=.8); top += v
    a.text(i, top+.004 if v > 0 or i == 0 else top-.004, f'{v:+.5f}' if i else f'{v:.5f}', ha='center', va='bottom' if (v > 0 or i == 0) else 'top', fontsize=8)
a.bar(len(parts), top, color='k', alpha=.6); a.text(len(parts), top+.004, f'sum {top:.5f}', ha='center', va='bottom', fontsize=8)
a.set_xticks(range(len(parts)+1)); a.set_xticklabels([p[0] for p in parts]+['bracket'], fontsize=8)
a.set(ylim=(1.70, 1.80), ylabel=f'value of the bracket in Eq. ({EQ_ECHO})', title=f'(b) Step 3 at $t=10$ yr: $U_s=0.363636\\times{top:.5f}={P*top:.5f}$')
a.grid(True, axis='y', alpha=.25)

# (c) root finding
a = ax[2]; f = lambda w: np.tan(4*w)*np.tan(3*w)-2
W = np.linspace(.001, .85, 4000); Fv = f(W); Fv[np.abs(Fv) > 8] = np.nan
a.plot(W, Fv, 'k-', lw=1.2, label='$f(\\omega)=\\tan4\\omega\\,\\tan3\\omega-2$')
a.axhline(0, color='.5', lw=.8)
for xp, lab in ((np.pi/8, '$\\pi/8$'), (np.pi/6, '$\\pi/6$'), (np.pi/4, '$\\pi/4$')):
    a.axvline(xp, color='.6', ls=':', lw=.9); a.text(xp, 7.2, lab, ha='center', fontsize=8, color='.4')
a.axvspan(0, np.pi/8, color='C2', alpha=.10, label='bracket of root 1'); a.axvspan(np.pi/6, np.pi/4, color='C0', alpha=.10, label='bracket of root 2')
for key, col in (('secant1', 'C2'), ('secant2', 'C0')):
    it = np.array(D['roots'][key]); a.plot(it, f(it), 'o', color=col, ms=4, mfc='none')
    for k, w in enumerate(it[:4]): a.annotate(str(k), (w, f(w)), xytext=(3, 3), textcoords='offset points', fontsize=7, color=col)
a.plot([D['roots']['w1'], D['roots']['w2']], [0, 0], 'r*', ms=11, label=f"roots $\\omega_1={D['roots']['w1']:.4f}$, $\\omega_2={D['roots']['w2']:.4f}$")
a.set(xlabel='$\\omega$ (yr$^{-1/2}$)', ylabel='$f(\\omega)$', ylim=(-8, 8), xlim=(0, .85), title='(c) Step 4: secant iterations for the first two roots')
a.legend(frameon=False, fontsize=7.5, loc='lower left'); a.grid(True, alpha=.25)

# (d) first mode shape in physical depth
a = ax[3]; wr = D['roots']['w1']; A = D['weight']['A']
z1 = np.linspace(0, 4, 200); z2 = np.linspace(4, 10, 200)
p1 = np.sin(wr*z1/np.sqrt(he.cv[0])); p2 = A*np.cos(wr*(ell[1]-(z2-4)/np.sqrt(he.cv[1])))
a.axhspan(0, 4, color='#f3e2cf', alpha=.7, lw=0); a.axhspan(4, 10, color='#dfe8f3', alpha=.7, lw=0)
a.plot(p1, z1, 'C3-', lw=1.8); a.plot(p2, z2, 'C3-', lw=1.8, label='$\\phi_1$')
a.fill_betweenx(z1, 0, p1, color='C3', alpha=.15); a.fill_betweenx(z2, 0, p2, color='C3', alpha=.15)
a.text(.05, 2, f"layer 1: $\\phi=\\sin\\omega_1x$\n$\\int m\\phi\\,dz={tex(D['weight']['I1a'])}$\n$\\int m\\phi^2dz={tex(D['weight']['I2a'])}$", fontsize=8, va='center')
a.text(.05, 7.6, f"layer 2: $\\phi=A\\cos\\omega_1(\\ell_2-x)$, $A={A:.4f}$\n$\\int m\\phi\\,dz={tex(D['weight']['I1b'])}$\n$\\int m\\phi^2dz={tex(D['weight']['I2b'])}$", fontsize=8, va='center')
a.text(1.0, 9.6, f'$w_1={w1:.4f}$', fontsize=9, ha='right', weight='bold')
a.axhline(4, color='k', lw=.6, ls='--')
a.set(xlabel='$\\phi_1$', ylabel='depth $z$ (m)', ylim=(10, 0), xlim=(0, 1.42), title='(d) Step 5: first mode shape and its weight')
a.grid(True, alpha=.25)

# (e) interval and t90
a = ax[4]; T = np.linspace(.5, 45, 400)
up = 1-w1*np.exp(-lam1*T); lo1 = 1-np.exp(-lam1*T); lo2 = up-(1-w1)*np.exp(-lam2*T)
a.fill_between(T, lo1, up, color='C0', alpha=.15, lw=0, label='interval, 1 root'); a.fill_between(T, lo2, up, color='C0', alpha=.4, lw=0, label='interval, 2 roots')
a.plot(T, [ref.reference(t) for t in T], 'k-', lw=1.2, label='reference')
a.plot(T[T <= 12], [Ue(t, 3) for t in T[T <= 12]], 'C2--', lw=1.2, label='echoes (Step 3)')
a.axhline(.9, color='.5', lw=.8, ls=':')
t90lo, t90hi = D['t90']['lo'], D['t90']['hi']
a.annotate('', xy=(t90hi, .9), xytext=(t90lo, .9), arrowprops=dict(arrowstyle='<->', color='C3', lw=1.3))
a.annotate(f'$t_{{90}}\\in[{t90lo:.2f},\\,{t90hi:.2f}]$ yr (one root)', ((t90lo+t90hi)/2, .9), xytext=(22, .62), fontsize=8, color='C3', arrowprops=dict(arrowstyle='->', color='C3', lw=.8))
a.plot(20, D['interval']['20.0']['ref'], 'ko', ms=4); a.annotate('$t=20$ yr: [0.82446, 0.82453]', (20, D['interval']['20.0']['ref']), xytext=(4, -16), textcoords='offset points', fontsize=7.5)
a.set(xlabel='$t$ (years)', ylabel='$U_s$', ylim=(0, 1), xlim=(0, 45), title='(e) Step 6: two-sided interval and the time to 90 percent')
a.legend(frameon=False, fontsize=7.5, loc='lower right'); a.grid(True, alpha=.25)

# (f) staged load
a = ax[5]; T = np.linspace(.01, 8, 400)
U = lambda t: np.array([ref.reference(x) if x > 0 else 0. for x in np.atleast_1d(t)])
s1 = 1000*M*60*U(T); s2 = 1000*M*40*U(T-2)
a.plot(T, s1, 'C0--', lw=1.2, label='60 kPa at $t=0$'); a.plot(T, s2, 'C1--', lw=1.2, label='40 kPa at $t=2$ yr')
a.plot(T, s1+s2, 'k-', lw=1.6, label='sum (staged load)')
a.plot(5, D['staged']['s'], 'ro', ms=5); a.annotate(f"$s(5)=0.011\\,[60U_s(5)+40U_s(3)]$\n$={D['staged']['s']:.1f}$ mm", (5, D['staged']['s']), xytext=(5.25, 640), textcoords='data', fontsize=8, ha='left', arrowprops=dict(arrowstyle='->', lw=.8))
a2 = a.twinx(); a2.step([0, 2, 2, 8], [60, 60, 100, 100], where='post', color='.6', lw=.9); a2.set_ylim(0, 300); a2.set_ylabel('load (kPa)', color='.45')
a.set(xlabel='$t$ (years)', ylabel='settlement (mm)', ylim=(720, 0), xlim=(-.2, 9.6), title='(f) Step 7: staged load by superposition')
a.legend(frameon=False, fontsize=7.5, loc='lower left'); a.grid(True, alpha=.25)
fig.savefig(ROOT/f'figures/appC_steps{SUF}.pdf'); fig.savefig(ROOT/'figures/appC_steps.png', dpi=90)
print('ok')
