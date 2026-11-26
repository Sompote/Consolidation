"""Appendix C: every intermediate number of the Section 8 hand calculation, written as LaTeX
tables (results/appC_*.tex) and checked against the 800-mode reference."""
import json
from pathlib import Path
import numpy as np
from scipy.special import erfc
from scipy.optimize import brentq
import hand_example as he
ROOT = Path(__file__).resolve().parents[1]
def sci(x, d=3, sign=False):
    if x == 0: return '$0$'
    ex = int(np.floor(np.log10(abs(x)))); m = x/10**ex
    if -1 <= ex <= 0: return f"${x:+.{d+1}f}$" if sign else f"${x:.{d+1}f}$"
    ms = f"{m:+.{d}f}" if sign else f"{m:.{d}f}"
    return f"${ms}\\times10^{{{ex}}}$"
ell, e, M, r, tau, Q = he.ell, he.e, he.M, he.r, he.tau, he.Q
ref = he.ref
ECH = [('interface reflection', r, 2*ell[0]), ('base return', tau**2, 2*ell[0]+2*ell[1]), ('double reflection', -r**2, 4*ell[0])]
out = {}
# --- echo tables at t = 1, 5, 10 yr
L = []
for t in (1., 5., 10.):
    rt = np.sqrt(t/np.pi); rows = []; tot = rt
    for nm, C, Lk in ECH:
        y = Lk/(2*np.sqrt(t)); er = erfc(y); ex = np.exp(-y*y); F = Lk*er-2*np.sqrt(t/np.pi)*ex
        rows.append((nm, C, Lk, y, er, ex, F, C*F)); tot += C*F
    U = 2*e[0]/M*tot
    out[str(t)] = dict(sqrt_t_pi=rt, rows=rows, bracket=tot, U=U, s=1000*Q*M*U, ref=ref.reference(t))
    L.append(f"\\multicolumn{{8}}{{l}}{{\\emph{{$t={t:g}$ yr: $\\sqrt{{t/\\pi}}={rt:.5f}$}}}} \\\\")
    for nm, C, Lk, y, er, ex, F, CF in rows:
        L.append(f"& {nm} & ${C:+.4f}$ & {Lk:g} & {y:.4f} & {er:.3e} & {ex:.3e} & ${F:.4e}$ & ${CF:+.4e}$ \\\\".replace('& {nm}', ''))
    L.append(f"\\multicolumn{{8}}{{r}}{{bracket $={tot:.5f}$, \\quad $U_s=0.363636\\times{tot:.5f}={U:.5f}$, \\quad $s={1000*Q*M*U:.1f}$ mm (reference {ref.reference(t):.5f})}} \\\\")
    if t != 10.: L.append('\\midrule')
fix = []
for line in L:
    fix.append(line)
tab = ['\\begin{tabular}{lrrrrrrr}', '\\toprule',
       'Echo & $C_k$ & $L_k$ & $L_k/2\\sqrt t$ & erfc & $e^{-L_k^2/4t}$ & $F_t(L_k)$ & $C_kF_t(L_k)$ \\\\', '\\midrule']
for nm_line in L:
    tab.append(nm_line)
tab += ['\\bottomrule', '\\end{tabular}']
# rebuild rows with names (simple and explicit)
tab = ['\\begin{tabular}{lrrrrrrr}', '\\toprule',
       'Echo & $C_k$ & $L_k$ & $L_k/2\\sqrt t$ & erfc$(\\cdot)$ & $e^{-(L_k/2\\sqrt t)^2}$ & $F_t(L_k)$ & $C_kF_t(L_k)$ \\\\', '\\midrule']
for t in (1., 5., 10.):
    d = out[str(t)]
    tab.append(f"\\multicolumn{{8}}{{l}}{{$t={t:g}$ yr, \\quad $\\sqrt{{t/\\pi}}={d['sqrt_t_pi']:.5f}$}} \\\\")
    for nm, C, Lk, y, er, ex, F, CF in d['rows']:
        tab.append(f"{nm} & ${C:+.4f}$ & {Lk:g} & {y:.3f} & {sci(er)} & {sci(ex)} & {sci(F)} & {sci(CF, sign=True)} \\\\")
    tab.append(f"\\multicolumn{{8}}{{r}}{{sum $={d['bracket']:.5f}$; \\ $U_s={d['U']:.5f}$ (reference {d['ref']:.5f}); \\ $s={d['s']:.1f}$ mm}} \\\\")
    if t != 10.: tab.append('\\midrule')
tab += ['\\bottomrule', '\\end{tabular}']
(ROOT/'results/appC_echoes.tex').write_text('\n'.join(tab)+'\n')

# --- secant iterations, first and second roots
f = lambda w: np.tan(w*ell[0])*np.tan(w*ell[1])-e[0]/e[1]
def secant(a, b, n=7):
    rows = [(0, a, f(a)), (1, b, f(b))]
    for k in range(2, n):
        c = b-f(b)*(b-a)/(f(b)-f(a)); a, b = b, c; rows.append((k, c, f(c)))
    return rows
s1 = secant(.2, .3); s2 = secant(.60, .70)
w1 = brentq(f, 1e-9, np.pi/(2*ell.max())-1e-12); w2 = brentq(f, np.pi/6+1e-9, np.pi/4)
tab = ['\\begin{tabular}{rrrcrrr}', '\\toprule', '\\multicolumn{3}{c}{First root} && \\multicolumn{3}{c}{Second root} \\\\',
       '\\cmidrule(lr){1-3}\\cmidrule(lr){5-7}', 'Step & $\\omega$ (yr$^{-1/2}$) & $f(\\omega)$ && Step & $\\omega$ (yr$^{-1/2}$) & $f(\\omega)$ \\\\', '\\midrule']
for (k, a, fa), (k2, b, fb) in zip(s1, s2):
    tab.append(f"{k} & {a:.6f} & {sci(fa, 2, True)} && {k2} & {b:.6f} & {sci(fb, 2, True)} \\\\")
tab += ['\\bottomrule', '\\end{tabular}']
(ROOT/'results/appC_roots.tex').write_text('\n'.join(tab)+'\n')
out['roots'] = dict(w1=w1, w2=w2, lam1=w1**2, lam2=w2**2, ref_w=[float(np.sqrt(ref.lam[0])), float(np.sqrt(ref.lam[1]))],
                    secant1=[x[1] for x in s1], secant2=[x[1] for x in s2])

# --- weight
A = np.sin(w1*ell[0])/np.cos(w1*ell[1])
p = dict(sin_w1l1=np.sin(w1*ell[0]), cos_w1l1=np.cos(w1*ell[0]), sin_w1l2=np.sin(w1*ell[1]), cos_w1l2=np.cos(w1*ell[1]),
         sin_2w1l1=np.sin(2*w1*ell[0]), sin_2w1l2=np.sin(2*w1*ell[1]))
I1a = e[0]*(1-p['cos_w1l1'])/w1; I1b = e[1]*A*p['sin_w1l2']/w1
I2a = e[0]*(ell[0]/2-p['sin_2w1l1']/(4*w1)); I2b = e[1]*A*A*(ell[1]/2+p['sin_2w1l2']/(4*w1))
w_1 = (I1a+I1b)**2/(M*(I2a+I2b))
out['weight'] = dict(A=A, **p, I1a=I1a, I1b=I1b, I2a=I2a, I2b=I2b, w1=w_1, ref_w1=float(ref.weights[0]))
lam1, lam2 = w1**2, w2**2
out['interval'] = {str(t): dict(e1=np.exp(-lam1*t), e2=np.exp(-lam2*t), up=1-w_1*np.exp(-lam1*t),
                                lo1=1-np.exp(-lam1*t), lo2=1-w_1*np.exp(-lam1*t)-(1-w_1)*np.exp(-lam2*t), ref=ref.reference(t)) for t in (10., 20., 30.)}
out['t90'] = dict(lo=np.log(10*w_1)/lam1, hi=np.log(10)/lam1, ref=brentq(lambda t: ref.reference(t)-.9, 1, 100))
# --- staged load: 60 kPa at t=0, +40 kPa at t=2 yr, settlement at 5 yr
def Uecho(t):
    return 2*e[0]/M*(np.sqrt(t/np.pi)+sum(C*(Lk*erfc(Lk/(2*np.sqrt(t)))-2*np.sqrt(t/np.pi)*np.exp(-Lk*Lk/(4*t))) for _, C, Lk in ECH))
U5, U3 = Uecho(5.), Uecho(3.)
out['staged'] = dict(U5=U5, U3=U3, s=1000*M*(60*U5+40*U3), s_ref=1000*M*(60*ref.reference(5.)+40*ref.reference(3.)))
# --- nonlinear common factor
beta = .005; G = (np.exp(beta*Q)-1)/beta
out['nonlinear'] = dict(beta=beta, GQ=G, sinf=1000*G*M, s10=1000*G*M*out['10.0']['U'])
(ROOT/'results/appC.json').write_text(json.dumps(out, indent=1, default=float)+'\n')
print(json.dumps({k: v for k, v in out.items() if k not in ('1.0', '5.0', '10.0')}, indent=1, default=float))
for t in ('1.0', '5.0', '10.0'): print(t, round(out[t]['U'], 6), round(out[t]['ref'], 6))
