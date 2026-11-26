"""Section 8 hand-calculation example (surface-echo form for early times, one-mode interval for late times): two clay layers, drained top, sealed base.
Every quantity a reader computes by hand is computed here the same way and checked
against the 800-mode spectral reference (bounded_hybrid.BoundedModel).
Writes results/hand_example.json and results/hand_example_table.tex."""
import json
from pathlib import Path
import numpy as np
from scipy.special import erfc
from scipy.optimize import brentq
from bounded_hybrid import BoundedModel
ROOT = Path(__file__).resolve().parents[1]

# soil data (SI-practical units: m, yr, kPa)
h = np.array([4., 6.]); cv = np.array([1., 4.]); mv = np.array([2e-3, 0.5e-3]); Q = 100.
D = cv*mv
ell = h/np.sqrt(cv); e = mv*np.sqrt(cv); M = float(np.dot(mv, h))
r = (e[0]-e[1])/(e[0]+e[1]); tau = 2*np.sqrt(e[0]*e[1])/(e[0]+e[1])
ref = BoundedModel(h, D, mv, modes=800)

def F(y, t):
    return y*erfc(y/(2*np.sqrt(t)))-2*np.sqrt(t/np.pi)*np.exp(-y*y/(4*t))

def hand_terms(t, order):
    """Exact path enumeration up to `order` using the scattering graph (as on paper)."""
    wave = {(0, (0, 0)): 1.}; rows = []
    for n in range(order+1):
        for (j, cnt), c in wave.items():
            i = j//2; L = float(np.dot(cnt, ell))
            term = np.sqrt(e[0]*e[i])*c*(F(L+ell[i], t)-F(L, t))/M
            rows.append(dict(order=n, state=f"{i+1}{'+' if j%2==0 else '-'}", C=float(c), L=L, term=float(term)))
        wave = ref.advance(wave)
    return rows

out = dict(h=h.tolist(), cv=cv.tolist(), mv=mv.tolist(), Q=Q, ell=ell.tolist(), e=e.tolist(), r=r, tau=tau,
           sum_mh=M, s_inf_mm=1000*Q*M)

# short time: t = 1 yr, paths to order 2, with path-count bound
short = {}
for t in (0.5, 1., 2.):
    rows = hand_terms(t, 2)
    U2 = sum(x['term'] for x in rows)
    U0 = rows[0]['term']; Uterz = 2*mv[0]*np.sqrt(cv[0]*t/np.pi)/M
    short[str(t)] = dict(rows=rows, U_order0=U0, U_terzaghi_early=float(Uterz), U_order2=U2,
                         path_count_bound=ref.old_bound(2, t), reference=ref.reference(t))
out['short'] = short

# long time: first root of tan(w l1) tan(w l2) = e1/e2 and its weight
f = lambda w: np.tan(w*ell[0])*np.tan(w*ell[1])-e[0]/e[1]
wmax = np.pi/(2*max(ell))
w1 = brentq(f, 1e-9, wmax-1e-12)
# secant iterations from a hand start (record them)
it = []; a, b = 0.2, 0.3
for _ in range(6):
    c = b-f(b)*(b-a)/(f(b)-f(a)); it.append(float(c)); a, b = b, c
A = np.sin(w1*ell[0])/np.cos(w1*ell[1])
Im = e[0]*(1-np.cos(w1*ell[0]))/w1+e[1]*A*np.sin(w1*ell[1])/w1
Im2 = e[0]*(ell[0]/2-np.sin(2*w1*ell[0])/(4*w1))+e[1]*A*A*(ell[1]/2+np.sin(2*w1*ell[1])/(4*w1))
w_1 = Im**2/(M*Im2)
lam1 = w1**2
out['mode1'] = dict(omega1=float(w1), lambda1=float(lam1), A=float(A), int_m_phi=float(Im), int_m_phi2=float(Im2),
                    weight1=float(w_1), secant_from_0p2_0p3=it, ref_omega1=float(np.sqrt(ref.lam[0])), ref_weight1=float(ref.weights[0]),
                    omega2_ref=float(np.sqrt(ref.lam[1])))
longt = {}
for t in (2., 5., 10., 20.):
    up = 1-w_1*np.exp(-lam1*t); lo1 = 1-np.exp(-lam1*t)
    lo2 = 1-w_1*np.exp(-lam1*t)-(1-w_1)*np.exp(-ref.lam[1]*t)
    longt[str(t)] = dict(upper=float(up), lower_one_root=float(lo1), lower_two_roots=float(lo2), reference=ref.reference(t))
out['long'] = longt
t90_ref = brentq(lambda t: ref.reference(t)-.9, .1, 200)
out['t90'] = dict(lower=float(np.log(10*w_1)/lam1), upper=float(np.log(10)/lam1), reference=float(t90_ref),
                  one_mode=float(np.log(10*w_1)/lam1))
t50_ref = brentq(lambda t: ref.reference(t)-.5, .01, 200)
out['t50'] = dict(reference=float(t50_ref), one_mode=float(np.log(2*w_1)/lam1), upper=float(np.log(2)/lam1))
(ROOT/'results/hand_example.json').write_text(json.dumps(out, indent=2)+'\n')

def Upath(t, M): return sum(x['term'] for x in hand_terms(t, M))

# surface-echo form: U_s = (2 e1/sum m h)[sqrt(t/pi) + sum_k C_k F_t(L_k)], exact with all echoes
def echoes(maxorder=40):
    wave = {(0, (0, 0)): 1.}; arr = []
    for n in range(maxorder+1):
        for (j, cnt), c in wave.items():
            if j == 1: arr.append((float(c), float(np.dot(cnt, ell))+ell[0]))
        wave = ref.advance(wave)
    return sorted(arr, key=lambda a: a[1])
ECHO = echoes()
HAND3 = [(r, 2*ell[0]), (tau**2, 2*ell[0]+2*ell[1]), (-r**2, 4*ell[0])]   # the three written out in the text
assert all(abs(c-ce) < 1e-12 and abs(L-Le) < 1e-12 for (c, L), (ce, Le) in zip(sorted(HAND3, key=lambda a: a[1]), ECHO[:3]))
def Uecho(t, k, arr=None):
    arr = sorted(HAND3, key=lambda a: a[1]) if arr is None else arr
    return float(2*e[0]*(np.sqrt(t/np.pi)+sum(c*F(L, t) for c, L in arr[:k]))/M)
out['echoes_first5'] = ECHO[:5]
out['echo_all_max_error'] = float(max(abs(Uecho(t, len(ECHO), ECHO)-ref.reference(t)) for t in (1, 5, 10, 20, 40)))
out['echo'] = {str(t): {str(k): dict(U=Uecho(t, k), error=Uecho(t, k)-ref.reference(t)) for k in (0, 1, 3)} for t in (1., 2., 5., 10., 20.)}
out['echo_terms_t1'] = dict(sqrt_t_pi=float(np.sqrt(1/np.pi)), F_8=float(F(8., 1.)), prefactor=float(2*e[0]/M))
out['echo_terms_t10'] = dict(sqrt_t_pi=float(np.sqrt(10/np.pi)), F_8=float(F(8., 10.)), F_14=float(F(14., 10.)), F_16=float(F(16., 10.)))
t50_e1 = brentq(lambda t: Uecho(t, 1)-.5, 1., 20.)
out['t50']['echo1'] = float(t50_e1)
out['t50']['paths_order2'] = float(brentq(lambda t: Upath(t, 2)-.5, 1., 20.))
(ROOT/'results/hand_example.json').write_text(json.dumps(out, indent=2)+'\n')

sinf = 1000*Q*M
L = [r'\begin{tabular}{rllrrr}', r'\toprule',
     r'$t$ (yr) & Hand route & Terms or roots & $U_s$ by hand & Reference & $s$ (mm) \\', r'\midrule']
for t, ks in (('1.0', (0,)), ('5.0', (0, 1, 3)), ('10.0', (0, 1, 3))):
    for k in ks:
        d = out['echo'][t][str(k)]
        name = 'one-layer formula' if k == 0 else f'surface echoes'
        L.append(f"{float(t):g} & {name} & {k} echo{'es' if k != 1 else ''} & {d['U']:.5f} & {ref.reference(float(t)):.5f} & {sinf*d['U']:.0f}"+r' \\')
L.append(r'\midrule')
for t in ('10.0', '20.0'):
    d = out['long'][t]
    L.append(f"{float(t):g} & one-mode interval & 1 root & [{d['lower_one_root']:.5f}, {d['upper']:.5f}] & {d['reference']:.5f} & {sinf*d['lower_one_root']:.0f}--{sinf*d['upper']:.0f}"+r' \\')
    L.append(f"{float(t):g} & one-mode interval & 2 roots & [{d['lower_two_roots']:.5f}, {d['upper']:.5f}] & {d['reference']:.5f} & {sinf*d['lower_two_roots']:.0f}--{sinf*d['upper']:.0f}"+r' \\')
L.append(r'\midrule')
L.append(f"$t_{{50}}$ & surface echoes & 1 echo & {out['t50']['echo1']:.3f} yr & {out['t50']['reference']:.3f} yr & 550"+r' \\')
L.append(f"$t_{{90}}$ & one-mode interval & 1 root & [{out['t90']['lower']:.2f}, {out['t90']['upper']:.2f}] yr & {out['t90']['reference']:.2f} yr & 990"+r' \\')
L += [r'\bottomrule', r'\end{tabular}']
(ROOT/'results/hand_example_table.tex').write_text('\n'.join(L)+'\n')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
fig, ax = plt.subplots(figsize=(6.6, 3.9), constrained_layout=True)
T = np.geomspace(.05, 60, 300)
ax.semilogx(T, [ref.reference(t) for t in T], 'k-', lw=1.8, label='reference (800 modes)')
ax.semilogx(T, [Uecho(t, 0) for t in T], ':', color='C3', lw=1.3, label='one-layer formula (no echo)')
ax.semilogx(T, [Uecho(t, 1) for t in T], '-.', color='C3', lw=1.2, label='one surface echo')
ax.semilogx(T, [Uecho(t, 3) for t in T], '--', color='C3', lw=1.2, label='three surface echoes')
up = 1-w_1*np.exp(-lam1*T); lo1 = 1-np.exp(-lam1*T); lo2 = 1-w_1*np.exp(-lam1*T)-(1-w_1)*np.exp(-ref.lam[1]*T)
ax.fill_between(T, lo1, up, color='C0', alpha=.15, lw=0, label='one-mode interval, 1 root')
ax.fill_between(T, lo2, up, color='C0', alpha=.35, lw=0, label='one-mode interval, 2 roots')
ax.set(xlabel='time $t$ (years)', ylabel='$U_s$', ylim=(0, 1), xlim=(T[0], T[-1]))
ax.grid(True, alpha=.25); ax.legend(frameon=False, fontsize=7.5, loc='upper left')
fig.savefig(ROOT/'figures/hand_example.pdf')
print(json.dumps({k: out[k] for k in ('echoes_first5', 'echo_all_max_error', 'echo', 'echo_terms_t1', 'echo_terms_t10', 't50', 't90')}, indent=1))
