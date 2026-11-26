"""New Fig. 1 (Computers and Geotechnics version): the layered consolidation problem in plain terms.
(a) 2.5D isometric soil column with load, drainage and interface rules, (b) excess pore pressure
isochrones computed with the layered solution, (c) settlement against time with s = U_s s_inf."""
import os, sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.patches import Polygon
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT.parent/'src'))
from terzaghi_layered import Column, Layer
OUT = ROOT/'figures/problem_iso.pdf'
plt.rcParams.update({'font.family': 'serif', 'font.size': 9, 'mathtext.fontset': 'cm'})

h = np.array([2., 4., 4.]); cv = np.array([5., 1., 4.]); mv = np.array([.4e-3, 2.5e-3, .5e-3])
names = ['stiff crust', 'soft clay', 'stiffer clay']
cols = ['#d6c09a', '#f3e2cf', '#dfe8f3']
col = Column([Layer(*x) for x in zip(h, cv, mv)], base='sealed', modes=300)
Q = 100.0; H = h.sum(); zb = np.concatenate([[0], np.cumsum(h)])
sinf = 1000*Q*np.dot(mv, h)

C30, S30 = np.cos(np.pi/6), np.sin(np.pi/6)
def shade(c, f): return tuple(np.clip(np.array(mcolors.to_rgb(c))*f, 0, 1))
def prism(ax, x0, ytop, w, hh, d, c, top=False):
    dx, dy = d*C30, d*S30
    ax.add_patch(Polygon([[x0, ytop-hh], [x0+w, ytop-hh], [x0+w, ytop], [x0, ytop]], fc=c, ec='k', lw=.8, zorder=2))
    ax.add_patch(Polygon([[x0+w, ytop-hh], [x0+w+dx, ytop-hh+dy], [x0+w+dx, ytop+dy], [x0+w, ytop]], fc=shade(c, .82), ec='k', lw=.8, zorder=2))
    if top:
        ax.add_patch(Polygon([[x0, ytop], [x0+w, ytop], [x0+w+dx, ytop+dy], [x0+dx, ytop+dy]], fc=shade(c, 1.04), ec='k', lw=.8, zorder=2))

fig = plt.figure(figsize=(6.4, 7.6))
gs = fig.add_gridspec(2, 2, height_ratios=[1.1, 1.0], left=.11, right=.985, top=.96, bottom=.075, wspace=.4, hspace=.2)
axA = fig.add_subplot(gs[0, :]); axB = fig.add_subplot(gs[1, 0]); axC = fig.add_subplot(gs[1, 1])

# ---------------------------------------------------------------- (a) isometric column
ax = axA
W, D = 7.0, 3.0; dx, dy = D*C30, D*S30
top = H
for i in range(3):
    yt = top - zb[i]
    prism(ax, 0, yt, W, h[i], D, cols[i], top=(i == 0))
    ax.text(W/2, yt-h[i]/2, f'layer {i+1}: {names[i]}\n$h_{i+1}$, $c_{{v,{i+1}}}$, $m_{{v,{i+1}}}$, $k_{i+1}$',
            ha='center', va='center', fontsize=7.6, zorder=3)
# load
for u in (.1, .37, .63, .9):
    px, py = u*W+.5*dx, top+.5*dy
    ax.annotate('', xy=(px, py+.05), xytext=(px, py+2.0), arrowprops=dict(arrowstyle='-|>', lw=1.1, mutation_scale=9), zorder=5)
ax.plot([.1*W+.5*dx, .9*W+.5*dx], [top+.5*dy+2.0]*2, 'k', lw=1.1, zorder=5)
ax.text(.5*W+.5*dx, top+.5*dy+2.15, 'fill load $Q(t)$, the same at every depth', ha='center', va='bottom', fontsize=8)
# drainage at the top
for u in (.23, .5, .77):
    px, py = u*W+.5*dx, top+.5*dy
    ax.annotate('', xy=(px, py+1.1), xytext=(px, py+.1), arrowprops=dict(arrowstyle='-|>', color='#2a6fb0', lw=1.1, mutation_scale=8), zorder=4)
# water flow inside (front face)
for yy in (top-1.0, top-4.0, top-7.8):
    ax.annotate('', xy=(.05*W, yy+.8), xytext=(.05*W, yy-.4), arrowprops=dict(arrowstyle='-|>', color='#2a6fb0', lw=1.0, mutation_scale=8), zorder=4)
# sealed base slab
t = .45
ax.add_patch(Polygon([[0, -t], [W, -t], [W, 0], [0, 0]], fc='.55', ec='k', lw=.8, hatch='////', zorder=2))
ax.add_patch(Polygon([[W, -t], [W+dx, -t+dy], [W+dx, dy], [W, 0]], fc='.45', ec='k', lw=.8, hatch='////', zorder=1))
xr = W+dx+.25
ax.text(xr, top+dy, 'drained top: $u=0$\nwater leaves here', fontsize=7.6, va='center', color='#2a6fb0')
ax.text(xr, dy-.2, 'sealed base: no flow\n(or drained: $u=0$)', fontsize=7.6, va='center')
for i, lab in ((1, 'interface: same $u$ above and\nbelow, same water flow $k\\,\\partial u/\\partial z$'),
               (2, 'interface: same rules')):
    yi = top - zb[i]
    ax.plot([W+dx, xr-.05], [yi+dy, yi+dy], 'k:', lw=.7)
    ax.text(xr, yi+dy, lab, fontsize=7.6, va='center')
# depth axis
ax.annotate('', xy=(-.45, 0), xytext=(-.45, top), arrowprops=dict(arrowstyle='-|>', lw=.8))
for i, zz in enumerate(zb):
    lab = f'$z_{i}$' if i < 3 else '$z_3=H$'
    ax.plot([-.6, -.3], [top-zz]*2, 'k', lw=.7); ax.text(-.7, top-zz, lab, ha='right', va='center', fontsize=7.6)
ax.text(-1.9, top/2, 'depth $z$', rotation=90, ha='center', va='center', fontsize=8)
ax.set_xlim(-2.4, xr+6.3); ax.set_ylim(-1.0, top+dy+3.2); ax.set_aspect('equal'); ax.axis('off')
ax.set_title('(a) The problem: a layered column under a fill', loc='left', fontsize=9.5, x=.02)

# ---------------------------------------------------------------- (b) isochrones
ax = axB
z = np.linspace(0, H, 600)
times = [0.05, 0.5, 2, 8, 25]
cmap = plt.get_cmap('viridis')
for k, tt in enumerate(times):
    ax.plot(Q*col.excess_pressure(z, tt), z, color=cmap(k/(len(times)-.5)), lw=1.5, label=f'$t={tt:g}$ yr')
for i in range(1, 3):
    ax.axhline(zb[i], color='k', lw=.6, ls='--')
for i in range(3):
    ax.axhspan(zb[i], zb[i+1], color=cols[i], alpha=.6, lw=0, zorder=0)
ax.set_ylim(H, 0); ax.set_xlim(0, Q*1.05)
ax.set_xlabel('excess pore pressure $u$ (kPa)'); ax.set_ylabel('depth $z$ (m)')
ax.legend(frameon=False, fontsize=7.2, loc='lower left')
ax.text(52, zb[1]+.35, 'curves bend at\neach interface', fontsize=7.4, va='top')
for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
ax.set_title('(b) Inside: pore pressure falls', loc='left', fontsize=9.5)

# ---------------------------------------------------------------- (c) settlement
ax = axC
tt = np.geomspace(1e-2, 200, 160)
Us = np.array([col.degree(x).value for x in tt])
ax.semilogx(tt, sinf*Us, 'k', lw=1.8)
ax.axhline(sinf, color='.5', lw=.8, ls=':')
ax.text(1.2e-2, sinf*0.985, f'$s_\\infty=Q\\sum m_{{v,i}}h_i={sinf:.0f}$ mm', fontsize=7.4, va='bottom')
t90 = col.time_to(.9)
ax.plot([t90], [.9*sinf], 'o', color='C3', ms=5)
ax.annotate(f'$t_{{90}}={t90:.1f}$ yr', xy=(t90, .9*sinf), xytext=(t90*.04, .78*sinf), fontsize=7.6, color='C3', va='center',
            arrowprops=dict(arrowstyle='->', color='C3', lw=.8))
ax.text(.04, .66, 'what the engineer needs:\n$s(t)=U_s(t)\\,s_\\infty$,\nwith $U_s$ computed to a\nstated error bound', transform=ax.transAxes, fontsize=7.8, va='top')
ax.set_ylim(sinf*1.1, 0); ax.set_xlim(1e-2, 200)
ax.set_xlabel('time $t$ (yr)'); ax.set_ylabel('settlement $s$ (mm)')
for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
ax.set_title('(c) Output: settlement', loc='left', fontsize=9.5)

fig.savefig(OUT); fig.savefig(os.environ.get('OUTPNG', str(ROOT/'figures/problem_iso.png')), dpi=110)
print(f'sinf={sinf:.1f} mm, t50={col.time_to(.5):.2f} yr, t90={t90:.2f} yr')
