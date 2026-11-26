"""Fig. 1 of the Computers and Geotechnics version, with (a) and (b) as 2.5D isometric blocks.
Section 8 schematics for the two-layer worked example.
figures/hand_schematic.pdf: (a) physical column -> (b) diffusion column -> (c) surface-echo diagram.
figures/hand_flowchart.pdf: the six hand steps and the choice between the two routes.
Equation numbers are read from paper.aux so the drawings match the compiled paper."""
import re
from pathlib import Path
import numpy as np
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon, FancyBboxPatch
ROOT = Path(__file__).resolve().parents[1]
AUX = ROOT/os.environ.get('PAPER_AUX', 'paper.aux'); SUF = os.environ.get('FIG_SUFFIX', '')
aux = AUX.read_text() if AUX.exists() else ''
def eqn(label, default='?'):
    m = re.search(r'\\newlabel\{'+re.escape(label)+r'\}\{\{([^}]+)', aux)
    return m.group(1) if m else default
EQ_ECHO, EQ_INT, EQ_TWO = eqn('eq:echo'), eqn('eq:handinterval'), eqn('eq:two')

OUTPNG = os.environ.get('OUTPNG', str(ROOT/'figures/hand_schematic_iso.png'))
plt.rcParams.update({'font.family': 'serif', 'font.size': 9, 'mathtext.fontset': 'cm'})
h = np.array([4., 6.]); cv = np.array([1., 4.]); mv = np.array([2e-3, .5e-3])
ell = h/np.sqrt(cv); e = mv*np.sqrt(cv)
r = (e[0]-e[1])/(e[0]+e[1]); tau = 2*np.sqrt(e[0]*e[1])/(e[0]+e[1])
soft, stiff = '#f3e2cf', '#dfe8f3'

# =============================================================== schematic
fig = plt.figure(figsize=(11.6, 4.6))
gs = fig.add_gridspec(1, 3, width_ratios=[1.2, 1.2, 2.35], left=.005, right=.985, top=.9, bottom=.12, wspace=.3)
axA, axB, axC = (fig.add_subplot(gs[0, k]) for k in range(3))

def boundaries(ax, x0, x1, top, base):
    ax.plot([x0, x1], [top, top], 'k', lw=1.2)
    for xx in np.linspace(x0+.08*(x1-x0), x1-.08*(x1-x0), 7):
        w = .035*(x1-x0)
        ax.add_patch(Polygon([[xx-w, top-.25], [xx+w, top-.25], [xx, top]], closed=True, fc='k'))
    ax.plot([x0, x1], [base, base], 'k', lw=2.4)
    for xx in np.linspace(x0+.03*(x1-x0), x1-.03*(x1-x0), 9):
        ax.plot([xx, xx-.06*(x1-x0)], [base, base+.35], 'k', lw=.7)

# 2.5D isometric blocks for (a) and (b): y up, depth drawn along (cos30, sin30)
import matplotlib.colors as mcolors
C30, S30 = np.cos(np.pi/6), np.sin(np.pi/6)
def shade(c, f):
    rgb = np.array(mcolors.to_rgb(c)); return tuple(np.clip(rgb*f, 0, 1))
def prism(ax, x0, ytop, w, hh, d, col, top=False):
    dx, dy = d*C30, d*S30
    ax.add_patch(Polygon([[x0, ytop-hh], [x0+w, ytop-hh], [x0+w, ytop], [x0, ytop]], fc=col, ec='k', lw=.8, zorder=2))
    ax.add_patch(Polygon([[x0+w, ytop-hh], [x0+w+dx, ytop-hh+dy], [x0+w+dx, ytop+dy], [x0+w, ytop]], fc=shade(col, .82), ec='k', lw=.8, zorder=2))
    if top:
        ax.add_patch(Polygon([[x0, ytop], [x0+w, ytop], [x0+w+dx, ytop+dy], [x0+dx, ytop+dy]], fc=shade(col, 1.04), ec='k', lw=.8, zorder=2))
def iso_bc(ax, x0, ytop, ybase, w, d, load=None):
    dx, dy = d*C30, d*S30
    # drained top: water leaves upward through the surface
    for u in ((.35, .65) if load else (.2, .5, .8)):
        px, py = x0+u*w+.5*dx, ytop+.5*dy
        ax.annotate('', xy=(px, py+1.0), xytext=(px, py+.1), arrowprops=dict(arrowstyle='-|>', color='#2a6fb0', lw=1.0, mutation_scale=7), zorder=4)
    # sealed base: impermeable slab drawn as a thin hatched prism
    t = .45
    ax.add_patch(Polygon([[x0, ybase-t], [x0+w, ybase-t], [x0+w, ybase], [x0, ybase]], fc='.55', ec='k', lw=.8, hatch='////', zorder=2))
    ax.add_patch(Polygon([[x0+w, ybase-t], [x0+w+dx, ybase-t+dy], [x0+w+dx, ybase+dy], [x0+w, ybase]], fc='.45', ec='k', lw=.8, hatch='////', zorder=1))
    if load:
        for u in (.12, .5, .88):
            px, py = x0+u*w+.5*dx, ytop+.5*dy
            ax.annotate('', xy=(px, py+.05), xytext=(px, py+2.2), arrowprops=dict(arrowstyle='-|>', color='k', lw=1.1, mutation_scale=9), zorder=5)
        ax.plot([x0+.12*w+.5*dx, x0+.88*w+.5*dx], [ytop+.5*dy+2.2]*2, 'k', lw=1.1, zorder=5)
        ax.text(x0+.5*w+.5*dx, ytop+.5*dy+2.35, load, ha='center', va='bottom', fontsize=8.5, zorder=5)

# (a) physical column
ax = axA
W, D = 7.0, 3.0
tops = [10.0, 6.0]
for i, (col, name) in enumerate(((soft, 'soft clay'), (stiff, 'stiffer clay'))):
    prism(ax, 0, tops[i], W, h[i], D, col, top=(i == 0))
    ax.text(W/2, tops[i]-h[i]/2, f'{name}\n$h_{i+1}={h[i]:g}$ m\n$c_{{v,{i+1}}}={cv[i]:g}$ m$^2$/yr\n$m_{{v,{i+1}}}={mv[i]*1e3:g}\\times10^{{-3}}$ kPa$^{{-1}}$',
            ha='center', va='center', fontsize=6.8, zorder=3)
iso_bc(ax, 0, 10.0, 0.0, W, D, load='$Q=100$ kPa')
ax.text(W+D*C30+.15, 10+D*S30, 'drained', fontsize=7.5, va='center', color='#2a6fb0')
ax.text(W+D*C30+.15, D*S30-.25, 'sealed', fontsize=7.5, va='center')
ax.annotate('', xy=(-.35, 0), xytext=(-.35, 10), arrowprops=dict(arrowstyle='-|>', lw=.8))
ax.text(-.5, 5, '$z$ (m)', rotation=90, ha='right', va='center', fontsize=8)
ax.set_xlim(-1.4, W+D*C30+2.4); ax.set_ylim(-1.0, 14.6); ax.set_aspect('equal'); ax.axis('off')
ax.set_title('(a) Physical column', loc='left', fontsize=9.5)

# (b) diffusion column
ax = axB
Xt = ell.sum(); sc = 10/Xt          # draw at the same height as (a)
tb = [10.0, 10.0-ell[0]*sc]
for i, col in enumerate((soft, stiff)):
    prism(ax, 0, tb[i], W, ell[i]*sc, D, col, top=(i == 0))
    ax.text(W/2, tb[i]-ell[i]*sc/2, f'$\\ell_{i+1}=h_{i+1}/\\sqrt{{c_{{v,{i+1}}}}}={ell[i]:g}$ yr$^{{1/2}}$\n\n$e_{i+1}=m_{{v,{i+1}}}\\sqrt{{c_{{v,{i+1}}}}}$\n$={e[i]*1e3:g}\\times10^{{-3}}$',
            ha='center', va='center', fontsize=6.6, zorder=3)
iso_bc(ax, 0, 10.0, 0.0, W, D)
yi = tb[1]
ax.text(W+D*C30+.15, yi+D*S30+.15, '$r=1/3$', fontsize=8, va='bottom')
ax.text(W+D*C30+.15, yi+D*S30-.15, '$\\tau^2=8/9$', fontsize=8, va='top')
ax.text(W+D*C30+.15, 10+D*S30, '$\\times(-1)$', fontsize=7.5, va='center', color='#2a6fb0')
ax.text(W+D*C30+.15, D*S30-.25, '$\\times(+1)$', fontsize=7.5, va='center')
ax.annotate('', xy=(-.35, 0), xytext=(-.35, 10), arrowprops=dict(arrowstyle='-|>', lw=.8))
ax.text(-.5, 5, '$x$ (yr$^{1/2}$)', rotation=90, ha='right', va='center', fontsize=8)
ax.set_xlim(-1.4, W+D*C30+2.4); ax.set_ylim(-1.0, 14.6); ax.set_aspect('equal'); ax.axis('off')
ax.set_title('(b) Diffusion column', loc='left', fontsize=9.5)

# (c) echo diagram
ax = axC
X = ell.sum()
ax.axhspan(0, ell[0], color=soft, alpha=.8, lw=0); ax.axhspan(ell[0], X, color=stiff, alpha=.8, lw=0)
ax.axhline(0, color='k', lw=1.2); ax.axhline(X, color='k', lw=2.4); ax.axhline(ell[0], color='k', lw=.6, ls='--')
l1, l2 = ell
paths = [
    ('direct path', 'k', [(0, 0), (l1, l1)], None),
    (f'echo 1: $C_1=r$', 'C3', [(0, 0), (l1, l1), (2*l1, 0)], (r, 2*l1)),
    (f'echo 2: $C_2=\\tau^2$', 'C0', [(0, 0), (l1, l1), (l1+l2, l1+l2), (l1+2*l2, l1), (2*l1+2*l2, 0)], (tau**2, 2*l1+2*l2)),
    (f'echo 3: $C_3=-r^2$', 'C2', [(0, 0), (l1, l1), (2*l1, 0), (3*l1, l1), (4*l1, 0)], (-r**2, 4*l1)),
]
offs = [0, -.13, .13, .0]
for (lab, col, pts, arr), off in zip(paths, offs):
    P = np.array(pts, float); P[:, 1] = P[:, 1]+off*(P[:, 1] > 0)*(P[:, 1] < X)
    ax.plot(P[:, 0], P[:, 1], color=col, lw=2.2 if arr is None else 1.6, alpha=.9, solid_capstyle='round',
            ls='-' if arr is None else '-', label=lab)
    for (x0, y0), (x1, y1) in zip(P[:-1], P[1:]):
        ax.annotate('', xy=(x0+.55*(x1-x0), y0+.55*(y1-y0)), xytext=(x0+.45*(x1-x0), y0+.45*(y1-y0)),
                    arrowprops=dict(arrowstyle='-|>', color=col, lw=1.2, mutation_scale=10))
    if arr is not None:
        C, L = arr
        ax.plot(L, 0, 'o', color=col, ms=7, zorder=5)
        dy = {8.: -.45, 14.: -1.75, 16.: -.45}[float(L)]
        ax.text(L, dy, f'$L={L:g}$, $C={C:+.3f}$\nmatters from $t\\approx L^2/36={L*L/36:.1f}$ yr', ha='center', va='bottom', fontsize=7.5, color=col)
ax.text(l1/2+.2, l1/2-.35, 'direct path:\n$2\\sqrt{t/\\pi}$ term', fontsize=7.5, ha='left', va='bottom')
ax.text(l1+.15, l1+.1, 'interface: reflect $r$,\ntransmit $\\tau$', fontsize=7.5, va='top')
ax.text(l1+l2, X+.15, 'sealed base', fontsize=7.5, ha='center', va='top')
ax.set_xlim(-.3, 19.8); ax.set_ylim(X+.9, -3.0)
ax.set_xlabel('accumulated path length $L$ (yr$^{1/2}$)'); ax.set_ylabel('diffusion depth $x$ (yr$^{1/2}$)', labelpad=1)
ax.set_xticks([0, l1, l1+l2, 2*l1, 3*l1, 2*l1+2*l2, 4*l1]); ax.set_yticks([0, l1, X]); ax.set_yticklabels(['0 (top)', f'{l1:g}', f'{X:g}'])
for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
ax.legend(frameon=False, fontsize=7.5, loc='lower right', bbox_to_anchor=(1.0, 0.0))
ax.set_title(f'(c) Surface echoes of Eq. ({EQ_ECHO}): $U_s=\\frac{{2e_1}}{{\\sum m_vh}}\\left[\\sqrt{{t/\\pi}}+\\sum_k C_kF_t(L_k)\\right]$',
             loc='left', fontsize=9.5)
fig.savefig(ROOT/'figures/hand_schematic_iso.pdf'); fig.savefig(OUTPNG, dpi=110)

