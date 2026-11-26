"""Section 8 schematics for the two-layer worked example.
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

plt.rcParams.update({'font.family': 'serif', 'font.size': 9, 'mathtext.fontset': 'cm'})
h = np.array([4., 6.]); cv = np.array([1., 4.]); mv = np.array([2e-3, .5e-3])
ell = h/np.sqrt(cv); e = mv*np.sqrt(cv)
r = (e[0]-e[1])/(e[0]+e[1]); tau = 2*np.sqrt(e[0]*e[1])/(e[0]+e[1])
soft, stiff = '#f3e2cf', '#dfe8f3'

# =============================================================== schematic
fig = plt.figure(figsize=(10.0, 4.6))
gs = fig.add_gridspec(1, 3, width_ratios=[0.9, 1.0, 2.3], left=.005, right=.985, top=.9, bottom=.12, wspace=.3)
axA, axB, axC = (fig.add_subplot(gs[0, k]) for k in range(3))

def boundaries(ax, x0, x1, top, base):
    ax.plot([x0, x1], [top, top], 'k', lw=1.2)
    for xx in np.linspace(x0+.08*(x1-x0), x1-.08*(x1-x0), 7):
        w = .035*(x1-x0)
        ax.add_patch(Polygon([[xx-w, top-.25], [xx+w, top-.25], [xx, top]], closed=True, fc='k'))
    ax.plot([x0, x1], [base, base], 'k', lw=2.4)
    for xx in np.linspace(x0+.03*(x1-x0), x1-.03*(x1-x0), 9):
        ax.plot([xx, xx-.06*(x1-x0)], [base, base+.35], 'k', lw=.7)

# (a) physical column
ax = axA
zb = [0, 4, 10]
for i, (col, name) in enumerate(((soft, 'soft clay'), (stiff, 'stiffer clay'))):
    ax.add_patch(Rectangle((-.12, zb[i]), 1.24, h[i], fc=col, ec='k', lw=.8))
    ax.text(.5, zb[i]+h[i]/2, f'{name}\n$h_{i+1}={h[i]:g}$ m\n$c_{{v,{i+1}}}={cv[i]:g}$ m$^2$/yr\n$m_{{v,{i+1}}}={mv[i]*1e3:g}\\times10^{{-3}}$ kPa$^{{-1}}$',
            ha='center', va='center', fontsize=7.2)
boundaries(ax, -.12, 1.12, 0, 10)
ax.annotate('', xy=(.5, -.35), xytext=(.5, -1.6), arrowprops=dict(arrowstyle='->', lw=1.4))
ax.text(.5, -1.75, '$Q=100$ kPa', ha='center', va='bottom', fontsize=8.5)
ax.text(1.15, 0, 'drained', fontsize=7.5, va='center'); ax.text(1.15, 10, 'sealed', fontsize=7.5, va='center')
ax.text(-.18, 5, '$z$ (m)', rotation=90, ha='right', va='center', fontsize=8)
ax.set_xlim(-.35, 1.55); ax.set_ylim(11.2, -2.6); ax.axis('off')
ax.set_title('(a) Physical column', loc='left', fontsize=9.5)

# (b) diffusion column
ax = axB
xb = [0, ell[0], ell.sum()]
for i, col in enumerate((soft, stiff)):
    ax.add_patch(Rectangle((0, xb[i]), 1, ell[i], fc=col, ec='k', lw=.8))
    ax.text(.5, xb[i]+ell[i]/2, f'$\\ell_{i+1}=h_{i+1}/\\sqrt{{c_{{v,{i+1}}}}}$\n$={ell[i]:g}$ yr$^{{1/2}}$\n\n$e_{i+1}=m_{{v,{i+1}}}\\sqrt{{c_{{v,{i+1}}}}}$\n$={e[i]*1e3:g}\\times10^{{-3}}$',
            ha='center', va='center', fontsize=7.0)
boundaries(ax, 0, 1, 0, ell.sum())
ax.text(1.05, ell[0]-.15, f'$r=1/3$', fontsize=8, va='bottom')
ax.text(1.05, ell[0]+.15, f'$\\tau^2=8/9$', fontsize=8, va='top')
ax.text(1.05, 0, '$\\times(-1)$', fontsize=7.5, va='center'); ax.text(1.05, ell.sum(), '$\\times(+1)$', fontsize=7.5, va='center')
ax.text(-.07, ell.sum()/2, '$x$ (yr$^{1/2}$)', rotation=90, ha='right', va='center', fontsize=8)
ax.set_xlim(-.25, 1.75); ax.set_ylim(ell.sum()*1.12, -ell.sum()*.26); ax.axis('off')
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
ax.set_xlim(-.3, 19.3); ax.set_ylim(X+.9, -3.0)
ax.set_xlabel('accumulated path length $L$ (yr$^{1/2}$)'); ax.set_ylabel('diffusion depth $x$ (yr$^{1/2}$)')
ax.set_xticks([0, l1, l1+l2, 2*l1, 3*l1, 2*l1+2*l2, 4*l1]); ax.set_yticks([0, l1, X]); ax.set_yticklabels(['0 (top)', f'{l1:g}', f'{X:g}'])
for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
ax.legend(frameon=False, fontsize=7.5, loc='lower right', bbox_to_anchor=(1.0, 0.0))
ax.set_title(f'(c) Surface echoes of Eq. ({EQ_ECHO}): $U_s=\\frac{{2e_1}}{{\\sum m_vh}}\\left[\\sqrt{{t/\\pi}}+\\sum_k C_kF_t(L_k)\\right]$',
             loc='left', fontsize=9.5)
fig.savefig(ROOT/f'figures/hand_schematic{SUF}.pdf'); fig.savefig(ROOT/'figures/hand_schematic.png', dpi=110)

# =============================================================== flowchart (chart method, three steps)
fig, ax = plt.subplots(figsize=(9.6, 3.3)); ax.set_xlim(0, 12); ax.set_ylim(0, 3.6); ax.axis('off')
fig.subplots_adjust(left=.005, right=.995, top=.99, bottom=.01)
def box(x, y, w, hh, title, body, fc):
    ax.add_patch(FancyBboxPatch((x-w/2, y-hh/2), w, hh, boxstyle='round,pad=0.04,rounding_size=0.12', fc=fc, ec='k', lw=.9))
    ax.text(x, y+hh/2-.16, title, ha='center', va='top', fontsize=10, weight='bold')
    ax.text(x, y-.18, body, ha='center', va='center', fontsize=9.2, linespacing=1.6)
def arrow(x0, y0, x1, y1):
    ax.annotate('', xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle='-|>', lw=1.3, mutation_scale=14))
box(2.0, 2.25, 3.7, 2.3, 'Step 1  Compute',
    '$\\ell_i=h_i/\\sqrt{c_{v,i}}$,   $e_i=m_{v,i}\\sqrt{c_{v,i}}$\n'
    '$f=\\ell_1/(\\ell_1+\\ell_2)$,   $\\varepsilon=e_2/e_1$\n'
    '$s_\\infty=Q\\sum_i m_{v,i}h_i$', '#eeeeee')
box(6.0, 2.25, 3.7, 2.3, 'Step 2  Read the chart',
    'Chart 1: $T_{50}$, $T_{90}$ at $f$ and $\\varepsilon$\n'
    'Chart 2: $U_s$ at $T=t/(\\ell_1+\\ell_2)^2$\n'
    'interpolate between curves', '#fff6d5')
box(10.0, 2.25, 3.7, 2.3, 'Step 3  Convert',
    '$t_{50}=T_{50}\\,(\\ell_1+\\ell_2)^2$\n'
    '$t_{90}=T_{90}\\,(\\ell_1+\\ell_2)^2$\n'
    '$s(t)=U_s\\,s_\\infty$', '#e6f2e2')
arrow(3.88, 2.25, 4.12, 2.25); arrow(7.88, 2.25, 8.12, 2.25)
ax.text(6.0, .55, 'No iteration and no erfc: every value comes from the exact series through the charts.\n'
        f"Closed-form checks (surface echoes, first mode) are in Section {eqn('sec:echoes')} and {os.environ.get('HANDWORKED_REF', 'Appendix ' + eqn('app:handworked', 'C'))}.", ha='center', va='center', fontsize=9, color='.3', linespacing=1.5)
fig.savefig(ROOT/f'figures/hand_flowchart{SUF}.pdf'); fig.savefig(ROOT/'figures/hand_flowchart.png', dpi=110)
print('ok', EQ_ECHO, EQ_INT, EQ_TWO)
