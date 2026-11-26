"""Figure and table for Section 9 from results/field_cases.json and results/field_bangkok.json."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import field_cases as fc
ROOT = Path(__file__).resolve().parents[1]
R = json.load(open(ROOT/'results/field_cases.json')); BK = json.load(open(ROOT/'results/field_bangkok.json'))
plt.rcParams.update({'font.family': 'serif', 'font.size': 9.5})
DAY = 1/365.25

def panel(a, key, extra_key=None):
    c = fc.CASES[key]; col = fc.Column(c); M = fc.measured(key); r = R[key]
    tmax = M[:, 0].max()*1.05
    t, s0 = col.march(tmax)
    a.semilogx(t[1:]*DAY, s0[1:], 'C3--', lw=1.2, label=f"layered, a priori (RMSE {r['apriori_layered']['rmse_all']:.0f} mm)")
    if extra_key:
        col2 = fc.Column(fc.CASES[extra_key]); t2, s2 = col2.march(tmax)
        a.semilogx(t2[1:]*DAY, s2[1:], 'C3:', lw=1.2, label=f"layered, a priori, $c_v$ from Larsson $k$ (RMSE {R[extra_key]['apriori_layered']['rmse_all']:.0f} mm)")
    _, se = col.march(tmax, method='equiv')
    a.semilogx(t[1:]*DAY, se[1:], color='C0', ls='--', lw=1.0, label=f"transformed thickness, a priori (RMSE {r['apriori_equiv']['rmse_all']:.0f} mm)")
    f = r['fit_full_layered']; _, sf = col.march(tmax, alpha=f['alpha'], kappa=f['kappa'])
    a.semilogx(t[1:]*DAY, sf[1:], 'C3-', lw=1.7, label=f"layered, calibrated, $\\alpha$={f['alpha']:.2g}, $\\kappa$={f['kappa']:.2g} (RMSE {f['rmse_mm']:.0f} mm)")
    f = r['fit_full_equiv']; _, ef = col.march(tmax, alpha=f['alpha'], kappa=f['kappa'], method='equiv')
    a.semilogx(t[1:]*DAY, ef[1:], 'C0-', lw=1.3, label=f"transformed thickness, calibrated (RMSE {f['rmse_mm']:.0f} mm)")
    f = r['fit_10yr_layered']; _, s10 = col.march(tmax, alpha=f['alpha'], kappa=f['kappa'])
    a.semilogx(t[1:]*DAY, s10[1:], 'C2-', lw=1.1, label=f"layered, fitted to first 10 yr (forecast RMSE {f['forecast_rmse_after_10yr']:.0f} mm)")
    f = r['fit_10yr_equiv']; _, e10 = col.march(tmax, alpha=f['alpha'], kappa=f['kappa'], method='equiv')
    a.semilogx(t[1:]*DAY, e10[1:], color='C0', ls='-.', lw=1.0, label=f"transformed thickness, fitted to first 10 yr (forecast RMSE {f['forecast_rmse_after_10yr']:.0f} mm)")
    a.semilogx(M[:, 0]*DAY, M[:, 1], 'ko', ms=3.8, mfc='none', label='measured, centre line')
    a.axvline(10, color='.6', lw=.7, ls=':'); a.text(10.5, M[:, 1].max()*0.03, 'end of\n10-yr fit', fontsize=7.5, color='.4', va='top')
    a.set(xlabel='time (years)', ylabel='settlement (mm)', ylim=(max(M[:, 1].max(), s0.max())*1.12, 0), xlim=(.03, tmax*DAY*1.1))
    a.grid(True, alpha=.25); a.legend(frameon=False, fontsize=7.6, loc='lower left')

for key, extra, name in (('mellosa', 'mellosa_k', 'field_mellosa'), ('skaedeby', None, 'field_skaedeby')):
    fig, a = plt.subplots(figsize=(7.4, 4.9), constrained_layout=True)
    panel(a, key, extra); fig.savefig(ROOT/f'figures/{name}.pdf'); fig.savefig(ROOT/f'figures/{name}.png', dpi=100)

import field_bangkok as fb
T = fb.T; S4 = np.array(BK['S4']); P13 = np.array(BK['P13']); k = BK['fit_kappa_sealed']['kappa']
fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.2), constrained_layout=True)
a = ax[0]
a.plot(T, fb.settlement(1., 1., imm=False), 'C3:', lw=1.1, label='layered consolidation only, a priori')
a.plot(T, fb.settlement(1., 1.), 'C3--', lw=1.2, label=f"a priori + source immediate settlement (RMSE {BK['apriori_sealed']['rmse']:.0f} mm)")
a.plot(T, fb.settlement(1., k), 'C3-', lw=1.7, label=f"$c_v$ scaled by $\\kappa$={k:.1f} (RMSE {BK['fit_kappa_sealed']['rmse']:.0f} mm)")
a.plot(S4[:, 0], S4[:, 1], 'ko', ms=4, mfc='none', label='measured, plate S4')
a2 = a.twinx(); a2.plot(T, fb.q_of(T), color='.6', lw=.9); a2.set_ylabel('applied load (kPa)', color='.45'); a2.set_ylim(0, 160)
a.set(xlabel='time (days)', ylabel='settlement (mm)', ylim=(600, 0), title='(a) Settlement, no-drain section')
a.grid(True, alpha=.25); a.legend(frameon=False, fontsize=7.6, loc='lower left')
a = ax[1]
for tag, ls, lab in (('apriori', '--', 'model, laboratory $c_v$'), ('fitted', '-', f'model, $c_v\\times{k:.1f}$')):
    a.plot(T, fb.excess_at(7.5, BK[f'P13_{tag}']['kappa']), 'C3'+ls, lw=1.3, label=lab)
a.plot(T, fb.q_of(T), color='.6', lw=.9, label='applied load')
a.plot(P13[:, 0], P13[:, 1]-BK['u_base_P13'], 'ks', ms=4, mfc='none', label='measured, piezometer P13')
a.set(xlabel='time (days)', ylabel='excess pore pressure at 7.5 m (kPa)', title='(b) Excess pore pressure at 7.5 m', ylim=(-5, 50))
a.grid(True, alpha=.25); a.legend(frameon=False, fontsize=7.6, loc='upper left')
fig.savefig(ROOT/'figures/field_bangkok.pdf'); fig.savefig(ROOT/'figures/field_bangkok.png', dpi=100)
print('figures written')
raise SystemExit
# table
L = [r'\begin{tabular}{llrrrr}', r'\toprule',
     r'Case and model & Calibration & $\alpha$ & $\kappa$ & RMSE (mm) & Forecast RMSE (mm) \\', r'\midrule']
def row(name, cal, f, fc_=None):
    return f"{name} & {cal} & {f['alpha']:.2f} & {f['kappa']:.3g} & {f.get('rmse_mm', f.get('rmse')):.0f} & {fc_ if fc_ is not None else '--'}"+r' \\'
for key, nm in (('mellosa', 'Lilla Mellösa'), ('skaedeby', 'Skå-Edeby')):
    r = R[key]
    L.append(f"{nm}, layered & a priori & 1 & 1 & {r['apriori_layered']['rmse_all']:.0f} & --"+r' \\')
    L.append(f"{nm}, transformed thickness & a priori & 1 & 1 & {r['apriori_equiv']['rmse_all']:.0f} & --"+r' \\')
    L.append(row(f'{nm}, layered', 'whole record', r['fit_full_layered']))
    L.append(row(f'{nm}, transformed thickness', 'whole record', r['fit_full_equiv']))
    L.append(row(f'{nm}, layered', 'first 10 yr', r['fit_10yr_layered'], f"{r['fit_10yr_layered']['forecast_rmse_after_10yr']:.0f}"))
    L.append(row(f'{nm}, transformed thickness', 'first 10 yr', r['fit_10yr_equiv'], f"{r['fit_10yr_equiv']['forecast_rmse_after_10yr']:.0f}"))
    ps = r['published_single']
    L.append(f"{nm}, {ps['source']} & published & -- & -- & {ps['rmse_all']:.0f} & --"+r' \\')
    L.append(r'\midrule')
L.append(f"RTN Dockyard, layered & a priori & 1 & 1 & {BK['apriori_sealed']['rmse']:.0f} & --"+r' \\')
L.append(f"RTN Dockyard, layered & $\\kappa$ only & 1 & {BK['fit_kappa_sealed']['kappa']:.1f} & {BK['fit_kappa_sealed']['rmse']:.0f} & --"+r' \\')
L.append(f"RTN Dockyard, layered & both & {BK['fit_both_sealed']['alpha']:.2f} & {BK['fit_both_sealed']['kappa']:.0f} & {BK['fit_both_sealed']['rmse']:.0f} & --"+r' \\')
L += [r'\bottomrule', r'\end{tabular}']
(ROOT/'results/field_cases_table.tex').write_text('\n'.join(L)+'\n')
print('\n'.join(L))
