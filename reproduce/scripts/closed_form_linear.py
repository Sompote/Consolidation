"""Linear-only version of closed_form.py for paper1 (Appendix B).

Same explicit path series and independent spectral reference as closed_form.py,
but every check and the right-hand figure panel use the linear model
(u/Q = 1 - V, no common-factor transformation).  Writes only new files:
figures/closed_form_linear.pdf, results/closed_form_linear.json and
results/closed_form_linear_table.tex.
"""
from pathlib import Path
import json, platform
import numpy as np
import scipy
from scipy.special import erfc
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from closed_form import PathSolution, SpectralReference
from finite_difference import march

ROOT = Path(__file__).resolve().parents[1]


def main():
    configs = {
        'one': ([1.], [1.], [1.], [0.002, .02, .1, .5, 2.]),
        'two': ([.4, .6], [1., .2], [1., 2.], [.002, .02, .1, .5, 2.]),
        'four': ([.2, .3, .2, .3], [1., .15, .6, .08], [1., 2., .7, 1.5], [.002, .02, .1, .3]),
        'matched': ([.4, .6], [1., .25], [1., 4.], [.002, .02, .1, .5, 2.]),
    }
    rows = {}
    for name, (h, d, m, times) in configs.items():
        paths = PathSolution(h, d, m, max(times))
        ref = SpectralReference(h, d, m)
        refined = SpectralReference(h, d, m, count=140)
        errors, perrors, refine_errors = [], [], []
        flux_defects, boundary_defects, matched_errors = [], [], []
        for time in times:
            boundary_defects.extend([abs(paths.deficit(0, 0., time)-1),
                                     abs(paths.transformed_flux(len(h)-1, paths.ell[-1], time))])
            for i in range(len(h)):
                zz = np.linspace(0, h[i], 101)
                xx = zz/np.sqrt(paths.c[i])
                v = paths.deficit(i, xx, time)
                r = ref.deficit(i, zz, time)
                errors.append(np.max(np.abs(v-r)))
                perrors.append(np.max(np.abs(paths.pressure(i, xx, time)-(1-r))))   # linear pressure u/Q
                refine_errors.append(np.max(np.abs(r-refined.deficit(i, zz, time))))
                if i < len(h)-1:
                    flux_defects.append(abs(paths.transformed_flux(i, paths.ell[i], time)-paths.transformed_flux(i+1, 0., time)))
                if name == 'matched':
                    X, length = sum(paths.ell[:i])+xx, sum(paths.ell)
                    simple = sum((-1.)**n*(erfc((2*n*length+X)/(2*np.sqrt(time)))+
                                           erfc((2*(n+1)*length-X)/(2*np.sqrt(time)))) for n in range(50))
                    matched_errors.append(float(max(abs(v-simple))))
        us = paths.settlement(times)
        rows[name] = dict(h=h, d=d, m=m, times=times, path_order=paths.order,
                          terms=sum(len(a) for a in paths.terms), tail_bound=paths.tail(paths.order, max(times)),
                          max_deficit_error=float(max(errors)), max_linear_pressure_error=float(max(perrors)),
                          max_settlement_error=float(max(abs(us-ref.settlement(times)))),
                          max_interface_flux_defect=float(max(flux_defects, default=0)),
                          max_boundary_defect=float(max(boundary_defects)),
                          matched_reduction_error=float(max(matched_errors, default=0)),
                          spectral_100_140_max_difference=float(max(refine_errors)))
        print(name, {k: v for k, v in rows[name].items() if k not in ('h', 'd', 'm', 'times')}, flush=True)
    hom = PathSolution([1.], [1.], [1.], 2.)
    t50 = brentq(lambda t: hom.settlement([t])[0]-.5, .01, 1.)
    t90 = brentq(lambda t: hom.settlement([t])[0]-.9, .1, 2.)

    times = np.geomspace(.003, 4., 160)
    plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
    fig, ax = plt.subplots(1, 2, figsize=(9.2, 3.8), constrained_layout=True)
    fd_cells = 64
    fd_times = np.geomspace(.003, 4., 13)
    fd_curve_errors = {}
    for ratio in [.1, .3, 1., 3., 10.]:
        p = PathSolution([.5, .5], [1., ratio], [1., 1.], max(times))
        line, = ax[0].semilogx(times, p.settlement(times), label=fr'$K_2={ratio:g}$')
        fd_us, _, _ = march([.5, .5], [1., ratio], [1., 1.], fd_cells, fd_times, 4*fd_cells)
        ax[0].semilogx(fd_times, fd_us, 's', color=line.get_color(), ms=4, fillstyle='none')
        fd_curve_errors[ratio] = float(max(abs(fd_us-p.settlement(fd_times))))
    ax[0].plot([], [], 's', color='k', ms=4, fillstyle='none', label=f'Finite difference, {fd_cells} cells/layer')
    ax[0].set(xlabel=r'$T=c_1t/H^2$', ylabel=r'$U_s=s(t)/s_\infty$', ylim=(0, 1),
              title=r'(a) Lines: erfc series; squares: finite difference')
    ax[0].grid(True, alpha=.25); ax[0].legend(frameon=False, fontsize=8)
    p = PathSolution([.4, .6], [1., .2], [1., 2.], 2.)
    r = SpectralReference(p.h, p.d, p.m)
    fd_profile_errors = {}
    for time in [.02, .1, .5, 2.]:
        z, u, zr, ur = [], [], [], []
        for i in range(2):
            zz = np.linspace(0, p.h[i], 101)
            z.extend(sum(p.h[:i])+zz)
            u.extend(p.pressure(i, zz/np.sqrt(p.c[i]), time))
            coarse = zz[::10]
            zr.extend(sum(p.h[:i])+coarse)
            ur.extend(1-r.deficit(i, coarse, time))
        line, = ax[1].plot(u, z, label=fr'$T={time:g}$')
        ax[1].plot(ur, zr, 'o', color=line.get_color(), ms=3, fillstyle='none')
        _, zf, wf = march(p.h, p.d, p.m, fd_cells, [time], 4*fd_cells)
        ax[1].plot(wf[::8], zf[::8], 'x', color=line.get_color(), ms=4)
        fd_profile_errors[time] = float(np.max(np.abs(np.interp(zf, z, u)-wf)))
    ax[1].plot([], [], 'kx', ms=4, label=f'Finite difference, {fd_cells} cells/layer')
    ax[1].invert_yaxis()
    ax[1].set(xlabel=r'$u/Q$', ylabel=r'$z/H$', title=r'(b) Lines: erfc; circles: spectral; crosses: FD')
    ax[1].legend(frameon=False, fontsize=8)
    fig.savefig(ROOT/'figures/closed_form_linear.pdf')
    plt.close(fig)
    results = dict(cases=rows, homogeneous_T50=t50, homogeneous_T90=t90,
                   design_chart_finite_difference=dict(cells_per_layer=fd_cells, max_settlement_error_by_K2=fd_curve_errors),
                   profile_panel_finite_difference_max_abs=fd_profile_errors,
                   protocol='linear model; 101 points per layer; 100-mode reference, 140-mode refinement; 240 Gauss points per layer',
                   versions=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__))
    (ROOT/'results/closed_form_linear.json').write_text(json.dumps(results, indent=2)+'\n')
    lines = [r'\begin{tabular}{lrrcc}', r'\toprule',
             r'Case & $M$ & Terms & Max. $|V-V_{\rm eig}|$ & Max. $|U_s-U_{s,\rm eig}|$ \\', r'\midrule']
    for name, row in rows.items():
        lines.append(f"{name.capitalize()} & {row['path_order']} & {row['terms']} & {row['max_deficit_error']:.2e} & {row['max_settlement_error']:.2e}"+r' \\')
    lines += [r'\bottomrule', r'\end{tabular}']
    (ROOT/'results/closed_form_linear_table.tex').write_text('\n'.join(lines)+'\n')
    print('T50', t50, 'T90', t90)
    print('max flux defect', max(r['max_interface_flux_defect'] for r in rows.values()),
          'max boundary defect', max(r['max_boundary_defect'] for r in rows.values()),
          'matched', rows['matched']['matched_reduction_error'],
          'refine', max(r['spectral_100_140_max_difference'] for r in rows.values()),
          'max linear pressure', max(r['max_linear_pressure_error'] for r in rows.values()))


if __name__ == '__main__':
    main()
