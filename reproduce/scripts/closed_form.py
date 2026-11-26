"""Explicit erfc path solution; no eigenvalue search in PathSolution.

Run: MPLCONFIGDIR=/tmp/terzaghi-mpl python3 scripts/closed_form.py
The independent spectral solution below is used only for verification.
"""
from pathlib import Path
from collections import defaultdict
import json
import platform
import numpy as np
import scipy
from scipy.special import erfc
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]


class PathSolution:
    def __init__(self, h, d, m, tmax, tol=1e-12):
        self.h, self.d, self.m = [np.asarray(a, dtype=float) for a in (h, d, m)]
        assert len(self.h) == len(self.d) == len(self.m)
        assert all(np.all(a > 0) for a in (self.h, self.d, self.m))
        assert tmax > 0 and tol > 0
        self.n = len(self.h)
        self.c = self.d / self.m
        self.ell = self.h / np.sqrt(self.c)
        self.e = np.sqrt(self.d * self.m)
        self.tmax = tmax
        # State 2*i is right-going; 2*i+1 is left-going, zero-based layers.
        self.scattering = np.zeros((2*self.n, 2*self.n))
        self.scattering[0, 1] = -1
        self.scattering[-1, -2] = 1
        for i in range(self.n-1):
            r = (self.e[i]-self.e[i+1])/(self.e[i]+self.e[i+1])
            tau = 2*np.sqrt(self.e[i]*self.e[i+1])/(self.e[i]+self.e[i+1])
            self.scattering[2*i+1, 2*i] = r
            self.scattering[2*i+1, 2*i+3] = tau
            self.scattering[2*i+2, 2*i] = tau
            self.scattering[2*i+2, 2*i+3] = -r
        self.order = 0
        while self.tail(self.order, tmax) > tol:
            self.order += 1
        # Aggregate identical terminal states and layer traversal counts.
        # No small-coefficient pruning: the analytic bound covers truncation only.
        wave = {(0, (0,)*self.n): 1.0}
        terms = [[] for _ in range(2*self.n)]
        for order in range(self.order+1):
            next_wave = defaultdict(float)
            for (j, counts), coeff in wave.items():
                if coeff == 0:
                    continue
                terms[j].append((np.dot(counts, self.ell), coeff))
                if order < self.order:
                    new_counts = list(counts)
                    new_counts[j//2] += 1
                    for k in np.flatnonzero(self.scattering[:, j]):
                        next_wave[(int(k), tuple(new_counts))] += self.scattering[k, j]*coeff
            wave = next_wave
        self.terms = [np.asarray(x).reshape(-1, 2) for x in terms]

    def tail(self, order, time):
        a = min(self.ell)**2/(4*time)
        n0 = order+1
        ratio = 2*np.exp(-a*(2*n0+1))
        if ratio >= 1:
            return float('inf')
        return float(np.sqrt(self.e[0]/min(self.e))*np.exp(n0*np.log(2)-a*n0*n0)/(1-ratio))

    def deficit(self, layer, x, time):
        """V=1-G(u)/G(Q), x in local diffusion coordinates, 0<=x<=ell."""
        if not 0 < time <= self.tmax:
            raise ValueError('time must lie in (0, tmax]')
        x = np.asarray(x)
        value = np.zeros_like(x, dtype=float)
        for direction in (0, 1):
            distance = x if direction == 0 else self.ell[layer]-x
            for length, coeff in self.terms[2*layer+direction]:
                value += coeff*erfc((length+distance)/(2*np.sqrt(time)))
        return np.sqrt(self.e[0]/self.e[layer])*value

    def pressure(self, layer, x, time, beta=0.0, load=1.0):
        remainder = 1-self.deficit(layer, x, time)
        if beta == 0:
            return load*remainder
        return np.log1p(np.expm1(beta*load)*remainder)/beta

    def transformed_flux(self, layer, x, time):
        """e_i * dV/dx; analytic derivative, for transmission checks."""
        value = 0.0
        for direction in (0, 1):
            distance = x if direction == 0 else self.ell[layer]-x
            sign = -1 if direction == 0 else 1
            for length, coeff in self.terms[2*layer+direction]:
                value += sign*coeff*np.exp(-(length+distance)**2/(4*time))/np.sqrt(np.pi*time)
        return np.sqrt(self.e[0]*self.e[layer])*value

    def settlement(self, times):
        times = np.atleast_1d(np.asarray(times, dtype=float))
        if np.any(times <= 0) or np.any(times > self.tmax):
            raise ValueError('times must lie in (0, tmax]')
        def primitive(y):
            return y*erfc(y/(2*np.sqrt(times)))-2*np.sqrt(times/np.pi)*np.exp(-y*y/(4*times))
        value = np.zeros_like(times)
        for j, terms in enumerate(self.terms):
            i = j//2
            for length, coeff in terms:
                value += np.sqrt(self.e[0]*self.e[i])*coeff*(primitive(length+self.ell[i])-primitive(length))
        return value / np.dot(self.m, self.h)


class SpectralReference:
    """Independent transfer-matrix eigenfunction benchmark, uniform initial w."""
    def __init__(self, h, d, m, count=100):
        self.h, self.d, self.m = [np.asarray(a) for a in (h, d, m)]
        ell = self.h*np.sqrt(self.m/self.d)
        def determinant(omega):
            state = np.array([0., 1.])
            for i in range(len(h)):
                state = self.transfer(omega, i, h[i]) @ state
            return state[1]
        step = np.pi/sum(ell)/40
        left, fl, roots = 1e-10, determinant(1e-10), []
        while len(roots) < count:
            right = left+step
            fr = determinant(right)
            if fl*fr < 0:
                roots.append(brentq(determinant, left, right, xtol=1e-13))
            left, fl = right, fr
        self.omega = np.array(roots)
        x, w = leggauss(240)
        integrals, norms = np.zeros(count), np.zeros(count)
        for i in range(len(h)):
            phi = self.modes(i, (x+1)*h[i]/2)
            weights = w*h[i]*m[i]/2
            integrals += weights @ phi
            norms += weights @ (phi**2)
        self.coeff = integrals/norms
        self.settle_coeff = integrals**2/norms/np.dot(self.h, self.m)

    def transfer(self, omega, i, length):
        b = omega*np.sqrt(self.m[i]/self.d[i])
        co, si = np.cos(b*length), np.sin(b*length)
        return np.array([[co, si/(self.d[i]*b)], [-self.d[i]*b*si, co]])

    def modes(self, i, local_z):
        out = np.empty((len(local_z), len(self.omega)))
        for n, omega in enumerate(self.omega):
            state = np.array([0., 1.])
            for j in range(i):
                state = self.transfer(omega, j, self.h[j]) @ state
            b = omega*np.sqrt(self.m[i]/self.d[i])
            out[:, n] = state[0]*np.cos(b*local_z)+state[1]*np.sin(b*local_z)/(self.d[i]*b)
        return out

    def deficit(self, i, local_z, time):
        return 1-self.modes(i, local_z) @ (self.coeff*np.exp(-self.omega**2*time))

    def settlement(self, times):
        return 1-self.settle_coeff @ np.exp(-self.omega[:, None]**2*np.asarray(times)[None, :])


def main():
    for folder in ('results', 'figures'):
        (ROOT/folder).mkdir(exist_ok=True)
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
        errors, perrors, interfaces, refine_errors = [], [], [], []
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
                refine_errors.append(np.max(np.abs(r-refined.deficit(i, zz, time))))
                pp = paths.pressure(i, xx, time, beta=1.5)
                pr = np.log1p(np.expm1(1.5)*(1-r))/1.5
                perrors.append(np.max(np.abs(pp-pr)))
                if i < len(h)-1:
                    interfaces.append(abs(v[-1]-paths.deficit(i+1, 0., time)))
                    flux_defects.append(abs(paths.transformed_flux(i, paths.ell[i], time)-paths.transformed_flux(i+1, 0., time)))
                if name == 'matched':
                    X, length = sum(paths.ell[:i])+xx, sum(paths.ell)
                    simple = sum((-1.)**n*(erfc((2*n*length+X)/(2*np.sqrt(time)))+
                                           erfc((2*(n+1)*length-X)/(2*np.sqrt(time)))) for n in range(50))
                    matched_errors.append(float(max(abs(v-simple))))
        us = paths.settlement(times)
        rows[name] = dict(h=h, d=d, m=m, times=times, path_order=paths.order,
                         terms=sum(len(a) for a in paths.terms), tail_bound=paths.tail(paths.order, max(times)),
                         max_deficit_error=float(max(errors)), max_pressure_error_beta_1_5=float(max(perrors)),
                         max_settlement_error=float(max(abs(us-ref.settlement(times)))),
                         max_interface_pressure_defect=float(max(interfaces, default=0)),
                         max_interface_flux_defect=float(max(flux_defects, default=0)),
                         max_boundary_defect=float(max(boundary_defects)),
                         matched_reduction_error=float(max(matched_errors, default=0)),
                         spectral_100_140_max_difference=float(max(refine_errors)), settlement=us.tolist())
        assert max(errors) < 2e-8, rows[name]
        assert max(abs(us-ref.settlement(times))) < 2e-8
        assert max(flux_defects, default=0) < 1e-10
        assert max(boundary_defects) < 1e-10
        assert max(matched_errors, default=0) < 1e-10
        print(name, rows[name], flush=True)
    # Homogeneous characteristic times, solved from the explicit path formula.
    hom = PathSolution([1.], [1.], [1.], 2.)
    t50 = brentq(lambda t: hom.settlement([t])[0]-.5, .01, 1.)
    t90 = brentq(lambda t: hom.settlement([t])[0]-.9, .1, 2.)
    # Simple design chart: equal thickness/compressibility; varying lower k.
    times = np.geomspace(.003, 4., 160)
    plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
    fig, ax = plt.subplots(1, 2, figsize=(9.2, 3.8), constrained_layout=True)
    from finite_difference import march  # circular at module level; safe here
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
    ax[0].grid(True, alpha=.25)
    ax[0].legend(frameon=False, fontsize=8)
    p = PathSolution([.4,.6], [1.,.2], [1.,2.], 2.)
    r = SpectralReference(p.h, p.d, p.m)
    for time in [.02,.1,.5,2.]:
        z, u, zr, ur = [], [], [], []
        for i in range(2):
            zz = np.linspace(0,p.h[i],101)
            z.extend(sum(p.h[:i])+zz)
            u.extend(p.pressure(i,zz/np.sqrt(p.c[i]),time,beta=1.5))
            coarse = zz[::10]
            zr.extend(sum(p.h[:i])+coarse)
            ur.extend(np.log1p(np.expm1(1.5)*(1-r.deficit(i,coarse,time)))/1.5)
        line, = ax[1].plot(u,z,label=fr'$T={time:g}$')
        ax[1].plot(ur,zr,'o',color=line.get_color(),ms=3,fillstyle='none')
        _, zf, wf = march(p.h, p.d, p.m, fd_cells, [time], 4*fd_cells)
        uf = np.log1p(np.expm1(1.5)*wf)/1.5
        ax[1].plot(uf[::8], zf[::8], 'x', color=line.get_color(), ms=4)
    ax[1].plot([], [], 'kx', ms=4, label=f'Finite difference, {fd_cells} cells/layer')
    ax[1].invert_yaxis()
    ax[1].set(xlabel=r'$u/Q$', ylabel=r'$z/H$', title=r'(b) Lines: erfc; circles: spectral; crosses: FD')
    ax[1].legend(frameon=False,fontsize=8)
    fig.savefig(ROOT/'figures/closed_form.pdf')
    plt.close(fig)
    results = dict(cases=rows, homogeneous_T50=t50, homogeneous_T90=t90,
                   design_chart_finite_difference=dict(cells_per_layer=fd_cells, times=fd_times.tolist(),
                                                       max_settlement_error_by_K2=fd_curve_errors),
                   protocol='101 points per layer, all listed times; 100-mode reference, 140-mode refinement; 240 Gauss points per layer',
                   versions=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__, matplotlib=matplotlib.__version__))
    (ROOT/'results/closed_form.json').write_text(json.dumps(results, indent=2)+'\n')
    lines = [r'\begin{tabular}{lrrcc}', r'\toprule', r'Case & $M$ & Terms & Max. $|V-V_{\rm eig}|$ & Max. $|U_s-U_{s,\rm eig}|$ \\', r'\midrule']
    for name, row in rows.items():
        lines.append(f"{name.capitalize()} & {row['path_order']} & {row['terms']} & {row['max_deficit_error']:.2e} & {row['max_settlement_error']:.2e}"+r' \\')
    lines += [r'\bottomrule', r'\end{tabular}']
    (ROOT/'results/closed_form_table.tex').write_text('\n'.join(lines)+'\n')


if __name__ == '__main__':
    main()
