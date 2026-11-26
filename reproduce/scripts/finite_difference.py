"""Finite-difference comparison for the error-controlled multilayer series.

A cell-centred implicit (Crank--Nicolson with Rannacher start-up) scheme
solves the same linear layered problem on the five test profiles. Its
settlement is compared with the 800-mode reference and the hybrid values
stored in results/bounded_hybrid.json. The scheme has no a priori error
bound; its accuracy is assessed only by grid refinement.
"""
from pathlib import Path
from time import perf_counter
import json
import platform
import numpy as np
import scipy
from scipy.linalg import solve_banded
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from closed_form import PathSolution

ROOT = Path(__file__).resolve().parents[1]
CONFIGS = {
    'homogeneous': ([1.],[1.],[1.]),
    'two': ([.4,.6],[1.,.2],[1.,2.]),
    'four': ([.2,.3,.2,.3],[1.,.15,.6,.08],[1.,2.,.7,1.5]),
    'eight': (np.full(8,1/8),np.tile([1.,.1],4),np.tile([1.,2.],4)),
    'sixteen': (np.full(16,1/16),np.tile([1.,.01,.1,1.],4),np.tile([1.,2.,.5,1.5],4)),
}
TAU = np.array([1e-5,1e-4,1e-3,.01,.1,1.])
CELLS = [8,16,32,64,128,256,512]
TABLE_CELLS = [8,32,128,512]


def assemble(h,d,m,cells):
    """Cell-centred discretisation; drained top, sealed base."""
    h,d,m = (np.asarray(a,dtype=float) for a in (h,d,m))
    dz = np.repeat(h/cells,cells)
    dd,mm = np.repeat(d,cells),np.repeat(m,cells)
    conduct = 1/(dz[:-1]/(2*dd[:-1])+dz[1:]/(2*dd[1:]))
    diag = np.zeros(len(dz)); diag[:-1]+=conduct; diag[1:]+=conduct
    diag[0] += 2*dd[0]/dz[0]
    mass = mm*dz
    z = np.cumsum(dz)-dz/2
    return dz,mass,diag,conduct,z


def march(h,d,m,cells,times,steps_per_decade,return_fields=False):
    """Return U_s at the requested times and the final pressure field."""
    dz,mass,diag,off,z = assemble(h,d,m,cells)
    n = len(dz)
    tmin = 1e-9*max(times)
    grid = np.geomspace(tmin,max(times),int(np.log10(max(times)/tmin)*steps_per_decade)+1)
    grid = np.unique(np.concatenate([grid,np.asarray(times)]))
    u = np.ones(n)
    total = mass.sum()
    out, fields = {}, {}
    t = 0.
    def solve(theta_dt):
        ab = np.zeros((3,n))
        ab[1] = mass+theta_dt*diag
        ab[0,1:] = -theta_dt*off
        ab[2,:-1] = -theta_dt*off
        return ab
    def apply_A(v):
        r = diag*v
        r[:-1] -= off*v[1:]
        r[1:] -= off*v[:-1]
        return r
    for k,tn in enumerate(grid):
        dt = tn-t
        if k < 2:
            # Rannacher start-up: two backward-Euler half steps damp the
            # discontinuity between the initial pressure and the drained top.
            for _ in range(2):
                u = solve_banded((1,1),solve(dt/2),mass*u)
        else:
            rhs = mass*u-(dt/2)*apply_A(u)
            u = solve_banded((1,1),solve(dt/2),rhs)
        t = tn
        if np.any(np.isclose(tn,times,rtol=0,atol=1e-15*max(times))):
            out[float(tn)] = 1-np.dot(mass,u)/total
            fields[float(tn)] = u.copy()
    us = np.array([out[float(tt)] for tt in times])
    if return_fields:
        return us,z,np.array([fields[float(tt)] for tt in times])
    return us,z,u


def main():
    hybrid = json.load(open(ROOT/'results/bounded_hybrid.json'))['cases']
    results = {}
    for name,(h,d,m) in CONFIGS.items():
        case = hybrid[name]
        ell = np.asarray(h)*np.sqrt(np.asarray(m)/np.asarray(d))
        times = TAU*ell.sum()**2
        ref = np.array([o['reference'] for o in case['observations']])
        hyb = np.array([o['value'] for o in case['observations']])
        assert np.allclose(times,[o['t'] for o in case['observations']],rtol=1e-12)
        rows = []
        for cells in CELLS:
            start = perf_counter()
            us,_,_ = march(h,d,m,cells,times,steps_per_decade=4*cells)
            seconds = perf_counter()-start
            err = np.abs(us-ref)
            rows.append(dict(cells_per_layer=cells,unknowns=cells*len(h),
                             steps_per_decade=4*cells,seconds=seconds,
                             settlement=us.tolist(),error=err.tolist(),max_error=float(err.max())))
            print(name,cells,f'max err {err.max():.3e}  {seconds:.2f}s',flush=True)
        hybrid_seconds = case['setup_seconds']+sum(o['path']['seconds'] for o in case['observations'] if o['path'] and o['branch']=='path')
        results[name] = dict(h=list(map(float,h)),d=list(map(float,d)),m=list(map(float,m)),
                             tau=TAU.tolist(),t=times.tolist(),reference=ref.tolist(),
                             hybrid_value=hyb.tolist(),hybrid_error=np.abs(hyb-ref).tolist(),
                             hybrid_seconds_setup_plus_path=hybrid_seconds,grids=rows)
    # Monotone refinement check on the finest three grids.
    for name,r in results.items():
        e = [g['max_error'] for g in r['grids']]
        assert e[-1] < e[-2] < e[-3],(name,e)
        r['observed_order_last_refinement'] = float(np.log2(e[-2]/e[-1]))

    # Pointwise pressure in the eight-layer profile at tau=1e-3.
    h,d,m = CONFIGS['eight']
    ell = np.asarray(h)*np.sqrt(np.asarray(m)/np.asarray(d))
    tp = 1e-4*ell.sum()**2
    exact = PathSolution(h,d,m,tmax=tp)
    zb = np.concatenate([[0.],np.cumsum(h)])
    zz = np.linspace(0,.3,1201)[1:-1]
    uex = np.empty_like(zz)
    for i in range(len(h)):
        sel = (zz>zb[i])&(zz<=zb[i+1])
        x = (zz[sel]-zb[i])/np.sqrt(d[i]/m[i])
        uex[sel] = 1-exact.deficit(i,x,tp)
    profiles = {}
    for cells in [8,64]:
        _,z,u = march(h,d,m,cells,[tp],steps_per_decade=4*cells)
        profiles[cells] = (z,u)
    results['pressure_profile_eight_tau_1e-4'] = dict(
        order=exact.order,z=zz.tolist(),exact=uex.tolist(),
        **{f'fd_{c}':dict(z=z.tolist(),u=u.tolist()) for c,(z,u) in profiles.items()})

    plt.rcParams.update({'font.family':'serif','font.size':10})
    fig,ax = plt.subplots(1,3,figsize=(12.5,3.6),constrained_layout=True)
    labels = {'homogeneous':'1 layer','two':'2 layers','four':'4 layers','eight':'8 layers','sixteen':'16 layers'}
    for name,r in results.items():
        if name not in labels: continue
        e = [g['max_error'] for g in r['grids']]
        ax[0].loglog(CELLS,e,'o-',label=labels[name],ms=4)
    ax[0].axhline(4.31e-7,color='k',ls='--',lw=1,label='Hybrid, max over 30 cases')
    ax[0].axhline(1e-6,color='gray',ls=':',lw=1,label=r'Requested tolerance $10^{-6}$')
    ax[0].set(xlabel='Cells per layer',ylabel=r'Max. $|U_s$ error$|$ over six times',title='(a) Finite-difference refinement')
    ax[0].legend(frameon=False,fontsize=7)
    for name,r in results.items():
        if name not in labels: continue
        fine = r['grids'][-1]
        line, = ax[1].loglog(TAU,np.maximum(fine['error'],1e-13),'o-',ms=4,label=labels[name]+' (FD, 512 cells/layer)')
        ax[1].loglog(TAU,np.maximum(r['hybrid_error'],1e-13),'x',color=line.get_color(),ms=6)
    ax[1].plot([],[],'kx',label='Hybrid (same colour)')
    ax[1].set(xlabel=r'$t/(\sum_i \ell_i)^2$',ylabel=r'$|U_s$ error$|$',title='(b) Error against 800-mode reference')
    ax[1].legend(frameon=False,fontsize=7)
    ax[2].plot(uex,zz,'k-',lw=1.2,label=f'Reflection series, order {exact.order}')
    for c,(z,u) in profiles.items():
        sel = z<.3
        ax[2].plot(u[sel],z[sel],'o' if c==8 else '-',ms=3,lw=1,label=f'FD, {c} cells/layer')
    for zi in zb[1:3]: ax[2].axhline(zi,color='gray',lw=.4)
    ax[2].set(xlabel=r'$u/Q$',ylabel=r'$z/H$',ylim=(.3,0),title=r'(c) Eight layers, $t/(\sum\ell_i)^2=10^{-4}$')
    ax[2].legend(frameon=False,fontsize=7)
    fig.savefig(ROOT/'figures/finite_difference.pdf')

    results['versions'] = dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__)
    results['scheme'] = 'Cell-centred conservative discretisation, harmonic interface conductance, Crank--Nicolson with two Rannacher backward-Euler half steps, geometric time grid with 4*cells steps per decade from 1e-9 t_max.'
    (ROOT/'results/finite_difference.json').write_text(json.dumps(results,indent=2)+'\n')

    lines = [r'\begin{tabular}{l'+'r'*len(TABLE_CELLS)+'rrr}',r'\toprule',
             r'Layers & \multicolumn{'+str(len(TABLE_CELLS))+r'}{c}{Finite difference, max.\ $U_s$ error by cells per layer} & Hybrid & FD time & Hybrid time \\',
             r'\cmidrule(lr){2-'+str(len(TABLE_CELLS)+1)+'}',
             ' & '+' & '.join(str(c) for c in TABLE_CELLS)+r' & max.\ error & 512 cells (s) & setup + paths (s) \\',r'\midrule']
    for name,r in results.items():
        if name not in labels: continue
        bycells = {g['cells_per_layer']:g for g in r['grids']}
        e = ' & '.join(f"{bycells[c]['max_error']:.1e}" for c in TABLE_CELLS)
        ratio = r['grids'][-1]['seconds']/r['hybrid_seconds_setup_plus_path']
        lines.append(f"{len(r['h'])} & {e} & {max(r['hybrid_error']):.1e} & {r['grids'][-1]['seconds']:.1f} & {r['hybrid_seconds_setup_plus_path']:.3f}"+r' \\')
    lines += [r'\bottomrule',r'\end{tabular}']
    (ROOT/'results/finite_difference_table.tex').write_text('\n'.join(lines)+'\n')
    for name,r in results.items():
        if name in labels:
            print(name,'order',r['observed_order_last_refinement'],'fd128 s',r['grids'][-1]['seconds'],'hybrid s',r['hybrid_seconds_setup_plus_path'])


if __name__=='__main__': main()
