"""Reproduce the graph-resolvent tail bound and hybrid settlement experiments.

Continuum truncation bounds are evaluated in ordinary floating point; these
are not interval-arithmetic certificates for eigenvalues or roundoff.
"""
from pathlib import Path
from collections import defaultdict
from time import perf_counter
import json
import platform
import numpy as np
import scipy
from scipy.special import erfc
from scipy.optimize import brentq, minimize_scalar
from scipy.linalg import eigh_tridiagonal
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from closed_form import SpectralReference

ROOT = Path(__file__).resolve().parents[1]


class BoundedModel:
    def __init__(self, h, d, m, modes=96, bottom='sealed'):
        if bottom not in ('sealed', 'drained'):
            raise ValueError('bottom must be sealed or drained')
        self.bottom = bottom
        self.h, self.d, self.m = [np.asarray(a, dtype=float) for a in (h, d, m)]
        self.n = len(h)
        self.ell = self.h*np.sqrt(self.m/self.d)
        self.e = np.sqrt(self.d*self.m)
        self.mass = np.dot(self.h, self.m)
        self.S = np.zeros((2*self.n, 2*self.n))
        self.S[0, 1], self.S[-1, -2] = -1., (1. if bottom == 'sealed' else -1.)
        for i in range(self.n-1):
            r = (self.e[i]-self.e[i+1])/(self.e[i]+self.e[i+1])
            tau = 2*np.sqrt(self.e[i]*self.e[i+1])/(self.e[i]+self.e[i+1])
            self.S[2*i+1, 2*i] = r
            self.S[2*i+1, 2*i+3] = tau
            self.S[2*i+2, 2*i] = tau
            self.S[2*i+2, 2*i+3] = -r
        self.lengths = np.repeat(self.ell, 2)
        self.absS = abs(self.S)
        self.theta0 = max(np.log(np.sum(self.absS, axis=0))/self.lengths)
        self.edges = [[(int(k), self.S[k,j]) for k in np.flatnonzero(self.S[:,j])] for j in range(2*self.n)]
        start = perf_counter()
        # Monotone unwrapped phase brackets the nth eigenvalue individually.
        def phase(w):
            theta = 0.
            for i in range(self.n):
                theta += w*self.ell[i]
                if i < self.n-1:
                    turns = np.floor(theta/np.pi)
                    rem = theta-turns*np.pi
                    theta = turns*np.pi+np.arctan2(self.e[i+1]/self.e[i]*np.sin(rem),np.cos(rem))
            return theta
        self.omega = []
        for j in range(modes):
            target = (j+(.5 if bottom == 'sealed' else 1.))*np.pi
            lo = self.omega[-1] if self.omega else 0.
            hi = max((target+self.n*np.pi)/sum(self.ell), lo+1/sum(self.ell))
            while phase(hi) < target:
                hi *= 2
            self.omega.append(brentq(lambda w: phase(w)-target,lo,hi,xtol=2e-13,rtol=1e-14))
        self.omega = np.asarray(self.omega)
        self.lam = self.omega**2
        weights = []
        for w in self.omega:
            value, flux = 0., 1.
            integral, norm = 0., 0.
            for h, d, m in zip(self.h,self.d,self.m):
                b = w*np.sqrt(m/d)
                angle = b*h
                co, si = np.cos(angle), np.sin(angle)
                A, B = value, flux/(d*b)
                integral += m*(A*si+B*2*np.sin(angle/2)**2)/b
                norm += m*(A*A*(h/2+np.sin(2*angle)/(4*b))+
                           B*B*(h/2-np.sin(2*angle)/(4*b))+A*B*si*si/b)
                value, flux = A*co+B*si, d*b*(-A*si+B*co)
            weights.append(integral**2/(self.mass*norm))
        self.weights = np.array(weights)
        assert np.all(self.weights >= 0) and sum(self.weights) < 1+1e-10
        self.setup_seconds = perf_counter()-start

    def spectral_interval(self, time, k):
        # lambda[k] is the first omitted eigenvalue. For k=0, Q_k=0.
        remain = max(0., 1-sum(self.weights[:k]))
        radius2 = remain*np.exp(-self.lam[k]*time)
        upper = 1-np.dot(self.weights[:k],np.exp(-self.lam[:k]*time))
        return max(0., upper-radius2), min(1., upper)

    def required_modes(self, time, tol):
        for k in range(len(self.lam)):
            lo, hi = self.spectral_interval(time,k)
            if (hi-lo)/2 <= tol:
                return k
        return None

    def reference(self, time):
        return 1-np.dot(self.weights,np.exp(-self.lam*time))

    def advance(self, wave):
        nxt = defaultdict(float)
        for (j,counts), coeff in wave.items():
            c = list(counts)
            c[j//2] += 1
            for k, a in self.edges[j]:
                nxt[(k,tuple(c))] += a*coeff
        return {k:v for k,v in nxt.items() if v != 0.}

    def wave_arrays(self, wave):
        states = np.array([k[0] for k in wave],dtype=int)
        lengths = np.array([np.dot(k[1],self.ell) for k in wave])
        coeffs = np.array(list(wave.values()))
        return states,lengths,coeffs

    def contribution(self, wave, time):
        states,L,coeffs = self.wave_arrays(wave)
        def F(y):
            return y*erfc(y/(2*np.sqrt(time)))-2*np.sqrt(time/np.pi)*np.exp(-y*y/(4*time))
        return float(np.sum(np.sqrt(self.e[0]*self.e[states//2])*coeffs*(F(L+self.ell[states//2])-F(L)))/self.mass)

    def graph_bound(self, frontier, time):
        if not frontier:
            return 0.,0.
        states,L,coeffs = self.wave_arrays(frontier)
        Lmin = min(L)
        I = np.eye(2*self.n)
        def objective(theta):
            B = self.absS*np.exp(-theta*self.lengths)[None,:]
            source = np.bincount(states,weights=abs(coeffs)*np.exp(-theta*(L-Lmin)),minlength=2*self.n)
            descendants = np.linalg.solve(I-B,source)
            terminal = np.repeat(np.sqrt(self.e[0]*self.e)*(-np.expm1(-theta*self.ell))/theta/self.mass,2)
            magnitude = np.dot(terminal,descendants)
            if magnitude <= 0 or not np.isfinite(magnitude):
                return float('inf')
            return theta*theta*time-theta*Lmin+np.log(magnitude)
        low = max(self.theta0*(1+1e-7),1e-9)
        high = max(2*low,Lmin/time+4/np.sqrt(time))
        opt = minimize_scalar(objective,bounds=(low,high),method='bounded',options={'xatol':1e-8})
        # All sampled theta values are admissible; minimization is optional.
        logbound,theta = min((objective(t),t) for t in [low,opt.x,high])
        # Floor a very small bound conservatively instead of reporting underflow zero.
        return float(np.exp(max(-690.,min(logbound,700)))),float(theta)

    def old_bound(self, order, time):
        n0 = order+1
        a = min(self.ell)**2/(4*time)
        ratio = 2*np.exp(-a*(2*n0+1))
        if ratio >= 1:
            return float('inf')
        factor = np.dot(self.m*self.h,np.sqrt(self.e[0]/self.e))/self.mass
        logbound=np.log(factor)+n0*np.log(2)-a*n0*n0-np.log1p(-ratio)
        return float('inf') if logbound>700 else float(np.exp(max(-690.,logbound)))

    def paths(self,time,tol,maxterms=20000):
        if self.bottom != 'sealed':
            raise NotImplementedError('Double drainage is implemented spectrally; its reflection solution requires two boundary sources.')
        wave = {(0,(0,)*self.n):1.}
        value, terms, order = 0.,0,-1
        start = perf_counter()
        while terms+len(wave) <= maxterms:
            order += 1
            terms += len(wave)
            value += self.contribution(wave,time)
            wave = self.advance(wave)
            bound,theta = self.graph_bound(wave,time)
            if bound <= tol:
                return dict(ok=True,value=value,bound=bound,order=order,terms=terms,
                            frontier_terms=len(wave),theta=theta,old_bound=self.old_bound(order,time),seconds=perf_counter()-start)
            if not wave:
                break
        return dict(ok=False,order=order,terms=terms,seconds=perf_counter()-start)

    def t_interval(self, target=.9, k=1):
        high = 1/self.lam[0]
        while self.spectral_interval(high,k)[0] < target:
            high *= 2
        early=0. if self.spectral_interval(0,k)[1]>=target else brentq(lambda t:self.spectral_interval(t,k)[1]-target,0,high,xtol=1e-13)
        late=brentq(lambda t:self.spectral_interval(t,k)[0]-target,0,high,xtol=1e-13)
        exact=brentq(lambda t:self.reference(t)-target,0,high,xtol=1e-13)
        return dict(lower=early,upper=late,reference=exact,modes=k,relative_width=(late-early)/exact)


def finite_volume_first(h,d,m,cells_per_layer):
    widths = np.repeat(np.asarray(h)/cells_per_layer,cells_per_layer)
    dd,mm = np.repeat(d,cells_per_layer),np.repeat(m,cells_per_layer)
    conduct = 1/(widths[:-1]/(2*dd[:-1])+widths[1:]/(2*dd[1:]))
    diag = np.zeros(len(widths))
    diag[:-1] += conduct
    diag[1:] += conduct
    diag[0] += 2*dd[0]/widths[0]
    mass = mm*widths
    return eigh_tridiagonal(diag/mass,-conduct/np.sqrt(mass[:-1]*mass[1:]),
                            select='i',select_range=(0,2),eigvals_only=True)


def plot_results(cases):
    # Bound tightening at the same truncation, across a full time range.
    model=BoundedModel([.4,.6],[1.,.2],[1.,2.])
    wave={(0,(0,0)):1.}
    order=6
    for _ in range(order+1): wave=model.advance(wave)
    ts=np.geomspace(.002,1.,60)
    graph=np.array([model.graph_bound(wave,t)[0] for t in ts])
    old=np.array([model.old_bound(order,t) for t in ts])
    plt.rcParams.update({'font.family':'serif','font.size':10})
    fig,ax=plt.subplots(1,2,figsize=(9.2,3.6),constrained_layout=True)
    ax[0].loglog(ts,old,label='Path-count bound')
    ax[0].loglog(ts,graph,label='Graph-resolvent bound')
    ax[0].set(xlabel=r'$T=c_1t/H^2$',ylabel='Settlement truncation bound',ylim=(1e-16,1e4),title='(a) Two layers, fixed order M=6')
    ax[0].legend(frameon=False,fontsize=8)
    for i,(name,case) in enumerate(cases.items()):
        obs=case['observations']
        for o in obs:
            ax[1].scatter(o['tau'],i,marker='o' if o['branch']=='path' else 's',c='tab:blue' if o['branch']=='path' else 'tab:orange',s=40)
    ax[1].set_xscale('log')
    ax[1].set_yticks(range(len(cases)),list(cases))
    ax[1].set(xlabel=r'$t/(\sum_i\ell_i)^2$',title='(b) Selected branch at tolerance $10^{-6}$')
    ax[1].scatter([],[],marker='o',c='tab:blue',label='Reflection')
    ax[1].scatter([],[],marker='s',c='tab:orange',label='Spectral')
    ax[1].set_ylim(-.3,len(cases)+.3)
    ax[1].legend(frameon=False,fontsize=8,loc='upper center',ncol=2)
    fig.savefig(ROOT/'figures/bounded_hybrid.pdf')
    plt.close(fig)


def main():
    configs = {
        'homogeneous': ([1.],[1.],[1.]),
        'two': ([.4,.6],[1.,.2],[1.,2.]),
        'four': ([.2,.3,.2,.3],[1.,.15,.6,.08],[1.,2.,.7,1.5]),
        'eight': (np.full(8,1/8),np.tile([1.,.1],4),np.tile([1.,2.],4)),
        'sixteen': (np.full(16,1/16),np.tile([1.,.01,.1,1.],4),np.tile([1.,2.,.5,1.5],4)),
    }
    tau = np.array([1e-5,1e-4,1e-3,.01,.1,1.])
    tol=1e-6
    cases={}
    for name,(h,d,m) in configs.items():
        print('Starting',name,flush=True)
        model = BoundedModel(h,d,m)
        fverrors = []
        for cells in [32,64]:
            fverrors.append(float(max(abs(finite_volume_first(h,d,m,cells)-model.lam[:3])/model.lam[:3])))
        assert fverrors[1] < fverrors[0],(name,fverrors)
        if name in ['homogeneous','two','four']:
            ref=SpectralReference(h,d,m, count=40)
            assert max(abs(ref.omega-model.omega[:40])/ref.omega) < 1e-9
            assert max(abs(ref.settle_coeff-model.weights[:40])) < 1e-10
        times=tau*sum(model.ell)**2
        observations=[]
        for t,tt in zip(times,tau):
            k=model.required_modes(t,tol)
            start=perf_counter()
            path=None
            # Prespecified policy: <=8 retained modes => spectral, otherwise paths.
            # The reflection branch is also evaluated as an ablation up to tau=.01.
            if tt <= .01:
                path=model.paths(t,tol)
            if (k is None or k>8) and path is not None and path['ok']:
                lo,hi=path['value']-path['bound'],path['value']+path['bound']
                branch='path'
            elif k is not None:
                lo,hi=model.spectral_interval(t,k)
                branch='spectral'
            else:
                raise RuntimeError('Neither branch meets tolerance')
            # The 800-mode reference below resolves early-time spectral tails.
            refval=model.reference(t)
            residual_bound=(1-sum(model.weights))*np.exp(-model.lam[-1]*t)
            old_order=0
            while model.old_bound(old_order,t)>tol:
                old_order+=1
            obs=dict(t=float(t),tau=float(tt),branch=branch,modes=k,old_required_order=old_order,
                     lower=lo,upper=hi,value=(lo+hi)/2,reference_96=refval,
                     reference_tail_upper=float(max(0,residual_bound)),path=path)
            obs['spectral_interval_width']=None if k is None else model.spectral_interval(t,k)[1]-model.spectral_interval(t,k)[0]
            observations.append(obs)
        refined = BoundedModel(h,d,m,modes=800)
        for obs in observations:
            t=obs['t']
            refval=refined.reference(t)
            rtail=max(0,1-sum(refined.weights))*np.exp(-refined.lam[-1]*t)
            assert rtail < 1e-10,(name,rtail)
            obs['reference']=refval
            obs['reference_tail_upper']=float(rtail)
            obs['error']=abs(obs['value']-refval)
            fixedwave={(0,(0,)*model.n):1.}
            fixedvalue=0.
            for _ in range(3):
                fixedvalue+=model.contribution(fixedwave,t)
                fixedwave=model.advance(fixedwave)
            obs['fixed_order_2_error']=abs(fixedvalue-refval)
            obs['covered']=bool(obs['lower']-2e-11 <= refval <= obs['upper']+2e-11)
            assert obs['covered'],(name,obs)
            assert obs['error'] < tol+2e-11
            if obs['path'] is not None and obs['path']['ok']:
                obs['path']['error']=abs(obs['path']['value']-refval)
                assert obs['path']['error'] <= obs['path']['bound']+2e-11
        ti=model.t_interval(k=1)
        assert ti['lower']-1e-10 <= ti['reference'] <= ti['upper']+1e-10
        case=dict(h=list(h),d=list(d),m=list(m),setup_seconds=model.setup_seconds,
                  fv_eigenvalue_relative_errors_32_64=fverrors,first_eigenvalues=model.lam[:3].tolist(),
                  observations=observations,t90=ti)
        cases[name]=case
        print(name,'max error',max(o['error'] for o in observations),'branches',[o['branch'] for o in observations],
              'path orders',[o['path']['order'] if o['path'] else None for o in observations],flush=True)
    plot_results(cases)
    # JSON uses null instead of nonstandard Infinity for uninformative old bounds.
    for case in cases.values():
        for obs in case['observations']:
            if obs['path'] and obs['path']['ok'] and not np.isfinite(obs['path']['old_bound']):
                obs['path']['old_bound']=None
    result=dict(tolerance=tol,policy='Use spectral if required K<=8; else attempt reflection with at most 20000 accumulated terms, then spectral fallback.',
                cases=cases,versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__))
    (ROOT/'results/bounded_hybrid.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    lines=[r'\begin{tabular}{lrrrr}',r'\toprule',r'Layers & Reflection / spectral & Max. error & Largest path $M$ & $t_{90}$ interval \\',r'\midrule']
    for case in cases.values():
        obs=case['observations']
        npth=sum(o['branch']=='path' for o in obs)
        maxorder=max((o['path']['order'] for o in obs if o['branch']=='path'),default=0)
        interval=case['t90']
        # Outward rounding preserves the displayed time bracket.
        lower=np.floor(interval['lower']*1e6)/1e6
        upper=np.ceil(interval['upper']*1e6)/1e6
        lines.append(f"{len(case['h'])} & {npth} / {len(obs)-npth} & {max(o['error'] for o in obs):.2e} & {maxorder} & [{lower:.6f}, {upper:.6f}]"+r' \\')
    lines += [r'\bottomrule',r'\end{tabular}']
    (ROOT/'results/bounded_hybrid_table.tex').write_text('\n'.join(lines)+'\n')


if __name__=='__main__':
    main()
