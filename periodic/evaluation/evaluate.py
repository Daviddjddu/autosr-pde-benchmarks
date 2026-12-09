"""Offline final-candidate evaluation. Never upload this reference-containing file to AutoSR."""
from pathlib import Path
import argparse
import csv
import hashlib
import importlib.metadata
import json
from functools import lru_cache
import numpy as np
from scipy.linalg import eigh
from scipy.special import i0
import sympy as sp

ROOT = Path(__file__).resolve().parent
CASES = ROOT.parent / 'inputs'


def get_case(case_id):
    cases = json.loads((CASES/'manifest.json').read_text())
    return next(c for c in cases if c['id'] == case_id)


def rms(a):
    return float(np.sqrt(np.mean(np.square(a))))


def potential(case, x):
    d, kind = case['d'], case['kind']
    if kind == 'FP':
        c = np.asarray(case['params'])
        a = np.cos(x) @ c
        ga = -np.sin(x)*c
        v = np.sin(a)
        gv = np.cos(a)[:, None]*ga
        lv = -np.sin(a)*np.sum(ga**2, axis=1)-np.cos(a)*a
        return v, gv, lv
    if kind == 'nonlinear':
        c = float(case['params'])
        C = np.cos(x).mean(axis=1)
        Q = (np.sin(x)**2).sum(axis=1)/d**2
        return -np.exp(2*C)/c**2+Q-C-3, None, None
    harmonic = 1 if kind == 'linear' else 2
    return np.cos(harmonic*x) @ np.asarray(case['params']), None, None


def residual(case, x, y, grad, lap, eigenvalue):
    v, gv, lv = potential(case, x)
    if case['kind'] == 'FP':
        return -lap-np.sum(gv*grad, axis=1)-lv*y-eigenvalue*y
    return -lap+v*y+(y**3 if case['kind']=='nonlinear' else 0)-eigenvalue*y


def basis(x, n):
    m = np.arange(1, n+1)
    t = x[:, None]*m
    co, si = np.sqrt(2)*np.cos(t), np.sqrt(2)*np.sin(t)
    return (np.column_stack((np.ones(len(x)), co, si)),
            np.column_stack((np.zeros(len(x)), -si*m, co*m)),
            np.column_stack((np.zeros(len(x)), -co*m*m, -si*m*m)))


@lru_cache(None)
def spectrum(coefficient, harmonic, n):
    # Real orthonormal Fourier basis under uniform probability measure on the circle.
    grid = np.arange(8*n+8)*(2*np.pi/(8*n+8))
    b = basis(grid, n)[0]
    matrix = b.T @ ((coefficient*np.cos(harmonic*grid))[:, None]*b)/len(grid)
    matrix += np.diag(np.r_[0, np.arange(1,n+1)**2, np.arange(1,n+1)**2])
    ev, vec = eigh(matrix)
    for j in range(len(ev)):
        values = b @ vec[:,j]
        sign = np.sign(values.mean()) if j==0 else np.sign(values[np.argmax(np.abs(values))])
        vec[:,j] *= sign if sign else 1
    return ev, vec


class Reference:
    def __init__(self, case):
        self.case = case
        self.meta = {'kind':case['kind'], 'reference_precision':'float64'}
        self.ground = None
        d, kind = case['d'], case['kind']
        if kind == 'FP':
            self.eigenvalue = 0.
            self.meta['normalization'] = 'Reference exp(-V) is normalized on each validation cloud, as paper Eq.(22).'
        elif kind == 'nonlinear':
            self.eigenvalue = -3.
            self.meta['c_vs_exact_normalization'] = float(case['params'])-float(i0(2/d)**(d/2))
            self.meta['continuum_mean_square'] = float((i0(2/d)**(d/2)/float(case['params']))**2)
            self.meta['reference_caveat'] = 'Author-code reference at lambda=-3; truncated c means mean square is only approximately 1. Errors below this normalization defect do not certify accuracy against the exactly normalized nonlinear eigenpair.'
        else:
            self.harmonic = 1 if kind == 'linear' else 2
            self.n = 32
            low = [spectrum(float(a),self.harmonic,20) for a in case['params']]
            high = [spectrum(float(a),self.harmonic,self.n) for a in case['params']]
            ground_ev = sum(e[0][0] for e in high)
            gaps = np.array([e[0][1]-e[0][0] for e in high])
            self.orders = np.zeros(d, dtype=int)
            if case['rank']==2:
                if d>1 and np.sort(gaps)[1]-np.min(gaps)<1e-8:
                    raise ValueError('Degenerate second eigenspace: implement subspace comparison before evaluation.')
                j = int(np.argmin(gaps))
                if high[j][0][2]-high[j][0][1]<1e-8:
                    raise ValueError('Degenerate local excited mode: subspace comparison required.')
                self.orders[j] = 1
            self.vectors = [e[1][:,j] for e,j in zip(high,self.orders)]
            self.ground_vectors = [e[1][:,0] for e in high]
            self.eigenvalue = float(sum(e[0][j] for e,j in zip(high,self.orders)))
            eigen_diff = max(float(np.max(abs(lo[0][:3]-hi[0][:3]))) for lo,hi in zip(low,high))
            grid = np.arange(2048)*2*np.pi/2048
            value_diff, grad_diff = 0.,0.
            for lo,hi,j in zip(low,high,self.orders):
                bl,dl,_ = basis(grid,20); bh,dh,_ = basis(grid,self.n)
                vl=bl@lo[1][:,j];vh=bh@hi[1][:,j]
                sign=1 if np.dot(vl,vh)>=0 else -1
                value_diff=max(value_diff,rms(sign*vl-vh))
                grad_diff=max(grad_diff,rms(sign*(dl@lo[1][:,j])-dh@hi[1][:,j]))
            if max(eigen_diff,value_diff,grad_diff)>1e-8:
                raise ValueError('Fourier reference failed cutoff convergence; increase cutoffs.')
            self.meta.update(fourier_cutoffs=[20,32],eigenvalue_convergence_max=eigen_diff,
                             factor_value_convergence_max=value_diff,factor_gradient_convergence_max=grad_diff,
                             ground_eigenvalue=float(ground_ev),second_eigenvalue=float(ground_ev+gaps.min()),
                             excited_coordinate=(int(np.argmax(self.orders))+1 if case['rank']==2 else None))
        self.meta['eigenvalue'] = self.eigenvalue

    def spectral_values(self,x,vectors):
        values=[]; gradients=[]; laps=[]
        for j,v in enumerate(vectors):
            b,db,ddb=basis(x[:,j],self.n)
            values.append(b@v);gradients.append(db@v);laps.append(ddb@v)
        values=np.array(values).T
        y=np.prod(values,axis=1)
        g=np.zeros_like(x);lap=np.zeros(len(x))
        for j in range(x.shape[1]):
            # No division by a factor: valid at excited-state nodal zeros.
            others=np.prod(np.delete(values,j,axis=1),axis=1)
            g[:,j]=gradients[j]*others
            lap+=laps[j]*others
        return y,g,lap

    def __call__(self,x):
        kind=self.case['kind'];d=self.case['d']
        if kind=='FP':
            v,gv,lv=potential(self.case,x)
            y=np.exp(-v);g=-y[:,None]*gv;lap=y*(np.sum(gv**2,axis=1)-lv)
            return y,g,lap
        if kind=='nonlinear':
            y=np.exp(np.cos(x).mean(axis=1))/float(self.case['params'])
            g=-y[:,None]*np.sin(x)/d
            lap=y*((np.sin(x)**2).sum(axis=1)/d**2-np.cos(x).mean(axis=1))
            return y,g,lap
        return self.spectral_values(x,self.vectors)

    def ground_values(self,x):
        return self.spectral_values(x,self.ground_vectors)[0]


class Candidate:
    """JSON expressions are trusted local mathematical input, not a sandboxed parser."""
    def __init__(self,path,case):
        self.path=Path(path); self.data=json.loads(self.path.read_text())
        if self.data['case_id']!=case['id']:raise ValueError('Candidate case_id does not match requested problem.')
        self.dim=case['d'];self.variables=sp.symbols(f'x0:{self.dim}',real=True)
        names={str(x):x for x in self.variables}
        names.update(pi=sp.pi,E=sp.E)
        params={sp.Symbol(k):sp.sympify(str(v),locals=names) for k,v in self.data.get('parameters',{}).items()}
        expr=sp.sympify(self.data['expression'],locals=names).subs(params)
        if expr.free_symbols-set(self.variables):raise ValueError(f'Unresolved symbols: {expr.free_symbols-set(self.variables)}')
        ev=sp.sympify(str(self.data['eigenvalue']),locals=names).subs(params)
        self.eigenvalue=float(ev)
        if not np.isfinite(self.eigenvalue):raise ValueError('Nonfinite eigenvalue')
        derivatives=[sp.diff(expr,x) for x in self.variables]
        lap=sum(sp.diff(expr,x,2) for x in self.variables)
        self.fun=sp.lambdify(self.variables,[expr,*derivatives,lap],modules=['scipy','numpy'],cse=False)
        self.gfun=None
        if 'scaled_gradient' in self.data:
            if len(self.data['scaled_gradient'])!=self.dim:raise ValueError('scaled_gradient length mismatch')
            g=[sp.sympify(e,locals=names).subs(params) for e in self.data['scaled_gradient']]
            if set().union(*(e.free_symbols for e in g))-set(self.variables):raise ValueError('Unresolved gradient symbols')
            self.gfun=sp.lambdify(self.variables,g,modules=['scipy','numpy'],cse=False)
        self.meta={'file':str(self.path.resolve()),'sha256':hashlib.sha256(self.path.read_bytes()).hexdigest(),
                   'expression':str(expr),'eigenvalue':self.eigenvalue,'normalization':'as submitted; no fitted rescaling',
                   'gradient_source':'analytic derivative; optional independent G reported separately',
                   'derivatives':'SymPy analytic differentiation and SciPy/NumPy evaluation'}

    def arrays(self,results,n):
        out=[]
        for result in results:
            v=np.asarray(result)
            if np.iscomplexobj(v):raise ValueError('Complex output for real eigenfunction')
            v=np.broadcast_to(v,(n,)).astype(float)
            if not np.isfinite(v).all():raise ValueError('Undefined/nonfinite candidate or derivatives')
            out.append(v)
        return out

    def __call__(self,x):
        a=self.arrays(self.fun(*x.T),len(x))
        return a[0],np.array(a[1:-1]).T,a[-1]

    def independent_gradient(self,x):
        return np.array(self.arrays(self.gfun(*x.T),len(x))).T if self.gfun else None


def evaluate_batched(fn,x):
    outputs=[fn(x[j:j+4096]) for j in range(0,len(x),4096)]
    return tuple(np.concatenate([a[k] for a in outputs]) for k in range(3))


def metric_values(y,g,r,rg):
    denom=rms(r)
    if denom==0:raise ValueError('Zero reference')
    rn=r/denom
    sign=1 if np.dot(y,rn)>=0 else -1
    a,b=rms(g),rms(rg)
    return {'eigenfunction_rms':rms(y-rn),
            'eigenfunction_sample_max':float(np.max(abs(y-rn))),
            'eigenfunction_rms_sign_aligned':rms(sign*y-rn),
            'eigenfunction_sample_max_sign_aligned':float(np.max(abs(sign*y-rn))),
            'gradient_normalized_rms':rms(g/a-rg/b) if a>0 and b>0 else None,
            'gradient_normalized_rms_sign_aligned':rms(sign*g/a-rg/b) if a>0 and b>0 else None,
            'scaled_gradient_physical_rms':rms(sign*g-rg/denom),
            'mean_square':float(np.mean(y*y)), 'normalization_error':float(np.mean(y*y)-1),
            'sign_alignment':sign,'reference_sample_rms':denom,
            'zero_candidate':bool(not np.any(y)), 'candidate_min':float(np.min(y)),
            'candidate_max':float(np.max(y))}


def boundary_metrics(candidate,d,seed):
    rng=np.random.default_rng(seed)
    value=[];gradient=[]
    for j in range(d):
        x=rng.uniform(0,2*np.pi,(1000,d));x[:,j]=0
        yp,gp,_=candidate(x);x[:,j]=2*np.pi;ym,gm,_=candidate(x)
        value.append(yp-ym);gradient.append(gp-gm)
    v=np.concatenate(value);g=np.concatenate(gradient)
    return {'value_rms':rms(v),'value_max':float(np.max(abs(v))),
            'gradient_component_rms':rms(g),'gradient_component_max':float(np.max(abs(g))),
            'pairs_per_coordinate':1000,'seed':seed}


# Values transcribed from paper section 3; these are temporal aggregates, not final-candidate metrics.
PAPER={
'H01_fokker_planck_5d':[3.08e-3,2.91e-2,1.25e-1,4.91e-2],
'H01_fokker_planck_10d':[3.58e-3,1.62e-2,1.08e-1,4.10e-2],
'H02_linear_schrodinger_5d':[8.84e-4,7.87e-3,4.78e-2,2.30e-2],
'H02_linear_schrodinger_10d':[1.40e-3,1.19e-2,7.48e-2,3.14e-2],
'H03_nonlinear_schrodinger_5d':[1.53e-3,8.07e-3,6.58e-2,4.36e-2],
'H03_nonlinear_schrodinger_10d':[2.6e-4,4.60e-3,3.83e-2,3.55e-2],
'H04_doublewell_10d_eigen1':[2.34e-3,3.95e-3,2.37e-2,1.21e-2],
'H04_doublewell_10d_eigen2':[2.23e-3,5.65e-3,5.08e-2,1.04e-2]}


def figures(out,case,y,r,metrics,baseline):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(7,4.5))
    rn=r/rms(r);yn=metrics['sign_alignment']*y
    bins=np.histogram_bin_edges(np.r_[rn,yn],bins=80)
    ax.hist(rn,bins=bins,density=True,histtype='step',linewidth=2,label='Independent reference')
    ax.hist(yn,bins=bins,density=True,histtype='step',linewidth=1.7,label='AutoSR candidate (sign aligned)')
    ax.set(xlabel='Eigenfunction value at uniform spatial points',ylabel='Probability density',title=case['id'])
    ax.legend();fig.tight_layout()
    fig.savefig(out/'density_comparison.png',dpi=180)
    plt.close(fig)
    keys=['eigenvalue_abs_error','eigenfunction_rms_sign_aligned','eigenfunction_sample_max_sign_aligned','gradient_normalized_rms_sign_aligned']
    labels=['Eigenvalue absolute error','Eigenfunction RMS','Eigenfunction sampled max','Normalized gradient RMS']
    data=[]
    for i,(key,label) in enumerate(zip(keys,labels)):
        val=metrics[key];data.append([label,'unavailable' if val is None else f'{val:.5e}',f'{baseline[i]:.5e}' if baseline else 'not reported'])
    fig,ax=plt.subplots(figsize=(10,3));ax.axis('off')
    table=ax.table(cellText=data,colLabels=['Metric','AutoSR final candidate','Paper reported aggregate'],loc='center',cellLoc='left')
    table.auto_set_font_size(False);table.set_fontsize(10);table.scale(1,1.7)
    ax.set_title(case['id'],pad=14)
    fig.text(.05,.025,'Different aggregation: final candidate vs paper last-training-window average; sampled max is not a global bound.',fontsize=8)
    fig.tight_layout(rect=[0,.08,1,1])
    fig.savefig(out/'final_error_table.png',dpi=180)
    plt.close(fig)


def run(case_id,path,out,large_n=100000,seeds=(20261022,20261023,20261024),plots=True):
    case=get_case(case_id);candidate=Candidate(path,case);ref=Reference(case)
    out=Path(out)
    if out.exists() and any(out.iterdir()):raise ValueError('Output directory must be empty; preserve previous runs.')
    out.mkdir(parents=True,exist_ok=True)
    author_n=1024 if case['kind'] in ['FP','linear'] else 512 if case['d']==1 else 2048
    rows=[];plot_values=None
    for profile,n,seed in [('author_count',author_n,seeds[0])]+[('large_sample',large_n,s) for s in seeds]:
        x=np.random.default_rng(seed).uniform(0,2*np.pi,(n,case['d']))
        y,g,lap=evaluate_batched(candidate,x);r,rg,rl=evaluate_batched(ref,x)
        m=metric_values(y,np.sqrt(2)*g,r,np.sqrt(2)*rg)
        if case['kind'] not in ('FP', 'nonlinear'):
            # These references already have unit continuum mean square.
            # Keep separate from Eq.(22)'s finite-cloud reference normalization.
            m['continuum_reference_relative_l2']=rms(y-r)/rms(r)
            m['continuum_reference_relative_l2_sign_aligned']=rms(m['sign_alignment']*y-r)/rms(r)
            m['continuum_reference_sample_max']=float(np.max(abs(y-r)))
        if case['kind'] == 'nonlinear':
            m['author_reference_relative_l2'] = rms(y-r)/rms(r)
            m['author_reference_relative_l2_sign_aligned'] = rms(m['sign_alignment']*y-r)/rms(r)
        rr=residual(case,x,y,g,lap,candidate.eigenvalue)
        m.update(profile=profile,N=n,seed=seed,
                 eigenvalue_signed_error=candidate.eigenvalue-ref.eigenvalue,
                 eigenvalue_abs_error=abs(candidate.eigenvalue-ref.eigenvalue),
                 eigenvalue_relative_error=abs(candidate.eigenvalue-ref.eigenvalue)/abs(ref.eigenvalue) if ref.eigenvalue else None,
                 pde_residual_rms=rms(rr),pde_residual_max=float(np.max(abs(rr))),
                 reference_pde_residual_rms=rms(residual(case,x,r,rg,rl,ref.eigenvalue)),
                 sample_sha256=hashlib.sha256(x.tobytes()).hexdigest())
        if case['rank']==2:
            ground=np.concatenate([ref.ground_values(x[j:j+4096]) for j in range(0,n,4096)])
            m['ground_overlap_correlation']=float(np.mean(y*ground)/(rms(y)*rms(ground))) if rms(y)>0 else None
            m['distance_to_ground_eigenvalue']=abs(candidate.eigenvalue-ref.meta['ground_eigenvalue'])
        if candidate.gfun:
            gg=np.concatenate([candidate.independent_gradient(x[j:j+4096]) for j in range(0,n,4096)])
            extra=metric_values(y,gg,r,np.sqrt(2)*rg)
            m['independent_G_normalized_error']=extra['gradient_normalized_rms_sign_aligned']
            m['independent_G_derivative_consistency_rms']=rms(gg-np.sqrt(2)*g)
        rows.append(m)
        if profile=='large_sample' and plot_values is None:plot_values=(y,r,m)
    report={'case':case,'candidate':candidate.meta,'reference':ref.meta,
            'periodicity':boundary_metrics(candidate,case['d'],20261025),'evaluations':rows,
            'paper_reported':[float(v) for v in PAPER[case_id]] if case_id in PAPER else None,
            'environment':{k:importlib.metadata.version(k) for k in ['numpy','scipy','sympy','matplotlib']},
            'protocol':{'version':1,'author_commit':'fb83a1730802dcb47e6e03ae24dfb39637e1cb2a',
                        'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                        'manifest_sha256':hashlib.sha256((CASES/'manifest.json').read_bytes()).hexdigest(),
                        'limits':['No training curve or training loss.', 'No candidate amplitude rescaling or refitting.',
                                  'Raw and global-sign-aligned errors both reported.',
                                  'Candidate derivatives replace the paper independent gradient network unless G supplied.',
                                  'Paper validation count matched but author random seed unavailable.',
                                  'Large-sample metrics are additional; paper results are last-window averages.',
                                  'References are analytical or cutoff-checked Fourier approximations; roundoff limits accuracy claims.',
                                  'Distribution match alone does not establish pointwise accuracy or correct eigenmode.']}}
    (out/'metrics.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    keys=sorted(set().union(*(set(m) for m in rows)))
    with (out/'metrics.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
    if plots:figures(out,case,*plot_values,PAPER.get(case_id))
    (out/'NOTES.txt').write_text('Independent evaluation of the final candidate. metrics.json records all parameters, sources, sampling fingerprints, and limitations.\nThe error-table figure uses the first large sample; the CSV also lists the author validation point count and the three large samples.\nPublished values are averages over the end of training, whereas the AutoSR values come from the final candidate; the two are not the same statistical procedure.\nCandidate amplitudes were not rescaled; errors before and after sign alignment are both kept. Check normalization, periodicity, and mode together; the density plot alone is not sufficient.\n')
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--case',required=True);p.add_argument('--candidate',required=True,type=Path);p.add_argument('--out',required=True,type=Path)
    args=p.parse_args()
    run(args.case,args.candidate,args.out)
    print(f'Final-result evaluation saved to {args.out}')
