"""Independent audit of one selected candidate ID per project.

The source projects were configured for three rounds and three concurrent
workers. Candidate IDs are allocation order, not a quality ranking. This
script checks IDs 0003 (0006 for H02 10D) as a subset; it does not rank or
select final solutions. It does not use reviewer scores or run candidate code.
"""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import sys

import numpy as np
from scipy.special import iv, j0, mathieu_a, mathieu_b, mathieu_cem, mathieu_sem

from evaluate import Reference, PAPER, get_case, metric_values, potential, residual, rms


ROOT = Path(__file__).resolve().parents[1]
SOLUTION = ROOT / 'candidates'
SOURCES = {
    'H01_fokker_planck_5d': ('H01_fokker_planck_5d', '0003', 'fp', 0.6737463017971443),
    'H01_fokker_planck_10d': ('H01_fokker_planck_10d', '0003', 'fp', 0.775469093562212),
    'H02_linear_schrodinger_5d': ('H02_linear_schrodinger_5d', '0003', 'mathieu', None),
    'H02_linear_schrodinger_10d': ('H02_linear_schrodinger_10d', '0006', 'mathieu', None),
    'H03_nonlinear_schrodinger_5d': ('H03_nonlinear_schrodinger_5d_26', '0003', 'nonlinear', None),
    'H03_nonlinear_schrodinger_10d': ('H03_nonlinear_schrodinger_10d', '0003', 'nonlinear', None),
    'H04_doublewell_10d_eigen1': ('H04_doublewell_10d_eigen1', '0003', 'mathieu', None),
    'H04_doublewell_10d_eigen2': ('H04_doublewell_10d_eigen2', '0003', 'mathieu', None),
    'H04_doublewell_1d_eigen1': ('H04_doublewell_1d_eigen1', '0003', 'fourier', None),
    'H04_doublewell_1d_eigen2': ('H04_doublewell_1d_eigen2', '0003', 'sine_fourier', None),
}
FOURIER = np.array([0.851857533000177, -0.733646401254444,
                    0.101958446334001, -0.006697464239113,
                    0.000253104783903])
SINE_FOURIER = 1.37776890591099 * np.array([
    1., -0.230532602312321, 0.0213822104406381,
    -0.00104812497451265, 0.0000315410224402997,
])


def fp_normalizer(coefficients):
    """E(exp(-2 sin(S))) via its Fourier series and E(exp(inS))=prod J0(nc)."""
    c = np.asarray(coefficients)
    z = iv(0, 2.)
    for n in range(1, 30):
        z += 2 * np.cos(n*np.pi/2) * iv(n, 2.) * np.prod(j0(n*c))
    return float(z**-0.5)


class ExportedCandidate:
    def __init__(self, case):
        self.case = case
        folder, round_id, kind, constant = SOURCES[case['id']]
        self.source = SOLUTION / folder / round_id / 'ansatz.md'
        self.problem = SOLUTION / folder / 'problem.md'
        self.kind = kind
        self.constant = constant
        self.round_id = round_id
        self.source_sha256 = hashlib.sha256(self.source.read_bytes()).hexdigest()
        rounds = sorted(p.name for p in self.source.parents[1].iterdir()
                        if p.is_dir() and (p/'ansatz.md').is_file())
        if len(rounds) != 3 or round_id not in rounds:
            raise ValueError(f'Expected one of three exported candidates for {self.source}: {rounds}')
        expected = (ROOT/'inputs'/case['id']/'problem.txt').read_text().strip()
        if self.problem.read_text().strip() != expected:
            raise ValueError(f'Exported problem differs from current input: {self.problem}')
        if kind == 'mathieu':
            self.factors = []
            for j, a in enumerate(case['params']):
                linear = case['kind'] == 'linear'
                q, scale = (2*a, .5) if linear else (a/2, 1.)
                odd = case['rank'] == 2 and j == 0
                fn = mathieu_sem if odd else mathieu_cem
                order = 1 if odd else 0
                eigen = (mathieu_b(1,q) if odd else mathieu_a(0,q))*scale**2
                grid = np.arange(8192)*2*np.pi/8192
                norm = rms(fn(order,q,grid*scale*180/np.pi)[0])
                self.factors.append((fn, order, q, scale, norm, eigen, a))
            self.eigenvalue = float(sum(f[5] for f in self.factors))
        elif kind == 'fourier':
            self.eigenvalue = -2.15307834007935
        elif kind == 'sine_fourier':
            self.eigenvalue = -2.07633150578080
        elif kind == 'nonlinear':
            self.eigenvalue = -3.
            self.constant = float(case['params'])
        else:
            self.eigenvalue = 0.

    def __call__(self, x):
        d = self.case['d']
        if self.kind == 'fp':
            v, gv, lv = potential(self.case,x)
            y = self.constant*np.exp(-v)
            return y, -y[:,None]*gv, y*(np.sum(gv*gv,axis=1)-lv)
        if self.kind == 'nonlinear':
            y = np.exp(np.mean(np.cos(x),axis=1))/self.constant
            g = -y[:,None]*np.sin(x)/d
            lap = y*(np.sum(np.sin(x)**2,axis=1)/d**2-np.mean(np.cos(x),axis=1))
            return y,g,lap
        if self.kind == 'fourier':
            m=np.arange(len(FOURIER))
            angle=2*m[:,None]*x[:,0]
            y=FOURIER@np.cos(angle)
            g=(-(FOURIER*2*m)@np.sin(angle))[:,None]
            lap=-(FOURIER*(2*m)**2)@np.cos(angle)
            return y,g,lap
        if self.kind == 'sine_fourier':
            m=np.arange(len(SINE_FOURIER))*2+1
            angle=m[:,None]*x[:,0]
            y=SINE_FOURIER@np.sin(angle)
            g=((SINE_FOURIER*m)@np.cos(angle))[:,None]
            lap=-(SINE_FOURIER*m*m)@np.sin(angle)
            return y,g,lap
        values=[];derivatives=[];seconds=[]
        for j,(fn,order,q,scale,norm,eigen,a) in enumerate(self.factors):
            v,dv=fn(order,q,x[:,j]*scale*180/np.pi)
            v=v/norm;dv=scale*dv/norm
            values.append(v);derivatives.append(dv)
            harmonic=1 if self.case['kind']=='linear' else 2
            seconds.append((a*np.cos(harmonic*x[:,j])-eigen)*v)
        vals=np.array(values).T
        y=np.prod(vals,axis=1)
        g=np.zeros_like(x);lap=np.zeros(len(x))
        for j in range(d):
            others=np.prod(np.delete(vals,j,axis=1),axis=1)
            g[:,j]=derivatives[j]*others
            lap+=seconds[j]*others
        return y,g,lap


def evaluate_batched(fn,x):
    chunks=[fn(x[i:i+4096]) for i in range(0,len(x),4096)]
    return tuple(np.concatenate([part[j] for part in chunks]) for j in range(3))


def evaluate_one(case_id,out,n=100000,seeds=(20261026,20261027,20261028)):
    case=get_case(case_id); candidate=ExportedCandidate(case); reference=Reference(case)
    author_n=1024 if case['kind'] in ('FP','linear') else 512 if case['d']==1 else 2048
    profiles=[('paper_count',author_n,seeds[0])]+[('large_sample',n,s) for s in seeds]
    rows=[];plot=None
    for profile,size,seed in profiles:
        x=np.random.default_rng(seed).uniform(0,2*np.pi,(size,case['d']))
        y,g,lap=evaluate_batched(candidate,x)
        ref,refg,reflap=evaluate_batched(reference,x)
        m=metric_values(y,np.sqrt(2)*g,ref,np.sqrt(2)*refg)
        sign=m['sign_alignment']
        if case['kind']=='FP':
            continuum_ref=fp_normalizer(case['params'])*ref
            reference_type='continuum-normalized analytic'
        elif case['kind']=='nonlinear':
            continuum_ref=ref
            reference_type='author-code analytic (rounded c; slight normalization defect)'
        else:
            continuum_ref=ref
            reference_type='converged Fourier spectral'
        rr=residual(case,x,y,g,lap,candidate.eigenvalue)
        m.update(case_id=case_id,source_round=candidate.round_id,profile=profile,N=size,seed=seed,
                 source_sha256=candidate.source_sha256,
                 reference_type=reference_type,
                 eigenvalue_candidate=candidate.eigenvalue,
                 eigenvalue_reference=reference.eigenvalue,
                 eigenvalue_abs_error=abs(candidate.eigenvalue-reference.eigenvalue),
                 direct_reference_rms=rms(sign*y-continuum_ref),
                 direct_reference_max=float(np.max(abs(sign*y-continuum_ref))),
                 residual_rms=rms(rr),residual_sample_max=float(np.max(abs(rr))),
                 reference_residual_rms=rms(residual(case,x,ref,refg,reflap,reference.eigenvalue)))
        if case['kind']=='nonlinear':
            from scipy.special import i0
            exact_c=i0(2/case['d'])**(case['d']/2)
            m['analytic_mean_square']=(exact_c/candidate.constant)**2
        rows.append(m)
        if profile=='large_sample' and plot is None: plot=(y,continuum_ref,sign)
    if out is not None:
        out.mkdir(parents=True,exist_ok=True)
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        y,ref,sign=plot
        fig,ax=plt.subplots(figsize=(6,4))
        bins=np.histogram_bin_edges(np.r_[ref,sign*y],bins=70)
        ax.hist(ref,bins=bins,density=True,histtype='step',linewidth=2,label='Independent reference')
        ax.hist(sign*y,bins=bins,density=True,histtype='step',linewidth=1.6,label='Exported candidate')
        ax.set(xlabel='Eigenfunction value at uniform spatial points',ylabel='Density',title=case_id)
        ax.legend();fig.tight_layout();fig.savefig(out/f'{case_id}_density.png',dpi=160);plt.close(fig)
    return rows


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--large-n',type=int,default=100000)
    args=ap.parse_args()
    if args.out.exists() and any(args.out.iterdir()):
        raise ValueError('Output directory must be empty to preserve older evaluations.')
    args.out.mkdir(parents=True,exist_ok=True)
    rows=[]
    for cid in SOURCES:
        case_rows=evaluate_one(cid,args.out,args.large_n)
        rows.extend(case_rows)
        print(cid,'direct RMS',f"{case_rows[1]['direct_reference_rms']:.4g}",
              'residual RMS',f"{case_rows[1]['residual_rms']:.4g}",flush=True)
    fields=sorted(set().union(*(set(r) for r in rows)))
    with (args.out/'metrics.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fields);writer.writeheader();writer.writerows(rows)
    (args.out/'metrics.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
    summary=[]
    for cid in SOURCES:
        r=next(x for x in rows if x['case_id']==cid and x['profile']=='large_sample')
        b=PAPER.get(cid)
        summary.append(dict(case_id=cid,round=r['source_round'],direct_reference_rms=r['direct_reference_rms'],
                            paper_style_function_rms=r['eigenfunction_rms_sign_aligned'],
                            paper_reported_function_rms=b[1] if b else None,
                            eigenvalue_abs_error=r['eigenvalue_abs_error'],
                            paper_reported_eigenvalue_abs_error=b[0] if b else None,
                            residual_rms=r['residual_rms']))
    (args.out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print('Saved',args.out)


if __name__=='__main__':main()
