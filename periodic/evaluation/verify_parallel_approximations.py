"""Check the five approximate main ansatzes among 30 exported candidates."""
import json
from pathlib import Path

import numpy as np

from evaluate import Reference, get_case, potential, residual, rms


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'generated/alternatives'
CASES = [
    ('H04_doublewell_10d_eigen1', '0001'),
    ('H04_doublewell_1d_eigen1', '0001'),
    ('H04_doublewell_1d_eigen1', '0003'),
    ('H04_doublewell_1d_eigen2', '0001'),
    ('H04_doublewell_1d_eigen2', '0003'),
]


def _one_d(candidate, x):
    case, round_id = candidate
    t = x[:, 0]
    if case.endswith('eigen1'):
        if round_id == '0001':
            coeff = np.array([0.851857532617, -0.518766345559,
                              0.072095510340, -0.004735833364,
                              0.000179138203, -0.000004384063])
            coeff[1:] *= np.sqrt(2)
            lam = -2.153078342040913
        else:
            coeff = np.array([0.851857533000177, -0.733646401254444,
                              0.101958446334001, -0.006697464239113,
                              0.000253104783903])
            lam = -2.15307834007935
        m = 2*np.arange(len(coeff))
        y = coeff @ np.cos(m[:, None]*t)
        grad = (-(coeff*m) @ np.sin(m[:, None]*t))[:, None]
        lap = -(coeff*m*m) @ np.cos(m[:, None]*t)
    else:
        if round_id == '0001':
            coeff = np.array([1.377768905910989, -0.317620651264660,
                              0.029459744684756, -0.001444073999392,
                              0.000043456239979])
            lam = -2.076331505780802
        else:
            coeff = 1.37776890591099*np.array([
                1., -0.230532602312321, 0.0213822104406381,
                -0.00104812497451265, 0.0000315410224402997])
            lam = -2.07633150578080
        m = 2*np.arange(len(coeff))+1
        y = coeff @ np.sin(m[:, None]*t)
        grad = ((coeff*m) @ np.cos(m[:, None]*t))[:, None]
        lap = -(coeff*m*m) @ np.sin(m[:, None]*t)
    return y, grad, lap, lam


def _ten_d_exp(x):
    b = np.array([0.3628651586]+[0.04996879050]*9)
    c = np.array([0.01544732611]+[0.0003117133361]*9)
    grid = np.arange(8192)*2*np.pi/8192
    def z(bi, ci):
        return np.exp(-2*bi*np.cos(2*grid)-2*ci*np.cos(4*grid)).mean()
    norm = np.sqrt(z(b[0], c[0])*z(b[1], c[1])**9)
    y = np.exp(-np.cos(2*x)@b-np.cos(4*x)@c)/norm
    glog = 2*np.sin(2*x)*b+4*np.sin(4*x)*c
    llog = 4*np.cos(2*x)*b+16*np.cos(4*x)*c
    grad = y[:, None]*glog
    lap = y*(np.sum(glog*glog+llog, axis=1))
    return y, grad, lap, -0.310804696651655


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    results = []
    for case_id, round_id in CASES:
        case = get_case(case_id)
        source_dir = 'H04_doublewell_10d_eigen1' if case['d']==10 else case_id
        source = ROOT/'candidates'/source_dir/round_id/'ansatz.md'
        if not source.is_file():
            raise FileNotFoundError(source)
        ref = Reference(case)
        size = 100000
        x = np.random.default_rng(20261026).uniform(0, 2*np.pi, (size, case['d']))
        if case['d']==10:
            y,grad,lap,lam = _ten_d_exp(x)
        else:
            y,grad,lap,lam = _one_d((case_id, round_id), x)
        ref_parts = [ref(x[i:i+4096])[0] for i in range(0,size,4096)]
        ref_y = np.concatenate(ref_parts)
        sign = 1 if np.dot(y,ref_y)>=0 else -1
        r = residual(case,x,y,grad,lap,lam)
        result = dict(case_id=case_id,candidate_id=round_id,
                      expression_type='finite Fourier' if case['d']==1 else 'finite exponential Fourier',
                      direct_reference_rms=rms(sign*y-ref_y),
                      eigenvalue_abs_error=abs(lam-ref.eigenvalue),
                      residual_rms=rms(r),sample_mean_square=float(np.mean(y*y)),
                      point_count=size,seed=20261026,source=str(source.relative_to(ROOT)))
        results.append(result)
        print(case_id,round_id,result['direct_reference_rms'],result['residual_rms'],flush=True)
    (OUT/'approximate_main_expressions.json').write_text(json.dumps(results,indent=2)+'\n')


if __name__ == '__main__':
    main()
