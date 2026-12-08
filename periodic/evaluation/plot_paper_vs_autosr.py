"""Compare reported NN errors with final AutoSR expression errors.

The shared-sample AutoSR metric normalizes both final functions on the same
new K-point set. This is a meaningful static-shape L2, not the paper's
training-time Eq. (14) EMA normalization or last-1000-step mean.
"""
import csv
import json
from pathlib import Path

import numpy as np

from evaluate import PAPER, Reference, get_case, rms
import verify_solution_folder as audit


ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'generated/comparison'
SELECTED=ROOT/'generated/selected'
LABELS={
    'H01_fokker_planck_5d':'H01 FP 5D',
    'H01_fokker_planck_10d':'H01 FP 10D',
    'H02_linear_schrodinger_5d':'H02 linear Sch. 5D',
    'H02_linear_schrodinger_10d':'H02 linear Sch. 10D',
    'H03_nonlinear_schrodinger_5d':'H03 nonlinear Sch. 5D',
    'H03_nonlinear_schrodinger_10d':'H03 nonlinear Sch. 10D',
    'H04_doublewell_10d_eigen1':'H04 double well 10D #1',
    'H04_doublewell_10d_eigen2':'H04 double well 10D #2',
    'H04_doublewell_1d_eigen1':'H04 double well 1D #1',
    'H04_doublewell_1d_eigen2':'H04 double well 1D #2',
}
FORMULAS={
    'H01_fokker_planck_5d':'exp(-V) / norm',
    'H01_fokker_planck_10d':'exp(-V) / norm',
    'H02_linear_schrodinger_5d':'product ce0(x_i/2, 2a_i)',
    'H02_linear_schrodinger_10d':'product ce0(x_i/2, 2a_i)',
    'H03_nonlinear_schrodinger_5d':'exp(mean cos(x_i)) / c',
    'H03_nonlinear_schrodinger_10d':'exp(mean cos(x_i)) / c',
    'H04_doublewell_10d_eigen1':'ce0(x_1, .75) product ce0(x_i, .1)',
    'H04_doublewell_10d_eigen2':'se1(x_1, .75) product ce0(x_i, .1)',
    'H04_doublewell_1d_eigen1':'ce0(x, 2.5)',
    'H04_doublewell_1d_eigen2':'se1(x, 2.5)',
}
PAPER_REFERENCE={
    'H01_fokker_planck_5d':'exp(-V), normalized in error',
    'H01_fokker_planck_10d':'exp(-V), normalized in error',
    'H02_linear_schrodinger_5d':'same ground state; Fourier spectral',
    'H02_linear_schrodinger_10d':'same ground state; Fourier spectral',
    'H03_nonlinear_schrodinger_5d':'same exp(mean cos(x_i)) / c',
    'H03_nonlinear_schrodinger_10d':'same exp(mean cos(x_i)) / c',
    'H04_doublewell_10d_eigen1':'same first state; Fourier spectral',
    'H04_doublewell_10d_eigen2':'same second state; Fourier spectral',
    'H04_doublewell_1d_eigen1':'same first state; Fourier spectral',
    'H04_doublewell_1d_eigen2':'same second state; Fourier spectral',
}


def main():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    OUT.mkdir(parents=True,exist_ok=True)
    summary=json.loads((SELECTED/'summary.json').read_text())
    first_large={};paper_count={}
    for row in json.loads((SELECTED/'metrics.json').read_text()):
        if row['profile']=='large_sample' and row['case_id'] not in first_large:
            first_large[row['case_id']]=row
        if row['profile']=='paper_count':
            paper_count[row['case_id']]=row
    rows=[]
    for s in summary:
        cid=s['case_id'];paper=PAPER.get(cid);large=first_large[cid];count=paper_count[cid]
        case=get_case(cid)
        if cid.startswith('H04_doublewell_1d'):
            folder,_,_,constant=audit.SOURCES[cid]
            audit.SOURCES[cid]=(folder,s['candidate_id'],'mathieu',constant)
        candidate=audit.ExportedCandidate(case)
        if candidate.round_id!=s['candidate_id']:
            raise ValueError(f'Selected candidate changed for {cid}')
        x=np.random.default_rng(count['seed']).uniform(0,2*np.pi,(count['N'],case['d']))
        y=audit.evaluate_batched(candidate,x)[0]
        ref=audit.evaluate_batched(Reference(case),x)[0]
        same_set_l2=rms(count['sign_alignment']*y/rms(y)-ref/rms(ref))
        rows.append(dict(case_id=cid,label=LABELS[cid],candidate_id=s['candidate_id'],
                         paper_eigenfunction_L2=paper[1] if paper else None,
                         paper_eigenfunction_Linf=paper[2] if paper else None,
                         paper_scaled_gradient=paper[3] if paper else None,
                         paper_eigenvalue_absolute=paper[0] if paper else None,
                         autosr_eq22_Z1_apparent_K=count['eigenfunction_rms_sign_aligned'],
                         autosr_eq22_normalization_only=abs(np.sqrt(count['mean_square'])-1),
                         autosr_eq22_validation_points=count['N'],
                         autosr_eq22_seed=count['seed'],
                         autosr_same_set_sample_normalized_L2=same_set_l2,
                         autosr_same_set_direct_rms=count['direct_reference_rms'],
                         autosr_direct_reference_rms=s['direct_reference_rms'],
                         autosr_direct_reference_max=large['direct_reference_max'],
                         autosr_scaled_gradient_error=large['gradient_normalized_rms_sign_aligned'],
                         autosr_eigenvalue_absolute=s['eigenvalue_abs_error'],
                         autosr_pde_residual_rms=s['residual_rms'],
                         autosr_test_points=large['N'],autosr_seed=large['seed']))
    (OUT/'comparison.json').write_text(json.dumps(rows,indent=2)+'\n')
    with (OUT/'comparison.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,rows[0].keys());writer.writeheader();writer.writerows(rows)

    yy=np.arange(len(rows))
    published=np.array([r['paper_eigenfunction_L2'] if r['paper_eigenfunction_L2'] is not None else np.nan for r in rows])
    direct=np.array([r['autosr_direct_reference_rms'] for r in rows])
    fig,ax=plt.subplots(figsize=(10,7.2))
    ax.scatter(published,yy-0.15,marker='s',s=65,color='#3f5f91',
               label='Paper: reported neural-network L2 error',zorder=3)
    ax.scatter(np.maximum(direct,1e-17),yy+0.15,marker='o',s=48,color='#d15b37',
               label='AutoSR: direct RMS against ground truth',zorder=4)
    for i in range(len(rows)):
        if np.isnan(published[i]):
            ax.text(0.07,i-0.15,'paper: not reported',ha='right',va='center',fontsize=8,color='#3f5f91')
        if direct[i]==0:
            ax.text(1.8e-17,i+0.15,'same formula',ha='left',va='center',fontsize=7,color='#d15b37')
    ax.set_yticks(yy,[r['label'] for r in rows]);ax.invert_yaxis()
    ax.set_xscale('log');ax.set_xlim(7e-18,0.12)
    ax.grid(axis='x',which='major',alpha=.28)
    ax.set_xlabel('Eigenfunction error against ground truth (log scale)')
    ax.set_title('Final solution accuracy against ground truth')
    ax.legend(loc='upper center',fontsize=8)
    fig.text(.08,.015,'Paper: final 1000-step mean. AutoSR: one new 100,000-point test; validation/normalization differ, so do not read exact improvement factors.',fontsize=8)
    fig.tight_layout(rect=(0,.035,1,1))
    fig.savefig(OUT/'paper_vs_autosr_direct_accuracy.png',dpi=220)
    plt.close(fig)

    matched=np.array([r['autosr_same_set_sample_normalized_L2'] for r in rows])
    fig,ax=plt.subplots(figsize=(10,7.2))
    ax.scatter(published,yy-.15,marker='s',s=65,color='#3f5f91',
               label='Paper: reported final-window L2',zorder=3)
    ax.scatter(np.maximum(matched,1e-17),yy+.15,marker='o',s=48,color='#d15b37',
               label='AutoSR: sample-normalized L2 on one K-point set',zorder=4)
    for i in range(len(rows)):
        if np.isnan(published[i]):
            ax.text(.07,i-.15,'paper: not reported',ha='right',va='center',fontsize=8,color='#3f5f91')
        if matched[i]==0:
            ax.text(1.8e-17,i+.15,'same formula',ha='left',va='center',fontsize=7,color='#d15b37')
    ax.set_yticks(yy,[r['label'] for r in rows]);ax.invert_yaxis()
    ax.set_xscale('log');ax.set_xlim(7e-18,.12)
    ax.grid(axis='x',which='major',alpha=.28)
    ax.set_xlabel('Eigenfunction L2 error (log scale)')
    ax.set_title('Final AutoSR expression, common-point sample normalization')
    ax.legend(loc='upper center',fontsize=8)
    fig.text(.04,.015,'AutoSR normalizes both functions on one new K-point set. Paper uses an EMA model norm, other points, and a final-window mean: these statistics are not identical.',fontsize=8)
    fig.tight_layout(rect=(0,.035,1,1))
    fig.savefig(OUT/'paper_vs_autosr_same_points_l2.png',dpi=220)
    plt.close(fig)

    def num(x):
        return 'not reported' if x is None else f'{x:.2e}'
    cells=[[r['label'],PAPER_REFERENCE[r['case_id']],FORMULAS[r['case_id']],
            num(r['paper_eigenfunction_L2']),num(r['autosr_same_set_sample_normalized_L2']),num(r['autosr_direct_reference_rms']),
            num(r['paper_eigenvalue_absolute']),num(r['autosr_eigenvalue_absolute'])]
           for r in rows]
    fig,ax=plt.subplots(figsize=(19,6.4));ax.axis('off')
    cols=['PDE case','Paper reference representation','Selected AutoSR form',
          'Paper function L2','AutoSR same-set L2','AutoSR direct RMS','Paper |lambda error|','AutoSR |lambda error|']
    table=ax.table(cellText=cells,colLabels=cols,loc='center',cellLoc='left',
                   colWidths=[.12,.17,.27,.09,.09,.09,.08,.09])
    table.auto_set_font_size(False);table.set_fontsize(8.3);table.scale(1,2.2)
    for (i,_),cell in table.get_celld().items():
        cell.set_edgecolor('#d5dce5')
        if i==0:
            cell.set_facecolor('#e8eef6');cell.get_text().set_weight('bold')
        elif i%2==0:
            cell.set_facecolor('#f7f9fb')
    fig.suptitle('Paper versus selected AutoSR: solutions and errors against ground truth',fontsize=16,y=.98)
    fig.text(.03,.09,'Paper output is a trained neural network. Fourier spectral and Mathieu representations refer to the same eigenfunction.',fontsize=10)
    fig.text(.03,.055,'Paper: final 1000-step mean and training EMA norm. AutoSR same-set L2: both functions sample-normalized on one new K-point set. Direct RMS: 100,000 points.',fontsize=9)
    fig.tight_layout(rect=(.015,.11,.985,.95))
    fig.savefig(OUT/'paper_vs_autosr_table.png',dpi=220)
    plt.close(fig)


if __name__=='__main__':main()
