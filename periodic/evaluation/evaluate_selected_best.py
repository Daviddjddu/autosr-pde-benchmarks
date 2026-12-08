"""Evaluate one independently verified best candidate for each of ten PDEs.

The project's three candidates were run independently. Candidate IDs are used
only to locate files. Exact PDE eigenpairs take priority over truncated
surrogates; ties in mathematical form are treated as ties, not ranked by ID.
"""
import csv
import json
from pathlib import Path

from evaluate import PAPER
import verify_solution_folder as audit


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'generated/selected'
SELECTED = {
    'H01_fokker_planck_5d': '0003',
    'H01_fokker_planck_10d': '0003',
    'H02_linear_schrodinger_5d': '0003',
    'H02_linear_schrodinger_10d': '0006',
    'H03_nonlinear_schrodinger_5d': '0003',
    'H03_nonlinear_schrodinger_10d': '0003',
    'H04_doublewell_10d_eigen1': '0003',
    'H04_doublewell_10d_eigen2': '0003',
    'H04_doublewell_1d_eigen1': '0002',
    'H04_doublewell_1d_eigen2': '0002',
}


def main():
    if OUT.exists() and any(OUT.iterdir()):
        raise ValueError(f'Output directory must be empty: {OUT}')
    OUT.mkdir(parents=True, exist_ok=True)
    for cid, round_id in SELECTED.items():
        folder, _, kind, constant = audit.SOURCES[cid]
        if cid.startswith('H04_doublewell_1d'):
            kind = 'mathieu'
        audit.SOURCES[cid] = (folder, round_id, kind, constant)
    rows=[]
    for cid in SELECTED:
        case_rows=audit.evaluate_one(cid,OUT,100000)
        rows.extend(case_rows)
        r=case_rows[1]
        print(cid,SELECTED[cid],f"RMS={r['direct_reference_rms']:.4g}",flush=True)
    fields=sorted(set().union(*(set(r) for r in rows)))
    with (OUT/'metrics.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fields);writer.writeheader();writer.writerows(rows)
    (OUT/'metrics.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
    summary=[]
    for cid in SELECTED:
        r=next(row for row in rows if row['case_id']==cid and row['profile']=='large_sample')
        b=PAPER.get(cid)
        summary.append(dict(case_id=cid,candidate_id=SELECTED[cid],
                            direct_reference_rms=r['direct_reference_rms'],
                            paper_style_function_rms=r['eigenfunction_rms_sign_aligned'],
                            paper_reported_function_rms=b[1] if b else None,
                            eigenvalue_abs_error=r['eigenvalue_abs_error'],
                            paper_reported_eigenvalue_abs_error=b[0] if b else None,
                            residual_rms=r['residual_rms'],
                            source_sha256=r['source_sha256']))
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')


if __name__=='__main__':
    main()
