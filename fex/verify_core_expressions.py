"""Independently differentiate the four core archived expressions with SymPy.

This verifies the transcribed expressions, not AutoSR search or FEX training.
The positive numeric-mass Schrodinger candidate is checked for the PDE here;
its mass constraint remains supported by the archived high-precision quadrature.
"""
import json
from pathlib import Path
import sympy as s

HERE = Path(__file__).resolve().parent
checks = []
for d in [20, 50]:
    x = s.symbols(f'x0:{d}', real=True)
    u = sum(z*z for z in x)/2
    residual = s.simplify(-sum(s.diff(u, z, 2) for z in x) + d)
    checks.append({'case': f'Poisson {d}D', 'pde_identity': str(residual),
                   'boundary_difference': str(s.simplify(u-sum(z*z for z in x)/2))})
d = 29
x = s.symbols(f'x0:{d}', real=True)
t = s.symbols('t', real=True)
u = s.sin(t+s.pi*sum(x)/4)
checks.append({'case': 'Transport 29D',
               'pde_identity': str(s.simplify(s.pi*d*s.diff(u,t)/4-sum(s.diff(u,z) for z in x))),
               'initial_difference': str(s.simplify(u.subs(t,0)-s.sin(s.pi*sum(x)/4)))})
d = 24
x = s.symbols(f'x0:{d}', real=True)
C = sum(s.cos(z) for z in x)/d
Q = sum(s.sin(z)**2 for z in x)/d**2
u = s.exp(C)/3
V = -s.exp(2*C)/9+Q-C
# Expansion cancels matching terms without expensive trigonometric rewriting.
residual = s.expand(-sum(s.diff(u,z,2) for z in x)+u**3+V*u)
checks.append({'case': 'Nonlinear Schrodinger 24D', 'pde_identity': str(residual),
               'mass_check': 'not rerun; archived high-precision quadrature'})
for row in checks:
    for key in ['pde_identity', 'boundary_difference', 'initial_difference']:
        if key in row and row[key] != '0':
            raise ValueError((row['case'], key, row[key]))
result = {'method': 'exact symbolic differentiation at actual dimension',
          'sympy_version': s.__version__, 'solver_runs_performed': False,
          'checks': checks}
target = HERE / 'generated/core_identity_checks.json'
target.parent.mkdir(exist_ok=True)
target.write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps(result, indent=2))
