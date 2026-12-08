10D periodic FP eigenvalue problem

Domain: Omega=[0,2*pi]^10 (d=10), with periodic boundary conditions.
Unknowns: eigenvalue lambda and eigenfunction psi(x).
Normalization: integral_Omega psi(x)^2 dx=(2*pi)^d.

Potential: V(x)=sin(sum_{i=1}^d c_i*cos(x_i)), with
(c_1,...,c_d)=(0.1, 0.3, 0.2, 0.5, 0.2, 0.1, 0.3, 0.4, 0.2, 0.2).
Solve -Delta psi-div(psi*grad V)=lambda*psi.
Find the first eigenpair.