10D periodic doublewell eigenvalue problem

Domain: Omega=[0,2*pi]^10 (d=10), with periodic boundary conditions.
Unknowns: eigenvalue lambda and eigenfunction psi(x).
Normalization: integral_Omega psi(x)^2 dx=(2*pi)^d.

Potential: V(x)=sum_{i=1}^d a_i*cos(2*x_i), with
(a_1,...,a_d)=(1.5, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2).
Solve -Delta psi+V*psi=lambda*psi.
Find the second eigenpair, counting multiplicity.