10D periodic nonlinear eigenvalue problem

Domain: Omega=[0,2*pi]^10 (d=10), with periodic boundary conditions.
Unknowns: eigenvalue lambda and eigenfunction psi(x).
Normalization: integral_Omega psi(x)^2 dx=(2*pi)^d.

Constant: c=1.0511402766738.
The potential is
V(x)=-(1/c^2)*exp((2/d)*sum_{i=1}^d cos(x_i))
     +sum_{i=1}^d (sin(x_i)^2/d^2-cos(x_i)/d)-3.
Solve -Delta psi+psi^3+V*psi=lambda*psi.
Find the ground-state eigenpair.