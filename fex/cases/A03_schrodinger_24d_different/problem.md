24D nonlinear Schrodinger equation

Find a real, integrable function u, twice continuously differentiable in the interior of Omega=[-1,1]^24, satisfying

    -Delta u(x) + u(x)^3 + V(x)u(x) = 0,  x in the interior of Omega,

where d=24, x=(x_1,...,x_d), and

    V(x) = -(1/9) exp((2/d) sum_{i=1}^d cos(x_i))
           + sum_{i=1}^d (sin(x_i)^2/d^2 - cos(x_i)/d).

Impose the additional integral constraint

    integral_Omega u(x) dx = M,

where the prescribed constant is given numerically by

    M = 12978330.4885762528832036652802874678041945172225455022002258.

This decimal is a rounded numerical representation of the prescribed integral, with absolute rounding error less than 1e-52; it is not an exact finite-decimal definition of a different target.

Delta denotes the Laplacian with respect to all 24 spatial coordinates. No boundary values are prescribed. Find a solution satisfying the equation and integral constraint; uniqueness is not asserted.