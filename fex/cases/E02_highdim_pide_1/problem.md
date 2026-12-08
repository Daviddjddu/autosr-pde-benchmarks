100D additive-jump PIDE, corrected example 1

d=100; t in [0,1]; x in R^d; T=1. lambda=0.3; m=1; jump coordinates Z_i independently Normal(m,s^2).
epsilon=0; theta=0.3; s=0.01 (variance 0.0001).
Diffusion covariance A=theta^2*I_d.
I[u]=lambda*E[u(t,x+Z)-u(t,x)-Z dot grad u(t,x)].
R=u_t+0+(1/2)*trace(A*Hessian u)+I[u]-F(x)=0, F(x)=lambda*(m^2+s^2)+theta^2.
Terminal u(1,x)=||x||^2/d for all x. Require globally defined candidates and finite jump expectations.
Find a real u(t,x), C^1 in time and C^2 in space for 0<t<1, continuous at t=1, satisfying the PDE and terminal condition. E denotes expectation over the stated joint law of Z; I_d is the d-dimensional identity matrix.
Notation: spatial derivatives act only on the spatial coordinates; Delta is the spatial Laplacian. Unspecified sums and products run over all spatial coordinates; ||x|| is the Euclidean norm.