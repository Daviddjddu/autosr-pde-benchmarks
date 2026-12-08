25D additive-jump PIDE, corrected example 2

d=25; t in [0,1]; x in R^d; T=1. lambda=0.3; m=1; jump coordinates Z_i independently Normal(m,s^2).
epsilon=0.05; theta=0.2; s=0.0001 (standard deviation).
Diffusion covariance A=Sigma*Sigma^T, with Sigma=theta*L, L_ii=1 for i=1..d, L_i,i-1=1 for i=2..d, all other entries zero.
I[u]=lambda*E[u(t,x+Z)-u(t,x)-Z dot grad u(t,x)].
R=u_t+(epsilon/2)*||x||*x dot grad u+(1/2)*trace(A*Hessian u)+I[u]-F(x)=0, F(x)=lambda*(m^2+s^2)+(2*d-1)*theta^2/d+(epsilon/d)*||x||^3.
Terminal u(1,x)=||x||^2/d for all x. Require globally defined candidates and finite jump expectations.
Find a real u(t,x), C^1 in time and C^2 in space for 0<t<1, continuous at t=1, satisfying the PDE and terminal condition. E denotes expectation over the stated joint law of Z; I_d is the d-dimensional identity matrix.
Notation: spatial derivatives act only on the spatial coordinates; Delta is the spatial Laplacian. Unspecified sums and products run over all spatial coordinates; ||x|| is the Euclidean norm.