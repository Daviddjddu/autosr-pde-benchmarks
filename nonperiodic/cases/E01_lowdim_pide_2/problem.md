1D compensated multiplicative-jump PIDE, example 2

t in [0,1], x>=0. T=1, lambda=0.3, jump mean m=0.4, jump std s=0.25, epsilon=0.25, theta=0.
Z~Normal(m,s^2); I[u]=lambda*E[u(t,x*exp(Z))-u(t,x)-x*(exp(Z)-1)*u_x(t,x)].
R=u_t+epsilon*x*u_x+(theta^2/2)*u_xx+I[u]-epsilon*x=0.
Terminal condition u(1,x)=x for all x>=0. Candidates must be defined on all jump destinations and have finite Gaussian jump expectations.
Find a real u(t,x), continuous up to the terminal time and x=0, with the derivatives appearing in the equation for 0<t<1 and x>0. At x=0 the equation is interpreted by continuous extension; it reduces to u_t(t,0)=0, with u(1,0)=0.
Notation: spatial derivatives act only on the spatial coordinates; Delta is the spatial Laplacian. Unspecified sums and products run over all spatial coordinates; ||x|| is the Euclidean norm.