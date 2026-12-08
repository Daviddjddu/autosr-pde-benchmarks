Variance-Gamma European put PIDE, consistent convention

Let S be the underlying asset price and tau the time remaining to maturity, with tau in [0,2] and S>=0. V(tau,S) is the European put value; K is the strike, r the constant risk-free rate, and q the constant continuous dividend yield. The parameters theta, sigma and nu specify the risk-neutral VG jump kernel below. K=1/3, r=0.05, q=0.02, theta=-0.4, sigma=0.4, nu=0.4.
lambda_p=sqrt(theta^2/sigma^4+2/(sigma^2*nu))-theta/sigma^2;
lambda_n=sqrt(theta^2/sigma^4+2/(sigma^2*nu))+theta/sigma^2.
k(y)=exp(-lambda_p*y)/(nu*y) for y>0; exp(-lambda_n*abs(y))/(nu*abs(y)) for y<0.
I[V](tau,S)=integral_R [V(tau,S*exp(y))-V(tau,S)-S*(exp(y)-1)*V_S(tau,S)]*k(y)dy.
R=V_tau-I[V]-(r-q)*S*V_S+r*V=0 for tau>0,S>0.
Initial payoff V(0,S)=max(K-S,0). Boundary V(tau,0)=K*exp(-r*tau); V(tau,S)->0 as S->infinity. Require nonnegative put values, at most K*exp(-r*tau), decreasing and convex in S. The payoff kink at tau=0 is allowed. For tau>0 and S>0, require the first derivatives and compensated integral appearing in the PIDE to exist; no higher-order smoothness is imposed.
Find the real option value V(tau,S) satisfying the stated PIDE and conditions. The jump integral is over R excluding zero and is understood as the convergent compensated improper integral. V is continuous at tau=0 and S=0.
V_tau=partial V/partial tau and V_S=partial V/partial S. The integral uses the same V at every S*exp(y)>0, so the spatial domain is the entire half-line, not a finite interval. This is a pure-jump VG model; sigma enters the jump kernel, not a separate diffusion term.