10D rugged Mueller committor

R=T*Delta q-grad(V) dot grad(q)=0; q=0 on boundary of A, q=1 on boundary of B. Require 0<=q<=1 on the domain. d=10; T=40; sigma=0.05; gamma=9; k=5.
V(x)=V2(x1,x2)+sum_{i=3}^{10}x_i^2/(2*sigma^2).
V2(s,t)=sum_{j=1}^4 D_j*exp(a_j*(s-X_j)^2+b_j*(s-X_j)*(t-Y_j)+c_j*(t-Y_j)^2)+9*sin(10*pi*s)*sin(10*pi*t).
a=(-1,-1,-6.5,0.7); b=(0,0,11,0.6); c=(-10,-10,-6.5,0.7); D=(-200,-100,-170,15); X=(1,0,-0.5,-1); Y=(0,0.5,1.5,1).
Omega=(-1.5,1) x (-0.5,2) x R^8 minus A and B.
A cylinder: (x1+0.57)^2+(x2-1.43)^2<=0.3^2.
B cylinder: (x1-0.56)^2+(x2-0.044)^2<=0.3^2.
On the four outer rectangle edges impose reflecting condition n dot grad q=0. Require boundedness in transverse directions.
Find a real bounded q, C^2 in Omega_AB (Omega for the Mueller problem), satisfying the PDE there and the stated boundary values as boundary limits.
n is the outward unit normal on the outer rectangle boundary.
Notation: spatial derivatives act only on the spatial coordinates; Delta is the spatial Laplacian. Unspecified sums and products run over all spatial coordinates; ||x|| is the Euclidean norm.