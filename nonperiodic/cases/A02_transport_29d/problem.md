29 spatial dimensions plus time: linear conservation law

d=29; (t,x) in [0,1] x [-1,1]^d. Find a real C^1 solution u(t,x). There are 29 spatial coordinates and one time coordinate.
R=(pi*d/4)*partial_t u-sum_i partial_{x_i}u=0.
u(0,x)=g(x)=sin((pi/4)*sum_i x_i).
No spatial inflow condition is supplied in the paper formulation. This task asks for a solution of the stated conditions, not a proof of uniqueness among all classical solutions on the bounded cylinder.
Notation: spatial derivatives act only on the spatial coordinates; Delta is the spatial Laplacian. Unspecified sums and products run over all spatial coordinates; ||x|| is the Euclidean norm.