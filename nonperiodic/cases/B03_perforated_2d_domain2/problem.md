2D oscillatory Poisson, perforated domain 2

Omega=(-1,1)^2 minus the closed circular disks and elliptical region listed below: circles with (center_x,center_y,radius) (-0.6,-0.6,0.3), (0.3,-0.3,0.6), (0.6,0.6,0.3), and the closed elliptical region 16*(x1+0.5)^2+64*(x2-0.5)^2<=1.
mu=7*pi. -Delta u=f=2*mu^2*sin(mu*x1)*sin(mu*x2).
On the outer square and every exposed hole boundary, u=g=sin(mu*x1)*sin(mu*x2).
Where holes overlap, take their union; boundary arcs lying inside another hole are not part of the domain boundary.
Find a real u in C^2(Omega) intersect C(closure Omega) satisfying the PDE in Omega and all stated boundary values.
Notation: spatial derivatives act only on the spatial coordinates; Delta is the spatial Laplacian. Unspecified sums and products run over all spatial coordinates; ||x|| is the Euclidean norm.