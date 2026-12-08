3D perforated Poisson, example 2

Omega=(-1,1)^3 minus 125 closed balls. Centers are the Cartesian product of [-0.8,-0.4,0,0.4,0.8], in ascending lexicographic order (x3 varies fastest). Radius number j belongs to center number j. Generate 125 radii with numpy.random.default_rng(314159).uniform(0.06,0.12,125). These balls do not intersect or touch the outer cube.
mu=7*pi. -Delta u=f(x)=mu^2*exp(sum_i sin(mu*x_i))*sum_i (sin(mu*x_i)-cos(mu*x_i)^2).
On all cube faces and sphere surfaces, u=g(x)=exp(sum_i sin(mu*x_i)).
Find a real u in C^2(Omega) intersect C(closure Omega) satisfying the PDE in Omega and all stated boundary values.
Notation: spatial derivatives act only on the spatial coordinates; Delta is the spatial Laplacian. Unspecified sums and products run over all spatial coordinates; ||x|| is the Euclidean norm.