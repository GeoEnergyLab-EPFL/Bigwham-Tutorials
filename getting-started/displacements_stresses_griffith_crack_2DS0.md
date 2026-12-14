---
jupytext:
  formats: ipynb,md:myst
  text_representation:
    extension: .md
    format_name: myst
    format_version: 0.13
    jupytext_version: 1.19.8
kernelspec:
  display_name: Python 3
  language: python
  name: python3
---

# Elastic fields around a Griffith crack

Plane Elastic problem
[level: beginner]

Displacements and stresses around a straight crack  $ x_1 \in [-a,a] $ under pure tensile loading $\sigma$.

We test the computation of the displacement and stress at observation points by setting the solution of the collocation BEM to the analytical solution on the BE mesh.

+++

The crack displacement discontinuity is given by for $ x_1 \in [-a,a] $:

$\Delta u_1 (x_1,x_2=0)= u_1 (x_1,x_2=0^+)-u_1 (x_1,x_2=0^-)=0 $ 

$\Delta u_2 (x_1,x_2=0)= u_2 (x_1,x_2=0^+)-u_2 (x_1,x_2=0^-)= \frac{4 \sigma}{E^\prime} \sqrt{a^2-x_1^2} =\frac{2 (1-\nu) \sigma}{G} \sqrt{a^2-x_1^2}  $ 

where $E^\prime = E / (1-\nu^2) $ is the plane strain Young's modulus, $G = E/ (2(1+\nu)) $ the shear modulus, $E$ the Young's modulus and $\nu$ the Poisson's ratio.

This is also the sign convention of BigWham (from version 2.0 on): the displacement discontinuity is $\Delta u_i = u_i^+ - u_i^-$, with the normal of the elements $\mathbf{n}=\mathbf{e}_2$ pointing from the $-$ face to the $+$ face, such that an opening crack has a positive normal displacement discontinuity. The analytical opening can thus be passed directly to BigWham.

```{code-cell} ipython3
import numpy as np
import sys
import os

# load the analytical solutions for displacement and stresses

from bwtutorials.solutions.griffith_crack import displacement_griffith,stress_griffith
# %% importing BigWham 

import time

from bigwham4py import BEMatrix
```

```{code-cell} ipython3
#%% Elastic properties
G = 1.0
nu = 0.25
E = (2 * G) * (1 + nu)
Eprime = E/(1-nu**2)
# %% Mesh 
a = 1.
nelts = 101
coor1D = np.linspace(-a, a, nelts + 1)
coor = np.transpose(np.array([coor1D, coor1D * 0.0]))
conn = np.fromfunction(lambda i, j: i + j, (nelts, 2), dtype=np.int_)
```

```{code-cell} ipython3
kernel = "2DS0-H"
elas_prop = np.array([E, nu])
eta=3.0
max_leaf_size = 64
eps_aca = 1.0e-3
h = BEMatrix(kernel, coor, conn, elas_prop, max_leaf_size, eta, eps_aca,n_openMP_threads=8)

colpts=h.getCollocationPoints()
```

```{code-cell} ipython3
h.get_omp_threads()
```

```{code-cell} ipython3
# x
x_obs=np.linspace(-3*a,3*a,300)
yoffset = 0.17
obs_pts = np.transpose([x_obs , x_obs*0.+yoffset])
#
u,v = displacement_griffith(x_obs+yoffset*(1j),a=a,sig=1,nu=nu,G=G)
```

```{code-cell} ipython3
w = (4*1/Eprime)*np.sqrt(a**2-colpts[:,0]**2)   # Crack opening displacement discontinuity from analytical solution 
# compute displacement via BEM representation
d = np.transpose([w*0.,w])
zt = time.process_time()
disp=h.compute_displacements(obs_pts,d)   # DD = u^+ - u^-, positive in opening (BigWham >= 2.0)
zt = time.process_time()
elapsed = (time.process_time() - zt) 
#print("number of active threads for MatVec", h.get_omp_threads())
print("elapsed time", elapsed)
```

```{code-cell} ipython3
import matplotlib.pyplot as plt

# evolution of u_1 along a line at y = yoffset 
plt.plot(x_obs,disp[:,0],'.')
plt.plot(x_obs,u)
plt.xlabel('$x_1$')
plt.ylabel('$u_1$')
plt.legend(['BigWham','Analytical'])
```

```{code-cell} ipython3
# relative difference
plt.plot(x_obs,abs(disp[:,0]-u)/u)
plt.xlabel('$x_1$')
plt.ylabel('Relative difference on $u_1$')
```

```{code-cell} ipython3
plt.plot(x_obs,disp[:,1],'.')
plt.plot(x_obs,v)
plt.xlabel('$x_1$')
plt.ylabel('$u_1$')
plt.legend(['BigWham','Analytical'])

2/Eprime
w.max()/2
```

```{code-cell} ipython3
# relative difference
plt.plot(x_obs,abs(disp[:,1]-v)/v)
plt.xlabel('$x_1$')
plt.ylabel('Relative difference on $u_2$')

print(f"max |u1_num - u1_true| / max |u1_true|: {np.abs(disp[:,0]-u).max()/np.abs(u).max():.1e}")
print(f"max |u2_num - u2_true| / max |u2_true|: {np.abs(disp[:,1]-v).max()/np.abs(v).max():.1e}")
```

The displacements computed by BigWham from the analytical opening agree with the analytical solution: the largest difference is about 0.15 % of the largest value of $u_1$ and 0.09 % of that of $u_2$ along this line.

# Evolution of Stresses around a griffith crack

```{code-cell} ipython3
# results from collocation BEM observation (with known solution for the relative DD)
sigma=h.compute_stresses(obs_pts,d)   # DD = u^+ - u^-, positive in opening (BigWham >= 2.0)
# analytical results
s_11,s_22,s_12 = stress_griffith(x_obs+yoffset*(1j),a=a,sig=1,nu=nu)
```

```{code-cell} ipython3
plt.plot(x_obs,sigma[:,0],'.')
plt.plot(x_obs,s_11)
plt.legend(['BigWham','Analytical'])
plt.xlabel('$x_1$')
plt.ylabel(r'$\sigma_{11}$')

np.median(np.abs(s_11-sigma[:,0]))
```

```{code-cell} ipython3
plt.plot(x_obs,sigma[:,1],'.')
plt.plot(x_obs,s_22)
plt.legend(['BigWham','Analytical'])
plt.xlabel('$x_1$')
plt.ylabel(r'$\sigma_{22}$')

np.median(np.abs(s_22-sigma[:,1]))
```

```{code-cell} ipython3
plt.plot(x_obs,sigma[:,2],'.')
plt.plot(x_obs,s_12)
plt.legend(['BigWham','Analytical'])
plt.xlabel('$x_1$')
plt.ylabel(r'$\sigma_{12}$')

np.median(np.abs(s_12-sigma[:,2]))
```

```{code-cell} ipython3
for k, (name, s_true) in enumerate(zip(["s11", "s22", "s12"], [s_11, s_22, s_12])):
    err = np.abs(sigma[:,k] - s_true)
    print(f"{name}: median |error| {np.median(err):.1e}, max |error| {err.max():.1e} (max |{name}| = {np.abs(s_true).max():.2f})")
```

The stresses agree with the analytical solution to about $10^{-4}$ (median of the absolute difference, for a unit remote stress). The largest differences, below 1 % of the largest stress, are found close to the crack tips, where the piece-wise constant approximation of the opening is the least accurate.
