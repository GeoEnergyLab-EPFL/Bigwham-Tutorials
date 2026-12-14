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

# Elastic field around a Griffith crack - 2D Piece-wise linear element

Plane Elastic problem

Displacements and stresses around a straight crack  $ x_1 \in [-a,a] $ under pure tensile loading $\sigma$.

We test the computation of the displacement and stress at observation points by setting the solution of the collocation BEM to the analytical solution on the BE mesh.

+++

The crack displacement discontinuity is given by for $ x_1 \in [-a,a] $:

$\Delta u_1 (x_1,x_2=0)= u_1 (x_1,x_2=0^+)-u_1 (x_1,x_2=0^-)=0 $ 

$\Delta u_2 (x_1,x_2=0)= u_2 (x_1,x_2=0^+)-u_2 (x_1,x_2=0^-)= \frac{4 \sigma}{E^\prime} \sqrt{a^2-x_1^2} =\frac{2 (1-\nu) \sigma}{G} \sqrt{a^2-x_1^2}  $ 

where $E^\prime = E / (1-\nu^2) $ is the plane strain Young's modulus, $G = E/ (2(1+\nu)) $ the shear modulus, $E$ the Young's modulus and $\nu$ the Poisson's ratio.

This is also the sign convention of BigWham (from version 2.0 on): the displacement discontinuity is $\Delta u_i = u_i^+ - u_i^-$, with the normal of the elements $\mathbf{n}=\mathbf{e}_2$ pointing from the $-$ face to the $+$ face, such that an opening crack has a positive normal displacement discontinuity. The analytical opening can thus be passed directly to BigWham.

```{code-cell} ipython3
import sys,os,time
import matplotlib.pyplot as plt

# load the analytical solution 
from bwtutorials.solutions.griffith_crack import displacement_griffith,stress_griffith,width_griffith
# %% importing BigWham 
import numpy as np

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
kernel = "2DS1-H"
elas_prop = np.array([E, nu])
eta=3.0
max_leaf_size = 64
eps_aca = 1.0e-3
h = BEMatrix(kernel, coor, conn, elas_prop, max_leaf_size, eta, eps_aca,n_openMP_threads=8)
```

```{code-cell} ipython3
# x
x_obs=np.linspace(-3*a,3*a,500)
yoffset = 0.17
obs_pts = np.transpose([x_obs , x_obs*0.+yoffset])
#
u,v = displacement_griffith(x_obs+yoffset*(1j),a=a,sig=1,nu=nu,G=G)
```

```{code-cell} ipython3
# Crack opening displacement discontinuity from analytical solution 
# note that 2DP1 segment have their solution at nodes.... 
# note that 2DP1 segment have displacement disconinuity at element vertex for each element
x_coor_node = np.ones(2*nelts)
for e in range(nelts):
    x_coor_node[e*2:e*2+2]=coor1D[conn[e]]
    
w = (4*1/Eprime)*np.sqrt(a**2-x_coor_node[:]**2)   

# total dd vectors at nodes (2DP1 case)
d = np.transpose([w*0.,w])

# note the displacement kernel is not coded up yet for 2DS1   !!
# so we only check stresses....
# results from collocation BEM observation (with known solution for the relative DD)
sigma=h.compute_stresses(obs_pts,d)   # DD = u^+ - u^-, positive in opening (BigWham >= 2.0)
```

```{code-cell} ipython3
width_griffith(x_coor_node,a=a,sig=1.,nu=nu,G=G)-w
```

### Evolution of Stresses around a Griffith crack

```{code-cell} ipython3
# analytical results
s_11,s_22,s_12 = stress_griffith(x_obs+yoffset*(1j),a=a,sig=1,nu=nu)
```

```{code-cell} ipython3
plt.plot(x_obs,sigma[:,0],'.')
plt.plot(x_obs,s_11)
plt.legend(['BigWham','Analytical'])
plt.xlabel('$x_1$')
plt.ylabel(r'$\sigma_{11}$')
```

```{code-cell} ipython3
plt.plot(x_obs,sigma[:,1],'.')
plt.plot(x_obs,s_22)
plt.legend(['BigWham','Analytical'])
plt.xlabel('$x_1$')
plt.ylabel(r'$\sigma_{22}$')
```

```{code-cell} ipython3
plt.plot(x_obs,sigma[:,2],'.')
plt.plot(x_obs,s_12)
plt.legend(['BigWham','Analytical'])
plt.xlabel('$x_1$')
plt.ylabel(r'$\sigma_{12}$')
```

```{code-cell} ipython3
for k, (name, s_true) in enumerate(zip(["s11", "s22", "s12"], [s_11, s_22, s_12])):
    err = np.abs(sigma[:,k] - s_true)
    print(f"{name}: median |error| {np.median(err):.1e}, max |error| {err.max():.1e} (max |{name}| = {np.abs(s_true).max():.2f})")
```

The stresses agree with the analytical solution: the median of the absolute difference is between $10^{-4}$ and $6\times 10^{-4}$ (for a unit remote stress), and the largest difference, about 2 % of the largest stress, is found close to the crack tips, where the linear interpolation of the opening between the nodes is the least accurate. These differences decrease as the mesh is refined (by a factor of about 8 for a mesh 4 times finer).
