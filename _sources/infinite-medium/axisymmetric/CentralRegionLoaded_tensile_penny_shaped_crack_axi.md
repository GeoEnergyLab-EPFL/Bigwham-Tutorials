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

# Penny-shaped crack tension over a finite region at its center - axisymmetric mode I crack problem

Axisymmetric problem 
Straight penny-shaped fracture in an infinite isotropic elastic medium  under tensile in a central region $r\in [0,R_w]$, $R_w<R$

Note - the axisymmetric kernel `Axi3DS0-H` (formerly `Axi3DP0-H`) assumes a zero Poisson's ratio, as it is coded up also for circular shear ruptures with a unique slip direction (Salamon & Dundurs, 1971, 1977).

```{code-cell} ipython3
# imports etc.
import sys
import os

import bigwham4py as bw
from bigwham4py import BEMatrix
import numpy as np

from bwtutorials.solutions.penny_shaped_crack_non_uniform import *
import matplotlib.pyplot as plt
```

We set the elastic properties of the medium. Note that bigwham's input are the Young's modulus $E$ and Poisson's ratio $\nu$.

```{code-cell} ipython3
G = 1.0
nu = 0.0
E = (2 * G) * (1 + nu)
```

We define a function in order to solve the problem with a given number of elements. Either for P0 elements (constant displacement interpolation) or P1 elements (linear interpolation over the element but discontinuous between element).

The mesh is a set of rings along the radial coordinate $r\in[0,R]$ (the first coordinate of the mesh), each carrying a piece-wise constant displacement discontinuity with two components ordered as (shear, normal). From version 2.0, BigWham defines the displacement discontinuity as $\Delta u_i = u_i^+ - u_i^-$, the normal of the elements ($\mathbf{n}=\mathbf{e}_z$, along the second coordinate of the mesh) pointing from the $-$ face to the $+$ face: an opening crack has a positive normal displacement discontinuity. The BEM matrix $\mathbb{E}_H$ gives the traction $\boldsymbol{\sigma}\cdot\mathbf{n}$ (positive in tension) induced by the displacement discontinuities. A pressure $p$ on the crack faces gives a traction $-p$: for a unit pressure over the rings whose collocation point lies within $r<R_w$, we solve $\mathbb{E}_H \cdot \Delta\mathbf{u} = [0,-p_1,\ldots,0,-p_N]$ with $p_i=1$ for $r_i<R_w$ and $p_i=0$ otherwise. (In BigWham 1.x, the blocks of this kernel had the opposite sign, and the right-hand side was $+p_i$.)

```{code-cell} ipython3
def solvePennyShaped_finite_patch(nelts,a=1,a_w=0.1,kernel = "Axi3DS0-H"):
    """Wrapper function to solve the penny-shaped problem with a given number of elements + element type"""
    coor1D = np.linspace(0, a, nelts + 1)
    coor = np.transpose(np.array([coor1D, coor1D * 0.0]))
    conn = np.fromfunction(lambda i, j: i + j, (nelts, 2), dtype=np.int_)
    # H-matrix parameters - choosen here to have an accurate solution
    max_leaf_size=100
    eta=2.
    eps_aca=1.e-5
    elas_prop = np.array([E, nu])
    h = BEMatrix(kernel, coor, conn, elas_prop, max_leaf_size, eta, eps_aca)
    col_pts = h.getMeshCollocationPoints()
    r_coor_=col_pts[:,0]
    elt_w = np.argwhere(r_coor_<a_w).flatten()
    t = np.zeros(h.shape[0])
    t[2*elt_w+1] = -1.  # -p on the rings with r < a_w (p = 1)
    d, info = bw.solve(h, t, method="gmres", M="ilu", rtol=1e-6)  # GMRES with an ILU preconditioner
    assert info.converged, f"GMRES did not converge ({nelts} elements)"
    dd = d.reshape((-1, 2))  # (shear, normal) displacement discontinuity of each ring
    # Crack opening displacement discontinuity from analytical solution 
    w_true=width_finite_region(r_coor_,R=1,R_w=a_w,sig=1,G=1,nu=0.0)
    rmse = np.sqrt(np.sum((dd[1:,1]-w_true[1:])**2)/(w_true[1:].size))
    l2rel = (np.linalg.norm((dd[:,1]-w_true)))/(np.linalg.norm(w_true))
    return r_coor_,dd,w_true,rmse,l2rel 
```

```{code-cell} ipython3
r_corr = np.linspace(0, 1, 20 + 1)
R=1
rho_smaller_rw = np.argwhere(r_corr<0.2).flatten()
#w_true=width_finite_region(r_corr,R=1,R_w=0.1,sig=1,G=1,nu=0.0)
```

```{code-cell} ipython3
R_w=0.1
xcorr,dd_sol,w_true,rmse,l2rel = solvePennyShaped_finite_patch(1000,a=1,a_w=R_w,kernel="Axi3DS0-H")

plt.plot(xcorr, dd_sol[:,1], "*")
plt.plot(xcorr, w_true, "-r") 
plt.title(' Load over a finite patch )')
plt.xlabel("r")
plt.ylabel("width")
plt.ylim([0.,0.3])
plt.legend(['BEM ','True'])
print(f"relative L2 error on the opening: {l2rel:.2e}")
```

```{code-cell} ipython3
plt.plot(xcorr[:],(dd_sol[:,1]-w_true[:])/w_true[:], "-*") #
#plt.plot(xcorr, w_true, "-+r") 
plt.title('relative error (r)')
```

With 1000 elements, the relative $L_2$ error on the opening is about 0.14 %.

Let's perform a mesh convergence study - simlarly than for the 2D griffith crack case.

```{code-cell} ipython3
list_nelts=np.array([10,20,50,100,200,500,1000,2000,5000,10000])
rmse =[]
l2_rel = []
for n in list_nelts:
    col_pts,dd_sol,wtr,rmse_n,lerel_n = solvePennyShaped_finite_patch(n,a=1,a_w=0.1,kernel="Axi3DS0-H")
    rmse.append(rmse_n)
    l2_rel.append(lerel_n)
    
# computing the rate of convergence
beta_rmse = [1 * np.log(rmse[i]/rmse[i-1])/np.log(list_nelts[i-1]/list_nelts[i]) for i in range(2,list_nelts.size-1)]
beta_l2 = [1 * np.log(l2_rel[i]/l2_rel[i-1])/np.log(list_nelts[i-1]/list_nelts[i]) for i in range(2,list_nelts.size-1)]
```

```{code-cell} ipython3
plt.loglog(list_nelts, rmse, "-*")
plt.loglog(list_nelts, 1/list_nelts**np.median(beta_rmse), "-")
plt.title('RMSE vs Nelts')
print(np.median(beta_rmse))
# rmese defined as  sqrt(1/Nelts Sum  (num_i-true_i)^2)
```

```{code-cell} ipython3
plt.loglog(list_nelts, l2_rel, "-*")
plt.loglog(list_nelts, 1/list_nelts**np.median(beta_l2), "-")
plt.title('L2 norm relative error vs Nelts')
# L2 norm relative defined as ||num_i - true_i||_2 / ||true_i||
print(np.median(beta_l2))
print(f"relative L2 error: {l2_rel[0]:.2e} ({list_nelts[0]} elements), {l2_rel[-1]:.2e} ({list_nelts[-1]} elements)")
```

Both the rmse and the relative $L_2$ error converge linearly (rate of about 1.0): the relative $L_2$ error decreases from 16 % with 10 elements to $1.4\times10^{-4}$ with 10'000 elements.

```{code-cell} ipython3

```
