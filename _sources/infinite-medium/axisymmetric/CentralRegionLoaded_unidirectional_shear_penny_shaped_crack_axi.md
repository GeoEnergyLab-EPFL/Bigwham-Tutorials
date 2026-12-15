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

# Penny-shaped crack under unidirectional shear over a finite region at its center - axisymmetric shear crack problem

Axisymmetric problem 
Straight penny-shaped fracture in an infinite isotropic elastic medium  under an unidirectional shear stress in a central region $r\in [0,R_w]$, $R_w<R$

Note - the axisymmetric kernel `Axi3DS0-H` (formerly `Axi3DP0-H`) assumes a zero Poisson's ratio, as it is coded up also for circular shear ruptures with a unique slip direction (Salamon & Dundurs, 1971, 1977).

```{code-cell} ipython3
# imports etc.
import sys
import os
home = os.environ["HOME"]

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

The mesh is a set of rings along the radial coordinate $r\in[0,R]$ (the first coordinate of the mesh), each carrying a piece-wise constant displacement discontinuity with two components ordered as (shear, normal); here the shear component is the slip in the direction of the applied shear stress. From version 2.0, BigWham defines the displacement discontinuity as $\Delta u_i = u_i^+ - u_i^-$, the normal of the elements ($\mathbf{n}=\mathbf{e}_z$, along the second coordinate of the mesh) pointing from the $-$ face to the $+$ face. The BEM matrix $\mathbb{E}_H$ gives the traction $\boldsymbol{\sigma}\cdot\mathbf{n}$ induced by the displacement discontinuities. A crack loaded by a shear stress $\tau$ (and a pressure $p$) is solved with $\mathbb{E}_H \cdot \Delta\mathbf{u} = -(\tau, p)$: for a unit shear stress over the rings whose collocation point lies within $r<R_w$, the right-hand side is $[-\tau_1,0,\ldots,-\tau_N,0]$ with $\tau_i=1$ for $r_i<R_w$ and $\tau_i=0$ otherwise, and the slip is positive. (In BigWham 1.x, the blocks of this kernel had the opposite sign, and the right-hand side was $+\tau_i$.) For $\nu=0$, the slip has the same expression as the opening of the crack under a pressure over the same region, `width_finite_region`.

```{code-cell} ipython3
def solvePennyShaped_finite_patch_shear(nelts,a=1,a_w=0.1,kernel = "Axi3DS0-H"):
    """Wrapper function to solve the penny-shaped problem with a given number of elements + element type"""
    coor1D = np.linspace(0, a, nelts + 1)
    coor = np.transpose(np.array([coor1D, coor1D * 0.0]))
    conn = np.fromfunction(lambda i, j: i + j, (nelts, 2), dtype=np.int_)
    # H-matrix parameters - choosen here to have an accurate solution
    max_leaf_size=256
    eta=1.
    eps_aca=1.e-5
    elas_prop = np.array([E, nu])
    h = BEMatrix(kernel, coor, conn, elas_prop, max_leaf_size, eta, eps_aca)
    col_pts = h.getMeshCollocationPoints()
    r_coor_=col_pts[:,0]
    elt_w = np.argwhere(r_coor_<a_w).flatten()
    t = np.zeros(h.shape[0])
    t[2*elt_w] = -1.  # -tau on the rings with r < a_w (tau = 1)
    d, info = bw.solve(h, t, method="gmres", M="ilu", rtol=1e-6)  # GMRES with an ILU preconditioner
    assert info.converged, f"GMRES did not converge ({nelts} elements)"
    dd = d.reshape((-1, 2))  # (shear, normal) displacement discontinuity of each ring
    # slip displacement discontinuity from analytical solution  HERE !!!
    w_true=width_finite_region(r_coor_,R=1,R_w=a_w,sig=1,G=1,nu=0.0)
    rmse = np.sqrt(np.sum((dd[:,0]-w_true[:])**2)/(r_coor_.size))
    l2rel = (np.linalg.norm((dd[:,0]-w_true)))/(np.linalg.norm(w_true))
    return r_coor_,dd,w_true,rmse,l2rel 
```

```{code-cell} ipython3
R_w=0.1
rho_corr,dd_sol,w_true,rmse,l2rel = solvePennyShaped_finite_patch_shear(1000,a=1,a_w=R_w,kernel="Axi3DS0-H")

plt.plot(rho_corr, dd_sol[:,0], "*")
plt.plot(rho_corr, w_true, "-r") 
plt.title(' Load over a finite patch )')
plt.xlabel("r")
plt.ylabel("slip")
plt.ylim([0.,0.3])
plt.legend(['BEM ','True'])
```

```{code-cell} ipython3
plt.plot(rho_corr[:],(dd_sol[:,0]-w_true[:])/w_true[:], "-*") #
#plt.plot(xcorr, w_true, "-+r") 
plt.title('relative error (r)')

print(f"relative L2 error on the slip: {np.linalg.norm((dd_sol[:,0]-w_true[:]))/np.linalg.norm(w_true[:]):.2e}")
print(f"max |normal DD|: {np.abs(dd_sol[:,1]).max():.1e}")
```

With 1000 elements, the relative $L_2$ error on the slip is about 0.14 %, the same as for the opening under a pressure over the same region (notebook `CentralRegionLoaded_tensile_penny_shaped_crack_axi`); the kernel does not couple the shear and normal components, and the normal displacement discontinuity is zero.

```{code-cell} ipython3

```

# Convergence study 

We vary the mesh for the case of $R_w=0.95$ - akin to a cohesive

```{code-cell} ipython3
R_w=0.95

rn = np.array([2,5,10,20,50,100,200,500,1000,2000,5000,10000,20000])
rmse_list = []
l2rel_list = []
for n in rn:
    rho_corr,dd_sol,w_true,rmse,l2rel = solvePennyShaped_finite_patch_shear(n,a=1,a_w=R_w,kernel="Axi3DS0-H")
    rmse_list.append(rmse)
    l2rel_list.append(l2rel) # = rmse/np.sqrt(n)
```

```{code-cell} ipython3
plt.figure()
plt.loglog(rn,l2rel_list, "*")
plt.loglog(rn,1/rn)
#plt.loglog(rn, rmse_list, "-*")
plt.xlabel("number of elements")
plt.ylabel("error")
plt.xlim([1, 1e5])
plt.title("Error convergence for finite patch loading - shear - axisymmetric kernel")
plt.legend(['l2 norm', '1/n', 'rmse']) #,'l2rel'

l2 = np.array(l2rel_list)
fit = (rn >= 100) & np.isfinite(l2)
print("relative L2 error:", dict(zip(rn.tolist(), np.round(l2, 6).tolist())))
print(f"rate of convergence (fit for n >= 100): {-np.polyfit(np.log(rn[fit]), np.log(l2[fit]), 1)[0]:.2f}")
```

The relative $L_2$ error on the slip converges at a rate of about 0.96, close to linear: it decreases from $4.9\times10^{-3}$ with 100 elements to $3\times10^{-5}$ with 20'000 elements. For 10 and 50 elements, a collocation point lies exactly at $r=R_w$, where the load jumps: their errors ($8.9\times10^{-3}$ and $4.4\times10^{-3}$) are lower than those of the neighbouring meshes.

```{code-cell} ipython3

```
