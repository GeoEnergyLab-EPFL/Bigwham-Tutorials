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

# Penny-shaped crack under point load tension (at origin) - axisymmetric mode I crack problem

Axisymmetric problem 
Straight penny-shaped fracture in an infinite isotropic elastic medium  under point load at r=0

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

The mesh is a set of rings along the radial coordinate $r\in[0,R]$ (the first coordinate of the mesh), each carrying a piece-wise constant displacement discontinuity with two components ordered as (shear, normal). From version 2.0, BigWham defines the displacement discontinuity as $\Delta u_i = u_i^+ - u_i^-$, the normal of the elements ($\mathbf{n}=\mathbf{e}_z$, along the second coordinate of the mesh) pointing from the $-$ face to the $+$ face: an opening crack has a positive normal displacement discontinuity. The BEM matrix $\mathbb{E}_H$ gives the traction $\boldsymbol{\sigma}\cdot\mathbf{n}$ (positive in tension) induced by the displacement discontinuities. A pressure $p$ on the crack faces gives a traction $-p$, so that we solve
$$
\mathbb{E}_H \cdot \Delta\mathbf{u} = [0,-p_1,\ldots,0,-p_N],
$$
where $p_i$ is the pressure on ring $i$. The point load $P$ at $r=0$ is approximated by a uniform pressure over a small central disk: either the first ring ($p=P/(\pi h^2)$, $h$ being the size of the rings), or the rings whose collocation point lies within $r<a_w$ ($p=P/(\pi a_w^2)$). We use $P=1$. (In BigWham 1.x, the blocks of this kernel had the opposite sign, and the right-hand side was $+p_i$.)

```{code-cell} ipython3
def solvePennyShapedPtLoad(nelts,a=1,kernel = "Axi3DS0-H"):
    """Wrapper function to solve the penny-shaped problem with a given number of elements + element type"""
    coor1D = np.linspace(0, a, nelts + 1)
    coor = np.transpose(np.array([coor1D, coor1D * 0.0]))
    conn = np.fromfunction(lambda i, j: i + j, (nelts, 2), dtype=np.int_)
    h_r=coor1D[1] 
    # H-matrix parameters - choosen here to have an accurate solution
    max_leaf_size=100
    eta=2.
    eps_aca=1.e-5
    elas_prop = np.array([E, nu])
    h = BEMatrix(kernel, coor, conn, elas_prop, max_leaf_size, eta, eps_aca)
    t = np.zeros(h.shape[0])
    t[1] = -1./(np.pi*h_r*h_r)  # -p on the first ring (P = 1)
    d, info = bw.solve(h, t, method="gmres", M="ilu", rtol=1e-6)  # GMRES with an ILU preconditioner
    assert info.converged, f"GMRES did not converge ({nelts} elements)"
    dd = d.reshape((-1, 2))  # (shear, normal) displacement discontinuity of each ring
    col_pts = h.getMeshCollocationPoints()
    r_coor_=col_pts[:,0]
    # Crack opening displacement discontinuity from analytical solution 
    w_true=width_ptload(r_coor_,R=1,P=1,G=1,nu=0.0)
    rmse = np.sqrt(np.sum((dd[1:,1]-w_true[1:])**2)/(w_true[1:].size))
    l2rel = (np.linalg.norm((dd[:,1]-w_true)))/(np.linalg.norm(w_true))
    return r_coor_,dd,w_true,rmse,l2rel 

def solvePennyShapedLoad_fixrad(nelts,a=1,a_w=0.1,kernel = "Axi3DS0-H"):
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
    fix_area = a_w*a_w*np.pi 
    t[2*elt_w+1] = -1./fix_area  # -p on the rings with r < a_w (P = 1)
    d, info = bw.solve(h, t, method="gmres", M="ilu", rtol=1e-6)  # GMRES with an ILU preconditioner
    assert info.converged, f"GMRES did not converge ({nelts} elements)"
    dd = d.reshape((-1, 2))  # (shear, normal) displacement discontinuity of each ring
    # Crack opening displacement discontinuity from analytical solution 
    w_true=width_ptload(r_coor_,R=1,P=1,G=1,nu=0.0)
    rmse = np.sqrt(np.sum((dd[1:,1]-w_true[1:])**2)/(w_true[1:].size))
    l2rel = (np.linalg.norm((dd[:,1]-w_true)))/(np.linalg.norm(w_true))
    return r_coor_,dd,w_true,rmse,l2rel 
```

```{code-cell} ipython3
xcorr,dd_sol,w_true,rmse,l2rel = solvePennyShapedLoad_fixrad(1000,a=1,a_w=0.01,kernel="Axi3DS0-H")

plt.plot(xcorr, dd_sol[:,1], "*")
plt.plot(xcorr, w_true, "-r") 
plt.title('width(r)')
plt.xlabel("r")
plt.ylabel("width")
plt.ylim([0.,10.])
plt.legend(['BEM ','True'])
away = (xcorr > 0.1) & (xcorr < 0.9)
print(f"relative L2 error on the opening: {l2rel:.2e}")
print(f"max relative error for 0.1 < r < 0.9: {np.max(np.abs(dd_sol[away,1]-w_true[away])/w_true[away]):.2e}")
```

```{code-cell} ipython3
plt.plot(xcorr[:],(dd_sol[:,1]-w_true[:])/w_true[:], "-*") #
#plt.plot(xcorr, w_true, "-+r") 
plt.title('relative error (r)')
```

With 1000 elements and the load spread over $r<a_w=0.01$, the relative $L_2$ error on the opening is large (0.84): it is dominated by the rings close to the center, where the point-load solution is singular ($\propto 1/r$) while a load spread over $r<a_w$ gives a finite opening. Away from the center ($0.1<r<0.9$), the error is about 2 %.

```{code-cell} ipython3
xcorr,dd_sol,w_true,rmse,l2rel = solvePennyShapedPtLoad(1000,a=1,kernel="Axi3DS0-H")

plt.plot(xcorr, dd_sol[:,1], "*")
plt.plot(xcorr, w_true, "-r") 
plt.title('width(r)')
plt.xlabel("r")
plt.ylabel("width")
plt.ylim([0.,10.])
plt.legend(['BEM ','True'])
away = (xcorr > 0.1) & (xcorr < 0.9)
print(f"relative L2 error on the opening: {l2rel:.2e}")
print(f"max relative error for 0.1 < r < 0.9: {np.max(np.abs(dd_sol[away,1]-w_true[away])/w_true[away]):.2e}")
```

```{code-cell} ipython3
plt.plot(xcorr[:],(dd_sol[:,1]-w_true[:])/w_true[:], "-*") #
#plt.plot(xcorr, w_true, "-+r") 
plt.title('relative error (r)')
```

With the load on the first ring only, the relative $L_2$ error is 0.11, but the error away from the center ($0.1<r<0.9$) is about 18 %: a pressure applied on a single ring is poorly resolved by the piece-wise constant collocation. Away from the center, the error decreases roughly as the inverse of the number of loaded rings (about 18 %, 10 %, 4 % and 2 % for 1, 2, 5 and 10 loaded rings), whatever the size of the rings.

Now, let's perform the same numerical simulation for different number of elements. We go from 10 elements to 10'000. We compute the "approximate" rate of convergence of both the rmse and l2 relative error.
Note that the RMSE and relative L2 norm are defined respetively as
 $$rmse = \sqrt{\sum_{i=1,N} (num_i - true_i)^2/N} $$
 and
 $$L_{2 rel} = \frac{\||  \mathbf{num} - \mathbf{true} \||_2}{\|| \mathbf{true} \||_2}$$
  such that the two errors converge at the same rate: $\|\mathbf{true}\|_2$ grows as $\sqrt{N}$, so the rmse is proportional to the relative $L_2$ error.

To esitmate the rate of convernce of an error metric $e$, we compute:
$$ \beta = \log{(e_2/e_1)}/\log{(N_1/N_2)} $$

where $e_1$ is the error for $N_1$ unknowns, respectively for $e_2$ (with $N_2<N_1$).

```{code-cell} ipython3
list_nelts=np.array([10,20,50,100,200,500,1000,2000,5000,10000])
rmse =[]
l2_rel = []
for n in list_nelts:
    col_pts,dd_sol,wtr,rmse_n,lerel_n = solvePennyShapedLoad_fixrad(n,a=1,a_w=0.01,kernel="Axi3DS0-H")
    rmse.append(rmse_n)
    l2_rel.append(lerel_n)
    
# computing the rate of convergence
beta_rmse = [1 * np.log(rmse[i]/rmse[i-1])/np.log(list_nelts[i-1]/list_nelts[i]) for i in range(2,list_nelts.size-1)]
beta_l2 = [1 * np.log(l2_rel[i]/l2_rel[i-1])/np.log(list_nelts[i-1]/list_nelts[i]) for i in range(2,list_nelts.size-1)]
```

```{code-cell} ipython3
rmse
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
print("relative L2 error:", np.round(l2_rel, 3))
```

Neither error decreases when the mesh is refined (median rates of about $-0.7$ for the rmse and $-0.1$ for the relative $L_2$ error). The reference is the point-load solution, singular at $r=0$, whereas the numerical load is spread over $r<a_w=0.01$: as the mesh is refined, the collocation points get closer to the origin, where the two solutions differ more and more. Moreover, with fewer than 100 elements no collocation point lies within $r<0.01$: the load vector is zero, and so is the numerical solution (relative $L_2$ error of 1).

```{code-cell} ipython3

```
