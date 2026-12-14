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

Note - the Axi3DP0 kernel assumes a zero Poisson's ratio ! as it is coded up also for circular shear ruptures with a unique slip direction (Salamon & Dundurs, 1971, 1977).

```{code-cell} ipython3
# imports etc.
import sys
import os

from bigwham4py import BEMatrix
import numpy as np
from scipy.sparse.linalg import gmres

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

```{code-cell} ipython3
def solvePennyShapedPtLoad(nelts,a=1,kernel = "Axi3DP0-H"):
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
    t[1] = 1./(np.pi*h_r*h_r)
    jac_ilu= h.H_ILU_prec() # we use a ilu precond 
    d = gmres(h, t,M=jac_ilu,rtol=1e-6)[0]
    dd = d.reshape((-1, 2))
    col_pts = h.getMeshCollocationPoints()
    r_coor_=col_pts[:,0]
    # Crack opening displacement discontinuity from analytical solution 
    w_true=width_ptload(r_coor_,R=1,P=1,G=1,nu=0.0)
    rmse = np.sqrt((np.sum(dd[1:,1]-w_true[1:])**2)/(w_true[1:].size))
    l2rel = (np.linalg.norm((dd[:,1]-w_true)))/(np.linalg.norm(w_true))
    return r_coor_,dd,w_true,rmse,l2rel 

def solvePennyShapedLoad_fixrad(nelts,a=1,a_w=0.1,kernel = "Axi3DP0"):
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
    t[2*elt_w+1] = 1./fix_area
    jac_ilu= h.H_ILU_prec() # we use a ilu precond 
    d = gmres(h, t,M=jac_ilu,rtol=1e-6)[0]
    dd = d.reshape((-1, 2))
    # Crack opening displacement discontinuity from analytical solution 
    w_true=width_ptload(r_coor_,R=1,P=1,G=1,nu=0.0)
    rmse = np.sqrt((np.sum(dd[1:,1]-w_true[1:])**2)/(w_true[1:].size))
    l2rel = (np.linalg.norm((dd[:,1]-w_true)))/(np.linalg.norm(w_true))
    return r_coor_,dd,w_true,rmse,l2rel 
```

```{code-cell} ipython3
xcorr,dd_sol,w_true,rmse,l2rel = solvePennyShapedLoad_fixrad(1000,a=1,a_w=0.01,kernel="Axi3DP0-H")

plt.plot(xcorr, dd_sol[:,1], "*")
plt.plot(xcorr, w_true, "-r") 
plt.title('width(r)')
plt.xlabel("r")
plt.ylabel("width")
plt.ylim([0.,10.])
plt.legend(['BEM ','True'])
print(l2rel)
```

```{code-cell} ipython3
plt.plot(xcorr[:],(dd_sol[:,1]-w_true[:])/w_true[:], "-*") #
#plt.plot(xcorr, w_true, "-+r") 
plt.title('relative error (r)')
```

```{code-cell} ipython3
xcorr,dd_sol,w_true,rmse,l2rel = solvePennyShapedPtLoad(1000,a=1,kernel="Axi3DP0-H")

plt.plot(xcorr, dd_sol[:,1], "*")
plt.plot(xcorr, w_true, "-r") 
plt.title('width(r)')
plt.xlabel("r")
plt.ylabel("width")
plt.ylim([0.,10.])
plt.legend(['BEM ','True'])
print(l2rel)
```

```{code-cell} ipython3
plt.plot(xcorr[:],(dd_sol[:,1]-w_true[:])/w_true[:], "-*") #
#plt.plot(xcorr, w_true, "-+r") 
plt.title('relative error (r)')
```

Now, let's perform the same numerical simulation for different number of elements. We go from 10 elements to 10'000. We compute the "approximate" rate of convergence of both the rmse and l2 relative error.
Note that the RMSE and relative L2 norm are defined respetively as
 $$rmse = \sqrt{\sum_{i=1,N} (num_i - true_i)^2/N} $$
 and
 $$L_{2 rel} = \frac{\||  \mathbf{num} - \mathbf{true} \||_2}{\|| \mathbf{true} \||_2}$$
  such that the rate of convergence of the rmse is about 1/2 of the one of the L2.

To esitmate the rate of convernce of an error metric $e$, we compute:
$$ \beta = \log{(e_2/e_1)}/\log{(N_1/N_2)} $$

where $e_1$ is the error for $N_1$ unknowns, respectively for $e_2$ (with $N_2<N_1$).

```{code-cell} ipython3
list_nelts=np.array([10,20,50,100,200,500,1000,2000,5000,10000])
rmse =[]
l2_rel = []
for n in list_nelts:
    col_pts,dd_sol,wtr,rmse_n,lerel_n = solvePennyShapedLoad_fixrad(n,a=1,a_w=0.01,kernel="Axi3DP0-H")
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
```

```{code-cell} ipython3

```
