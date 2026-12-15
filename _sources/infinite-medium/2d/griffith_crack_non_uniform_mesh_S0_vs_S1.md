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

# Uniform vs non-uniform mesh size for a simple straigth crack : S0 vs S1 elements


Plane Elasticity problem 
Straight fracture in an infinite isotropic elastic medium  under uniform remote tension.

We explore the effect of using a spatiallyt non-uniform mesh size as well as the order of the element - constant (s0) versus linear (S1).

```{code-cell} ipython3
# imports etc.
import sys
import os

import bigwham4py as bw
from bigwham4py import BEMatrix
import numpy as np

from bwtutorials.solutions.griffith_crack import width_griffith
import matplotlib.pyplot as plt
```

We set the elastic properties of the medium. Note that bigwham's input are the Young's modulus $E$ and Poisson's ratio $\nu$.

The crack lies along $\mathbf{e}_1$, with the normal of its elements $\mathbf{n}=\mathbf{e}_2$. With the sign convention of BigWham (from version 2.0), the displacement discontinuity $\Delta u_i = u_i^+ - u_i^-$ is positive in opening, and the faces free of traction under a remote tension $\sigma_{22}^\infty$ give the system $\mathbb{E}_H \cdot \Delta\mathbf{u} = -\mathbf{T}^\infty$, with (shear, normal) components $-\mathbf{T}^\infty = [0,-\sigma_{22}^\infty,...,0,-\sigma_{22}^\infty]$ (see the first steps notebook). We solve for $\sigma_{22}^\infty=1$.

```{code-cell} ipython3
G = 1.0
nu = 0.25
E = (2 * G) * (1 + nu)
```

# Uniform mesh vs randomized mesh
We define a function in order to solve the problem with a given number of elements. Either for P0 elements (constant displacement interpolation) or P1 elements (linear interpolation over the element but discontinuous between element).

The non-uniform mesh is obtained by moving each inner node of the uniform mesh (element size $h$) by a random amount between $-0.45h$ and $0.45h$, such that the element sizes vary between $0.1h$ and $1.9h$. The perturbation must remain smaller than $h/2$: larger ones (earlier versions of this notebook used $0.75h$) can swap two consecutive nodes, which creates an element of reversed orientation (normal $-\mathbf{e}_2$) overlapping its neighbours, i.e. an invalid mesh.

```{code-cell} ipython3
def solveGriffith(nelts,a=1,kernel = "2DS0-H",uniform=True):
    """Wrapper function to solve the Griffith problem with a given number of elements + element type"""
    coor1D = np.linspace(-a, a, nelts + 1)
    if not(uniform) :
        # randomize the mesh size
        coor1D = np.linspace(-a, a, nelts + 1)
        h_uniform=2*a/nelts
        sampl =  np.random.uniform(low=-0.45*h_uniform, high=0.45*h_uniform, size=(nelts,))  # < h/2: no swapped nodes
        for i in range(1,nelts):
            coor1D[i]=coor1D[i]+sampl[i]
    coor = np.transpose(np.array([coor1D, coor1D * 0.0]))
    conn = np.fromfunction(lambda i, j: i + j, (nelts, 2), dtype=np.int_)
    # H-matrix parameters - choosen here to have an accurate solution
    max_leaf_size=100
    eta=1.
    eps_aca=1.e-5
    elas_prop = np.array([E, nu])
    h = BEMatrix(kernel, coor, conn, elas_prop, max_leaf_size, eta, eps_aca,n_openMP_threads=8)
    t = np.zeros(h.shape[0])  # right-hand side -T^inf: (shear, normal) components, normal n = +e2
    t[1::2] = -1.             # -sigma_22^inf, unit remote tension
    d, info = bw.solve(h, t, method="gmres", M="ilu", rtol=1e-6)  # GMRES, ILU of the full blocks as preconditioner
    assert info.converged
    dd = d.reshape((-1, 2))   # (shear, normal) displacement discontinuity, positive in opening
    col_pts = h.getMeshCollocationPoints()
    x_coor_=col_pts[:,0]
    # Crack opening displacement discontinuity from analytical solution 
    # note that 2DS1 segment have their solution at nodes.... 
    # note that 2DS1 segment have displacement disconinuity at element vertex for each element
    if (kernel =="2DS1-H"):
        x_coor_ = np.ones(2*nelts)
        for e in range(nelts):
            x_coor_[e*2:e*2+2]=coor1D[conn[e]]
    w_true=width_griffith(x_coor_,a=1,sig=1,G=1,nu=0.25)
    rmse = np.sqrt(np.sum((dd[:,1]-w_true)**2)/(w_true.size))
    l2rel = (np.linalg.norm((dd[:,1]-w_true)))/(np.linalg.norm(w_true))
    return x_coor_,dd,w_true,rmse,l2rel 
```

```{code-cell} ipython3
np.random.seed(0)  # reproducible random meshes

x_coor_U,dd_U,w_true_U,rmse_U,l2rel_U =solveGriffith(30,a=1,kernel = "2DS0-H",uniform=True)

x_coor_NU,dd_NU,w_true_NU,rmse_NU,l2rel_NU =solveGriffith(30,a=1,kernel = "2DS0-H",uniform=False)

plt.plot(x_coor_U, dd_U[:,1], "-*")
plt.plot(x_coor_NU, dd_NU[:,1], "-+r") 
plt.title('width(x)')

print(f"S0, uniform mesh:     RMSE {rmse_U:.2e}, relative L2 error {l2rel_U:.2e}")
print(f"S0, non-uniform mesh: RMSE {rmse_NU:.2e}, relative L2 error {l2rel_NU:.2e}")
```

```{code-cell} ipython3
x_coor_U,dd_U,w_true_U,rmse_U,l2rel_U =solveGriffith(30,a=1,kernel = "2DS1-H",uniform=True)

x_coor_NU,dd_NU,w_true_NU,rmse_NU,l2rel_NU =solveGriffith(30,a=1,kernel = "2DS1-H",uniform=False)

plt.plot(x_coor_U, dd_U[:,1], "-*")
plt.plot(x_coor_NU, dd_NU[:,1], "-+r") 
plt.title('width(x)')

print(f"S1, uniform mesh:     RMSE {rmse_U:.2e}, relative L2 error {l2rel_U:.2e}")
print(f"S1, non-uniform mesh: RMSE {rmse_NU:.2e}, relative L2 error {l2rel_NU:.2e}")
```

The results are acceptable: the relative L2 error increases from 3.4 % (uniform mesh) to 3.7 % (non-uniform mesh) for S0 elements, and from 2.7 % to 3.0 % for S1 elements (the error is dominated by the elements at the crack tips). This means that when meshing, if the size of the elements varies randomly within reasonable limits, we are ok. However, as we shall see, refinement is problematic.

+++

# Uniform vs tip refined !

We now refine the mesh toward the crack tips. The element size is $h_{coarse}$ for $|x_1|<0.6$, then $h_{coarse}/2$ up to $|x_1|=0.7$, $h_{coarse}/4$ up to $|x_1|=0.8$ and $h_{coarse}/8$ beyond. With $h_{coarse}=0.4$, the nodes fall at $0$, $0.4$ and $0.8$, such that the intermediate sizes are skipped: each half of the crack has two elements of size 0.4, then four elements of size 0.05 near the tip (a jump of the element size by a factor 8), 12 elements in total.

```{code-cell} ipython3
# refinement toward the tip: element size h_coarse for x < 0.6, h_coarse/2 up to 0.7, h_coarse/4 up to 0.8, h_coarse/8 beyond
# (with h_coarse = 0.4 the nodes fall at 0, 0.4, 0.8: the size jumps from 0.4 to 0.05 at x = 0.8)
h_coarse=0.4
coor_xp = np.array([0.])
k=0
while coor_xp[k] < 1. :
    if  coor_xp[k] < 0.6 :
        d_x = h_coarse
    elif coor_xp[k] < 0.7 :
         d_x = h_coarse/2.
    elif coor_xp[k] < 0.8 :
         d_x = h_coarse/4.
    else:
        d_x = h_coarse/8.
    coor_xp=np.append(coor_xp,np.array([coor_xp[k]+d_x])).flatten()
    k=k+1

coor1D=np.unique(np.append(-coor_xp,coor_xp))
nelts=coor1D.size - 1
coor = np.transpose(np.array([coor1D, coor1D * 0.0]))
conn = np.fromfunction(lambda i, j: i + j, (nelts, 2), dtype=np.int_)

kernel="2DS0-H"
# solution !
max_leaf_size=100
eta=2.
eps_aca=1.e-5
elas_prop = np.array([E, nu])
h = BEMatrix(kernel, coor, conn, elas_prop, max_leaf_size, eta, eps_aca,n_openMP_threads=8)
t = np.zeros(h.shape[0])  # right-hand side -T^inf: (shear, normal) components, normal n = +e2
t[1::2] = -1.             # -sigma_22^inf, unit remote tension
d, info = bw.solve(h, t, method="gmres", M="ilu", rtol=1e-6)  # GMRES, ILU of the full blocks as preconditioner
assert info.converged
dd = d.reshape((-1, 2))   # (shear, normal) displacement discontinuity, positive in opening
col_pts = h.getMeshCollocationPoints()
x_coor_=col_pts[:,0]
    # Crack opening displacement discontinuity from analytical solution 
    # note that 2DS1 segment have their solution at nodes.... 
    # note that 2DS1 segment have displacement disconinuity at element vertex for each element
if (kernel =="2DS1-H"):
    x_coor_ = np.ones(2*nelts)
    for e in range(nelts):
        x_coor_[e*2:e*2+2]=coor1D[conn[e]]
w_true=width_griffith(x_coor_,a=1,sig=1,G=1,nu=0.25)
```

We compare the solution on this refined mesh with the solution on a uniform mesh with the same number of elements.

```{code-cell} ipython3
x_coor_U,dd_U,w_true_U,rmse_U,l2rel_U =solveGriffith(int(h.shape_[0]/2),a=1,kernel = "2DS0-H",uniform=True)

plt.plot(x_coor_, dd[:,1], "-*")
plt.plot(x_coor_U, dd_U[:,1], "-*")

plt.plot(x_coor_, w_true, "-r")
plt.xlabel('x')
plt.ylabel('width(x)')
plt.title('S0 Elements')
plt.legend(['Refined mesh','uniform','true']);

l2rel_R = np.linalg.norm(dd[:,1]-w_true)/np.linalg.norm(w_true)
print(f"S0, {nelts} elements: relative L2 error {l2rel_R:.2e} (refined mesh), {l2rel_U:.2e} (uniform mesh)")
```

... we see that the solution with an uniform mesh is better: the relative L2 error is 22 % on the refined mesh, against 7.8 % on the uniform mesh with the same number of elements (12). Reducing $h_{coarse}$ improves the solution on the refined mesh (the element size then decreases by factors of 2 toward the tip), but the uniform mesh with the same number of elements remains better: relative L2 errors of 8.4 % vs 3.6 % for $h_{coarse}=0.2$ (28 elements), 9.5 % vs 1.9 % for $h_{coarse}=0.1$ (58 elements), and 4.9 % vs 1.0 % for $h_{coarse}=0.05$ (112 elements).

We now use 2DS1 (piece-wise linear) elements on the same refined mesh.

```{code-cell} ipython3
# refinement toward the tip: element size h_coarse for x < 0.6, h_coarse/2 up to 0.7, h_coarse/4 up to 0.8, h_coarse/8 beyond
# (with h_coarse = 0.4 the nodes fall at 0, 0.4, 0.8: the size jumps from 0.4 to 0.05 at x = 0.8)
h_coarse=0.4
coor_xp = np.array([0.])
k=0
while coor_xp[k] < 1. :
    if  coor_xp[k] < 0.6 :
        d_x = h_coarse
    elif coor_xp[k] < 0.7 :
         d_x = h_coarse/2.
    elif coor_xp[k] < 0.8 :
         d_x = h_coarse/4.
    else:
        d_x = h_coarse/8.
    coor_xp=np.append(coor_xp,np.array([coor_xp[k]+d_x])).flatten()
    k=k+1

coor1D=np.unique(np.append(-coor_xp,coor_xp))
nelts=coor1D.size - 1
coor = np.transpose(np.array([coor1D, coor1D * 0.0]))
conn = np.fromfunction(lambda i, j: i + j, (nelts, 2), dtype=np.int_)

kernel="2DS1-H"
# solution !
max_leaf_size=100
eta=2.
eps_aca=1.e-5
elas_prop = np.array([E, nu])
h = BEMatrix(kernel, coor, conn, elas_prop, max_leaf_size, eta, eps_aca)
t = np.zeros(h.shape[0])  # right-hand side -T^inf: (shear, normal) components, normal n = +e2
t[1::2] = -1.             # -sigma_22^inf, unit remote tension
d, info = bw.solve(h, t, method="gmres", M="ilu", rtol=1e-6)  # GMRES, ILU of the full blocks as preconditioner
assert info.converged
dd = d.reshape((-1, 2))   # (shear, normal) displacement discontinuity, positive in opening
col_pts = h.getMeshCollocationPoints()
x_coor_=col_pts[:,0]
    # Crack opening displacement discontinuity from analytical solution 
    # note that 2DS1 segment have their solution at nodes.... 
    # note that 2DS1 segment have displacement disconinuity at element vertex for each element
if (kernel =="2DS1-H"):
    x_coor_ = np.ones(2*nelts)
    for e in range(nelts):
        x_coor_[e*2:e*2+2]=coor1D[conn[e]]
w_true=width_griffith(np.clip(x_coor_,-1.,1.),a=1,sig=1,G=1,nu=0.25)  # clip: the tip nodes are at |x| = 1 + 2e-16 (round-off)

x_coor_U,dd_U,w_true_U,rmse_U,l2rel_U =solveGriffith(int(h.shape_[0]/4),a=1,kernel = "2DS1-H",uniform=True)

plt.plot(x_coor_, dd[:,1], "-*")
plt.plot(x_coor_U, dd_U[:,1], "-*")

plt.plot(x_coor_, w_true, "-r")
plt.xlabel('x')
plt.ylabel('width(x)')
plt.legend(['Refined mesh','uniform','true'])
plt.title('S1 Elements');

l2rel_R = np.linalg.norm(dd[:,1]-w_true)/np.linalg.norm(w_true)
print(f"S1, {nelts} elements: relative L2 error {l2rel_R:.2e} (refined mesh), {l2rel_U:.2e} (uniform mesh)")
```

With S1 elements, the relative L2 error on the refined mesh (5.1 %) is smaller than on the uniform mesh with the same number of elements (6.8 %). This only holds for this very coarse mesh: for $h_{coarse}=0.2$ the two errors are close (2.3 % refined vs 2.9 % uniform), and for $h_{coarse}=0.1$ and $0.05$ the uniform mesh is better (1.4 % vs 6.4 %, and 0.7 % vs 3.3 %).

## Take home messages

 - Small variation of element sizes (within an average uniform mesh size) are acceptable for S0 elements (S1 are better though) - here the mesh size is 'still' roughly uniform over the domain,
 - A mesh refined toward the tips gives poorer results than a uniform mesh with the same number of elements: always for S0 elements in these tests, and for S1 elements except on the coarsest mesh ($h_{coarse}=0.4$, 12 elements). Abrupt changes of the element size are detrimental; a uniform mesh is the safe choice for these elements.
