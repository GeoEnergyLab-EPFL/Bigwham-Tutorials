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

# Effect of the number of threads: penny-shaped crack

Penny-shaped (radial) crack under uniform tension - displacement discontinuity solution
3D Elastic problem 

Solution for the displacement discontinuity of a flat penny-shaped crack  $ r \in [0,a], \theta \in [0,2\pi] $ under pure tensile loading $\sigma$.

Solution of the hyper-singular traction collocation BEM via an iterative solver using Triangular 0 order element so-called T0.

+++

The analytical solution for the  crack displacement discontinuity is given  for $ r \in [0,a], \theta \in [0,2\pi]  $ as:

$\Delta u_z (r,\theta,z=0)= u_z (r,\theta,z=0^+)-u_z(r,\theta,z=0^-)=  \frac{8 \sigma}{ \pi E^\prime} \sqrt{a^2-r^2} =\frac{4 (1-\nu) \sigma}{\pi G} \sqrt{a^2-r^2}  $ 

$\Delta u_r (r,\theta,z=0)= \Delta u_\theta (r,\theta,z=0)= 0 $ 

where $E^\prime = E / (1-\nu^2) $ is the plane strain Young's modulus, $G = E/ (2(1+\nu)) $ the shear modulus, $E$ the Young's modulus and $\nu$ the Poisson's ratio.

This is the sign convention of BigWham (from version 2.0 on): the displacement discontinuity $\Delta u_i = u_i^+ - u_i^-$ is positive in opening, the normal $\mathbf{n}$ of each element pointing from its $-$ face to its $+$ face (here $\mathbf{n}=\mathbf{e}_z$ for every element, see below). The crack faces being free of traction, the displacement discontinuities cancel the traction $\sigma$ of the remote tension: $\mathbb{E}_H \cdot \Delta\mathbf{u} = -\sigma$ in the normal component.

```{code-cell} ipython3
import sys
import os

import numpy as np
import matplotlib.pyplot as plt

# %% importing BigWham 

from bigwham4py import BEMatrix

# load the analytical solution 

from bwtutorials.solutions.penny_shaped_crack_uniform import width
```

```{code-cell} ipython3
#Elastic properties
G=1.
nu=0.15

rr =np.linspace(0.00001,10.,1000)
```

```{code-cell} ipython3
#%% mesh a circle with gmsh: element size center_res at the centre, out_res on the crack front
from bwtutorials.meshes import penny_mesh

center_res = 0.4
out_res = 0.01
Lx_ext = 1.

# penny_mesh (bwtutorials.meshes, gmsh Python API): four quarter disks, gmsh algorithm 2;
# the vertices are ordered counterclockwise seen from +z: the normal of every element is +e_3
# (no vertex swap needed; checked below with get_element_normals)
coor,conn=penny_mesh(Lx_ext,center_res,out_res)

## plotting the unstructured mesh
import matplotlib
triang=matplotlib.tri.Triangulation(coor[:,0], coor[:,1], triangles=conn, mask=None)
fig1, ax1 = plt.subplots()
ax1.set_aspect('equal')
ax1.triplot(triang, 'b-', lw=1)
ax1.plot(0.,0.,'ko')
plt.show()
```

```{code-cell} ipython3
kernel = "3DT0-H"
elas_prop = np.array([2*G*(1+nu), nu])
eta=3.0
max_leaf_size = 64
eps_aca = 1.0e-3

h = BEMatrix(kernel, coor, conn, elas_prop, max_leaf_size, eta, eps_aca,n_openMP_threads=8)
# checking that the mesh is properly oriented: every normal along +e_z
normals = h.get_element_normals().reshape((-1, 3))
print("n . e_z: min", normals[:,2].min(), "max", normals[:,2].max())
```

```{code-cell} ipython3
h.get_omp_threads()
```

```{code-cell} ipython3
h.shape
```

```{code-cell} ipython3
# uniform tensile loads
f = np.zeros(h.shape[0])
f[2::3] = -1.   # right-hand side -sigma: E_H . DD = -sigma (BigWham >= 2.0)

import time
```

## Effect of the number of threads

We build the same hierarchical matrix with 1, 2, 4, 8 threads and all the cores of the machine, and time its construction and the matrix-vector product (wall-clock time, mean of 20 products after a first one). The times depend on the machine: the values quoted below were measured on a laptop with 14 cores (10 performance and 4 efficiency cores).

```{code-cell} ipython3
import os

threads = sorted({1, 2, 4, 8, os.cpu_count()})
t_build, t_matvec = [], []
for n in threads:
    zt = time.perf_counter()
    h_n = BEMatrix(kernel, coor, conn, elas_prop, max_leaf_size, eta, eps_aca, n_openMP_threads=n, verbose=False)
    t_build.append(time.perf_counter() - zt)
    h_n.dot(f)   # first product (memory allocation)
    zt = time.perf_counter()
    for i in range(20):
        h_n.dot(f)
    t_matvec.append((time.perf_counter() - zt) / 20)
    print(f"{n:2d} threads: construction {t_build[-1]:6.3f} s (speed-up {t_build[0]/t_build[-1]:4.1f}), "
          f"mat-vec {1e3*t_matvec[-1]:6.2f} ms (speed-up {t_matvec[0]/t_matvec[-1]:4.1f})")
```

```{code-cell} ipython3
plt.figure()
plt.plot(threads, t_build[0] / np.array(t_build), 'o-')
plt.plot(threads, t_matvec[0] / np.array(t_matvec), 's-')
plt.plot(threads, threads, 'k--')
plt.xlabel('number of threads')
plt.ylabel('speed-up')
plt.legend(['H-matrix construction', 'matrix-vector product', 'ideal']);
```

For this problem (21'384 unknowns), the construction of the hierarchical matrix, dominated by the evaluation of the kernel in the full and low-rank blocks, scales well: about 2.9 times faster with 4 threads, about 4 times with 8 and 4.4 to 4.9 times with 14 (the efficiency cores are slower). The matrix-vector product gains only a factor of about 2, reached from 4 threads on: it reads every stored block once for a few operations per entry, so it is limited by the memory bandwidth rather than by the number of cores (as measured in the BigWham development notes). Two runs differ by about 10 %.

```{code-cell} ipython3
#h._getPattern()
h.plotPattern()
```

```{code-cell} ipython3
import bigwham4py as bw

jac_ilu = h.ilu_preconditioner(drop_tol=1e-1, fill_factor=1) # we use a ILU decomposition of the full blocks for efficient solution via gmres
```

```{code-cell} ipython3
d, info = bw.solve(h, f, method="gmres", M=jac_ilu, rtol=1e-8)
print(f"converged: {info.converged}, GMRES iterations: {info.iterations}")
d_global=h.convert_to_global(d)
```

```{code-cell} ipython3
fig1, ax1 = plt.subplots()
tri=ax1.tripcolor(triang, d_global[2::3],cmap = plt.cm.rainbow, 
                    alpha = 0.5)
ax1.axis('equal')
plt.colorbar(tri) 
plt.title('width (m)')
plt.show()
```

```{code-cell} ipython3
# collocation points - to compute analytical solutionm for width and then estimate stress & displacement at observations points
colpts=h.getCollocationPoints()
r_col = np.sqrt(colpts[:,0]**2+colpts[::,1]**2)
# Crack opening displacement discontinuity from analytical solution 
a=1
w = (4*(1-nu)/(G*np.pi))*np.sqrt(a**2-r_col**2)   

plt.plot(r_col,w,'.r')
plt.plot(r_col,d_global[2::3],'.b')
plt.xlabel('r (m)')
plt.ylabel('width(r) ')

abs_err =np.abs(w-d_global[2::3]) 
rel_err =np.abs(w-d_global[2::3])/w  
```

```{code-cell} ipython3
(w-d_global[2::3])/w
```

```{code-cell} ipython3
plt.plot(r_col,abs_err,'.b')
plt.xlabel('r (m)')
plt.ylabel('$ | w_{num}-w_{true} |$ ')
```

```{code-cell} ipython3
# L2 norm of the error     $\|| w_{true}(r_i)-w_{num}(r_i)\||_2  / \||  w_{true}(r_i)\|
print(f"relative L2 error on the opening: {np.linalg.norm(abs_err)/np.linalg.norm(w):.4f}")
```

The relative $L_2$ error on the opening is about 10 % (the same as with BigWham 1.x): the mesh is very coarse at the center of the crack (element size 0.4, against 0.01 at the front), where the numerical opening is about 10 % too large.

```{code-cell} ipython3
plt.plot(r_col,rel_err,'.b')
plt.xlabel('r (m)')
plt.ylabel('$| w_{num}-w_{true} | / w_{true}$ ')
```
