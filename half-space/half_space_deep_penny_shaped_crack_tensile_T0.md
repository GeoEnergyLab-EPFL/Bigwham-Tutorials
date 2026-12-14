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

# Penny-shaped (radial) crack under uniform tension - displacement discontinuity solution

3D Elastic problem - performed in a half-space for a deep crack // to the free surface such
that we recover the analytical solution of Sneddon for a penny-shaped crack under remote tension in an infinite medium


Solution for the displacement discontinuity of a flat penny-shaped crack  $ r \in [0,a], \theta \in [0,2\pi] $ under pure tensile loading $\sigma$.

Solution of the hyper-singular traction collocation BEM via an iterative solver using Triangular 0 order element so-called 3DT0.

+++

The analytical solution for the  crack displacement discontinuity is given  for $ r \in [0,a], \theta \in [0,2\pi]  $ as:

$\Delta u_z (r,\theta,z=0)= u_z (r,\theta,z=0^+)-u_z(r,\theta,z=0^-)=  \frac{8 \sigma}{ \pi E^\prime} \sqrt{a^2-r^2} =\frac{4 (1-\nu) \sigma}{\pi G} \sqrt{a^2-r^2}  $ 

$\Delta u_r (r,\theta,z=0)= \Delta u_\theta (r,\theta,z=0)= 0 $ 

where $E^\prime = E / (1-\nu^2) $ is the plane strain Young's modulus, $G = E/ (2(1+\nu)) $ the shear modulus, $E$ the Young's modulus and $\nu$ the Poisson's ratio.

```{code-cell} ipython3
import sys
import os

import numpy as np
import matplotlib.pyplot as plt

# %% importing BigWham 

import bigwham4py as bw
from bigwham4py import BEMatrix

# load the analytical solution  for the penny-shaped crack in a full-space

from bwtutorials.solutions.penny_shaped_crack_uniform import width
```

```{code-cell} ipython3
#%% mesh a circle with gmsh with a refinement in the center.

def mesh_circle(Lx_ext = 5.,center_res = 0.25,out_res = 0.25):
    import pygmsh

    with pygmsh.geo.Geometry() as geom:
        center_point = geom.add_point([0, 0,0], center_res)
        top_point = geom.add_point([0, Lx_ext,0], out_res )
        right_point = geom.add_point([Lx_ext, 0,0], out_res )
        bottom_point = geom.add_point([0.,-Lx_ext,0.],out_res)
        left_point =  geom.add_point([-Lx_ext,0.,0.],out_res)

        l1 = geom.add_line(center_point, top_point)
        arc1 = geom.add_circle_arc(top_point, center_point, right_point)
        l2 = geom.add_line(right_point, center_point)
        loop1 = geom.add_curve_loop([l1,arc1,l2])
    
        l3 = geom.add_line(center_point,right_point)
        arc2 = geom.add_circle_arc(right_point, center_point,bottom_point)
        l4 = geom.add_line(bottom_point,center_point)
        loop2 = geom.add_curve_loop([l3,arc2,l4])
    
        l5 = geom.add_line(center_point,bottom_point)
        arc3 = geom.add_circle_arc(bottom_point,center_point,left_point) 
        l6 = geom.add_line(left_point,center_point)   
        loop3 = geom.add_curve_loop([l5,arc3,l6])
    
        l7=geom.add_line(center_point,left_point)
        arc4 = geom.add_circle_arc(left_point,center_point,top_point)
        l8 = geom.add_line(top_point,center_point)
        loop4 = geom.add_curve_loop([l7,arc4,l8])
    
        geom.add_plane_surface(loop1)
        geom.add_plane_surface(loop2)
        geom.add_plane_surface(loop3)
        geom.add_plane_surface(loop4)
    
        geom.synchronize()
        g_mesh = geom.generate_mesh(order=1,algorithm=2)
    
    #   gmsh orders the vertices clockwise seen from +z (element normal -e_3):
    #   we swap two vertices so that the normal of every element is +e_3
    g_mesh.points.shape[1]
    coor=g_mesh.points
    conn=g_mesh.cells_dict['triangle']
    swap_c = conn.copy()
    swap_c[:,0]=conn[:,2]
    swap_c[:,2]=conn[:,0]
    conn=swap_c

    return coor,conn
```

```{code-cell} ipython3
#%% mesh a circle with gmsh with a refinement in the center.

center_res = 0.1
out_res = 0.02
Lx_ext = 1.

coor,conn=mesh_circle(Lx_ext,center_res,out_res )

# offset the mesh to a depth
depth =- 10.
coor[:,2] = depth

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
#Elastic properties
G=1.
nu=0.25

rr =np.linspace(0.00001,10.,1000)

kernel = "HS-3DT0-H"
elas_prop = np.array([2*G*(1+nu), nu])
eta=3.0
max_leaf_size = 32
eps_aca = 1.0e-4

h = BEMatrix(kernel, coor, conn, elas_prop, max_leaf_size, eta, eps_aca,n_openMP_threads=8)
# checking that the mesh is properly ordered: the normal of every element is +e_3
all_norms = h.get_element_normals().reshape((-1, 3))
print("element normals along e_3: min", all_norms[:,2].min(), "max", all_norms[:,2].max())
```

```{code-cell} ipython3
h.get_omp_threads()
```

```{code-cell} ipython3
h.shape
```

The crack faces are free of traction: the displacement discontinuities must cancel the traction due to the remote tension $\sigma_{33}^\infty=\sigma$. With the sign convention of BigWham (from version 2.0 on: $\Delta \mathbf{u} = \mathbf{u}^+ - \mathbf{u}^-$, the element normal $\mathbf{n}$ pointing from the $-$ face to the $+$ face, here $\mathbf{n}=\mathbf{e}_3$), the BEM matrix gives the traction $\boldsymbol{\sigma}\cdot\mathbf{n}$ induced by the displacement discontinuities, positive in tension: we solve $\mathbb{E}_H \cdot \Delta\mathbf{u} = -\boldsymbol{\sigma}^\infty\cdot\mathbf{n}$, i.e. $-\sigma$ for the normal component, here for $\sigma=1$. The opening is then positive.

The half-space kernels `HS-3DT0-*` use the same elements and local frames as the full-space `3DT0` kernels (from version 2.0 on; before, their local axes were along strike, dip and normal): the local components are $(s_1, s_2, n)$, $\mathbf{s}_1$ along the first edge of the triangle and $\mathbf{n} \propto (\mathbf{v}_2-\mathbf{v}_1)\times(\mathbf{v}_3-\mathbf{v}_1)$, here $\mathbf{e}_3$ for every element. The half space is $x_3 \le 0$, with a traction-free surface $x_3=0$.

```{code-cell} ipython3
# uniform remote tension sigma_33 = 1: traction-free faces, H.DD = -sigma.n (normal component -1)
f = np.zeros(h.shape_[0])
f[2::3]=-1

import time

### Estimate mat vect time
zt= time.process_time()
ze = time.time()
for i in range(20) :
    h.dot(f)
elapsed=(time.process_time()-zt)/20
print("matvect elapsed time",elapsed/8)
print("matvect elapsed time",(time.time()-ze)/20)
```

```{code-cell} ipython3
#h._getPattern()
h.plotPattern()
```

```{code-cell} ipython3
ilu = h.preconditioner("ilu") # we use an ILU decomposition of the near field (full blocks) for an efficient solution via gmres
```

```{code-cell} ipython3
# Solution via GMRES
d, info = bw.solve(h, f, method="gmres", M=ilu, rtol=1e-8)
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

plt.plot(r_col,w,'.r',label='analytical solution')
plt.plot(r_col,d_global[2::3],'.b',label='BEM solution')
plt.xlabel('r (m)')
plt.ylabel('width(r) ')
plt.legend()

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
np.linalg.norm(abs_err)/np.linalg.norm(w)
```

The relative $L_2$ norm of the difference between the numerical opening and Sneddon's solution for the infinite medium is about 3.2 %. It is the discretization error: with the same mesh, the full-space kernel `3DT0-H` gives an error of 3.18 %, and the half-space opening is larger than the full-space one by about 0.05 % only. At a depth of 10 radii, the effect of the free surface on the opening is small compared with the discretization error.

```{code-cell} ipython3
plt.plot(r_col,rel_err,'.b')
plt.xlabel('r (m)')
plt.ylabel('$| w_{num}-w_{true} | / w_{true}$ ')
```

```{code-cell} ipython3

```

```{code-cell} ipython3

```
