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

# Blade (rectangular) crack under uniform tension - displacement discontinuity solution

3D Elastic problem - we use triangular elements. 

For a rectangukar crack $(-L,L)\times (-h,h) $ of sufficient half-length L (along $x_1$) compared to its half-height h (along $x_2$), we expect a local plane-strain relation at the middle cross-section.

The analytical solution for the  crack displacement discontinuity for a plane-strain - uniformly loaded crack under tension : $t_1=t_2=0,\,t_3 = \sigma $

$\Delta u_{x_3} (x_2,x_1=0)=\frac{4 \sigma}{  E^\prime} \sqrt{h^2-x_2^2} =\frac{2 (1-\nu) \sigma}{ G} \sqrt{h^2-x_2^2}  $ 

$\Delta u_{x_1} (x_2,x_1=0)= \Delta u_{x_2} (x_2,x_1=0)= 0 $ 

where $E^\prime = E / (1-\nu^2) $ is the plane strain Young's modulus, $G = E/ (2(1+\nu)) $ the shear modulus, $E$ the Young's modulus and $\nu$ the Poisson's ratio.

```{code-cell} ipython3
import numpy as np
import matplotlib.pyplot as plt
import sys
import os

# %% importing BigWham 

import bigwham4py as bw
from bigwham4py import BEMatrix

# load the analytical solution 
from bwtutorials.solutions.penny_shaped_crack_uniform import width
```

```{code-cell} ipython3
#Elastic properties
G=1.
nu=0.15
```

```{code-cell} ipython3
#  Unstructed mesh of a rectangle - with aspect ratio 1 / 5
import gmsh
L=5
h=1
res_1 = 0.2
res_c = 0.1

# gmsh Python API (built-in "geo" kernel): the rectangle (-L,L) x (-h,h) in the plane z=0,
# element size res_1 at the corners and res_c at the middle of the long sides (x_1=0)
gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)   # quiet
gmsh.model.add("blade")
geo = gmsh.model.geo
pts = [geo.addPoint(x, y, 0.0, size) for x, y, size in
       [(-L, -h, res_1), (0., -h, res_c), (L, -h, res_1), (L, h, res_1), (0., h, res_c), (-L, h, res_1)]]
lines = [geo.addLine(pts[k], pts[(k + 1) % 6]) for k in range(6)]
geo.addPlaneSurface([geo.addCurveLoop(lines)])
geo.synchronize()
gmsh.option.setNumber("Mesh.Algorithm", 2)
gmsh.model.mesh.generate(2)
node_tags, xyz, _ = gmsh.model.mesh.getNodes()
_, tri_nodes = gmsh.model.mesh.getElementsByType(2)   # 3-node triangles
gmsh.finalize()

# BigWham arrays: coordinates (n_nodes, 3) and connectivity by node index (from the gmsh node tags)
index = np.zeros(node_tags.max() + 1, dtype=np.int64)
index[node_tags] = np.arange(len(node_tags))
coor = xyz.reshape(-1, 3)
conn = index[tri_nodes].reshape(-1, 3)
# the boundary loop is counterclockwise seen from +z: gmsh orders the vertices counterclockwise,
# the element normals are +e_3, no vertex swap is needed (checked below with get_element_normals)
print("number of elements:", conn.shape[0])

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
eps_aca = 1.0e-5
Eh = BEMatrix(kernel, coor, conn, elas_prop, max_leaf_size, eta, eps_aca,n_openMP_threads=16)
# checking the orientation of the mesh: the normal of every element is +e_3
all_norms = Eh.get_element_normals().reshape((-1, 3))
print("element normals along e_3: min", all_norms[:,2].min(), "max", all_norms[:,2].max())
```

```{code-cell} ipython3
Eh.plotPattern()
```

The crack faces are free of traction: the displacement discontinuities must cancel the traction due to the remote tension $\sigma_{33}^\infty=\sigma$. With the sign convention of BigWham (from version 2.0 on: $\Delta \mathbf{u} = \mathbf{u}^+ - \mathbf{u}^-$, the element normal $\mathbf{n}$ pointing from the $-$ face to the $+$ face, here $\mathbf{n}=\mathbf{e}_3$), the BEM matrix gives the traction $\boldsymbol{\sigma}\cdot\mathbf{n}$ induced by the displacement discontinuities, positive in tension: we solve $\mathbb{E}_H \cdot \Delta\mathbf{u} = -\boldsymbol{\sigma}^\infty\cdot\mathbf{n}$, i.e. $-\sigma$ for the normal component, here for $\sigma=1$. The opening is then positive.

```{code-cell} ipython3
# uniform remote tension of unit intensity, traction-free crack faces: H.DD = -sigma.n (normal component -1)
f = np.zeros(Eh.shape_[0])
f[2::3]=-1

# iterative solver solution: gmres with an ILU decomposition of the near field (full blocks) as preconditioner
d, info = bw.solve(Eh, f, method="gmres", M="ilu", rtol=1e-6)
print(f"converged: {info.converged}, GMRES iterations: {info.iterations}")
d_global=Eh.convert_to_global(d)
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

We compare the width profile along $x_2$ in the center part of the blade $|x_1|<2.5$, where it should be following the 2D griffith uniform tension solution.

```{code-cell} ipython3
# collocation points - to compute analytical solutionm for width and then estimate stress & displacement at observations points
colpts=Eh.getCollocationPoints()
y_col = np.sort(colpts[:,1])
# Crack opening displacement discontinuity from analytical solution 
w = (2*(1-nu)/(G))*np.sqrt(h**2-y_col**2)   
w_ns = (2*(1-nu)/(G))*np.sqrt(h**2-colpts[:,1]**2)   

middle=np.argwhere(np.abs(colpts[:,0])<2.5).flatten()

plt.plot(colpts[:,1][middle],d_global[2::3][middle],'.')

plt.plot(y_col,w)
plt.xlabel('y (m)')
plt.ylabel('width($x_2$) for $|x_1|<2.5$ ')
plt.legend(['BigWham','2D Griffith'])
plt.title('Blade like crack - width profile along minor axis in the center part')
abs_err =np.abs(w_ns-d_global[2::3]) 
rel_err =np.abs(w_ns-d_global[2::3])/w
```

```{code-cell} ipython3
plt.plot(colpts[:,1][middle],abs_err[middle],'.b')
plt.xlabel('y (m)')
plt.ylabel(r'$\| w_{num}-w_{true} \|$ ')
plt.title(' Absolute difference for $|x_1|<2.5$')

plt.yscale("log")
```

```{code-cell} ipython3
# L2 norm of the error     $\|| w_{true}(r_i)-w_{num}(r_i)\||_2  / \||  w_{true}(r_i)\|
np.linalg.norm(abs_err[middle])/np.linalg.norm(w_ns[middle])
```

In the central part of the blade ($|x_1|<2.5$), the relative $L_2$ norm of the difference between the numerical opening and the plane-strain (2D Griffith) opening is about 2.6 %. This difference contains both the discretization error and the departure from plane strain of a crack of finite aspect ratio (here 5).
