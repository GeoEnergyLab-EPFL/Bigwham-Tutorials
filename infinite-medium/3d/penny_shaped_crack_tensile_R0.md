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

# Penny-shaped crack under uniform tension - solution on a cartesian mesh made of square elements 

3D Elastic problem 

Solution for the displacement discontinuity of a flat penny-shaped crack  $ r \in [0,a], \theta \in [0,2\pi] $ under pure tensile loading $\sigma$.

Solution of the hyper-singular traction collocation BEM via an iterative solver using Square/Rectangular elements. As a result the mesh is not strictly confirming to the crack front geometry.

We recall that the analytical solution for the  crack displacement discontinuity is given  for $ r \in [0,a], \theta \in [0,2\pi]  $ as:

$\Delta u_z (r,\theta,z=0)= u_z (r,\theta,z=0^+)-u_z(r,\theta,z=0^-)=  \frac{8 \sigma}{ \pi E^\prime} \sqrt{a^2-r^2} =\frac{4 (1-\nu) \sigma}{\pi G} \sqrt{a^2-r^2}  $ 

$\Delta u_r (r,\theta,z=0)= \Delta u_\theta (r,\theta,z=0)= 0 $ 

where $E^\prime = E / (1-\nu^2) $ is the plane strain Young's modulus, $G = E/ (2(1+\nu)) $ the shear modulus, $E$ the Young's modulus and $\nu$ the Poisson's ratio.

```{code-cell} ipython3
import numpy as np
import matplotlib.pyplot as plt
import sys
import os

# %% importing BigWham 
from bigwham4py import BEMatrix

# load the analytical solution 

from bwtutorials.solutions.penny_shaped_crack_uniform import width

#Elastic properties
G=1.
nu=0.15
```

We create a uniform Cartesian mesh - with square elements.

```{code-cell} ipython3
# we mesh the plan of the fracture with rectangles, the fracture is assumed here to be at z=0
# symmetric domain
L_x = 1
L_y = 1
# Square mesh - as PyFrac. 
n_x = 30 # number of elts in x direction
n_y = 30 # number of elts in y direction 
h_x = 2*L_x/n_x # elem size in x
h_y = 2*L_y/n_y  # elem size in y

x = np.linspace(-L_x - h_x / 2., L_x+h_x/2, n_x + 1)
y = np.linspace(-L_y - h_y / 2., L_y+h_y/2, n_y + 1)
xv, yv = np.meshgrid(x, y)  # coordinates of the vertex of each elements
a = np.resize(xv, ((n_x + 1) * (n_y + 1), 1))
b = np.resize(yv, ((n_x + 1) * (n_y + 1), 1))
vertex_coor_2d = np.reshape(np.stack((a, b), axis=-1), (len(a), 2))
NumberOfElts=n_x * n_y
conn = np.empty([NumberOfElts, 4], dtype=int)
k = 0
for j in range(0, n_y):
    for i in range(0, n_x):
        conn[k, 0] = (i + j * (n_x + 1))
        conn[k, 1] = (i + 1) + j * (n_x + 1)
        conn[k, 2] = i + 1 + (j + 1) * (n_x + 1)
        conn[k, 3] = i + (j + 1) * (n_x + 1)
        k=k+1

rr =np.linspace(0.00001,10.,1000)
nnodes = vertex_coor_2d[:,0].size
vertex_coor=np.zeros([vertex_coor_2d[:,1].size,3])
vertex_coor[:,0]=vertex_coor_2d[:,0]
vertex_coor[:,1]=vertex_coor_2d[:,1]
```

```{code-cell} ipython3
import matplotlib.pyplot as plt
from matplotlib import cm

r_v = np.sqrt(xv**2 + yv**2) 
Z = width(r_v,R=1,G=G,nu=nu) 

# Plot the surface
fig, ax = plt.subplots()
CS = ax.contour(xv, yv, Z)

ax.clabel(CS, inline=True, fontsize=10)
ax.set_title(' default with labels')
plt.gca().set_aspect('equal')
```

```{code-cell} ipython3
kernel = "3DR0-H"
elas_prop = np.array([2*G*(1+nu), nu])
eta=3.0
max_leaf_size = 64
eps_aca = 1.0e-5
h = BEMatrix(kernel, vertex_coor, conn, elas_prop, max_leaf_size, eta, eps_aca,n_openMP_threads=8)
```

# Computing tractions from imposed fracture width 

First we impose the solution of the fracture width (as function of radial distance). We ensure that the imposed width is zero for elements that are not within the radial fracture.

```{code-cell} ipython3
# compute real width
col_pts = h.getCollocationPoints()
rr_col_pts = np.sqrt(col_pts[:,0]**2+col_pts[:,1]**2)
width_c = np.nan_to_num(width(rr_col_pts,R=1,G=G,nu=nu))
true_dd =np.zeros(rr_col_pts.size*3)
true_dd[2::3]=width_c
```

We compute the corresponding traction via the dot product of the BEM matrix with the vector of imposed displacemennt discontinuity as H.dd

```{code-cell} ipython3
T = h.matvec(true_dd)

# Plot the normal traction imposed by such imposed dd 

plt.plot(rr_col_pts, T[2::3], ".")
plt.title('T_3(r)')
```

Let's get the traction for elements inside the crack - note that the shear stractions should be near zero, while the normal component should be close to 1.

```{code-cell} ipython3
# 
elt_in_crack=np.where(rr_col_pts<1.)[0]
# 
T1=T[0::3]
T2=T[1::3]
T3=T[2::3]
```

We verify that the normal induced traction inside the crack is close to 1 (median, mean and variance of T3 for all square elements inside the crack)

```{code-cell} ipython3
(np.median(T3[elt_in_crack]),np.mean(T3[elt_in_crack]),np.var(T3[elt_in_crack]) )
```

The shear component of the tractions must be zero everywhere for a planar crack. To check, we sum up the absolute value of all shear traction along $e_1$ and $e_2$. We do indeed get exactly zero:

```{code-cell} ipython3
(np.sum(np.abs(T1)),np.sum(np.abs(T2)))
```

Of course, because we model a circle with squares, the normal traction obtained near the fracture front is quite innacurate - but otherwise not bad inside the crack.

```{code-cell} ipython3
plt.plot(rr_col_pts[elt_in_crack], T3[elt_in_crack], ".")
plt.title('$T_3$(r)')
```

# Imposing tractions and solving for the corresponding width

+++

Here  we do not make any correction to the element that are 'cut' by the fracture front... We just impose that the width of the element outside the crack remain zero, while the normal traction inside the crack is set to unity (uniform loading). To solve such a problem, we restrict the unknowns to be the displacement discontinuities of the element inside the fracture.

```{code-cell} ipython3
T_imposed=np.zeros([3*n_x*n_y])
T_imposed[2::3][elt_in_crack]=1.   # we impose a unit normal loading

from scipy.sparse.linalg import gmres
from scipy.sparse.linalg import LinearOperator

# here we solve for the displacement discontinuity for element within the fracture - imposing that the displacement are zeros for element outside the crack.
# so we  solve for the reduced system - for the mode 1 component only here. 
T_imp=elt_in_crack*0.+1.0
dd_all = np.zeros([3*n_x*n_y])

def reduce_to_crack_mv(x):
    #
    dd_all[2::3][elt_in_crack]=x
    f_all = h.matvec(dd_all)
    return f_all[2::3][elt_in_crack]

n_u =elt_in_crack.size
A = LinearOperator((n_u,n_u), matvec=reduce_to_crack_mv)

hdiag= h.H_diag() #
diag_r_3=hdiag[2::3][elt_in_crack]
from scipy.sparse import diags

M_jacobi=diags(1./diag_r_3, dtype=np.float64)

d3 = gmres(A,T_imp,M=M_jacobi,rtol=1e-4)[0]
```

As expected, we observe an error in the width in the square elements cut by the fracture front. But the fracture width is otherwise following well the analytical solution. Note that the solution can be improved in the near - tip region by using a correction on the self-effect (first proposed by Ryder & Napier (1985), see also Peirce & Detournay (2008), Gordeliy & Detournay (2011)). We do not investigate this correction here, note that such a correction is implemented in PyFrac for example.

```{code-cell} ipython3
plt.plot(rr_col_pts[elt_in_crack], d3, ".")
plt.plot(rr_col_pts[elt_in_crack], width(rr_col_pts[elt_in_crack],G=G,nu=nu), ".r")
plt.legend(['BigWham','Analytical'])
plt.title('Fracture width w(r)')
```
