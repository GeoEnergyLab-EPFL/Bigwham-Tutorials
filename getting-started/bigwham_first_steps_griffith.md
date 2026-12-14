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

#  First Steps with BigWham 
## Solving the 2D Griffith crack problem 

Plane Elasticity problem 


In this notebook, we focus on the elasto-static problem of a straight fracture in an infinite isotropic medium under uniform remote tension.

We explore the different steps of the use of BigWham for the solution of crack problems in elasto-static in infinite media.

We first import the BigWham python interface `bigwham4py`, as well as a few other libraries.

```{code-cell} ipython3
# imports etc.
import sys
import os
import matplotlib.pyplot as plt # for plotting
import numpy as np

import bigwham4py as bw
from bigwham4py import BEMatrix

# we import the reference solution for the Griffith crack problem.
from bwtutorials.solutions.griffith_crack import width_griffith
```

We are interested in solving the elastic problem of a straigth crack $x_1 \in [-a,a]$ under remote uniform tension. The crack is aligned along the axis $\mathbf{e}_1$ with its normal being $\mathbf{e}_2$. 
The medium is considered infinite, with at infinity the following applied stress

$$
        \sigma_{11}^{\infty} = 0 \\
        \sigma_{22}^{\infty} =\sigma _{A} \\
        \sigma_{12}^{\infty} =0  \\
$$

while the crack is traction free, e.g. for $x_1 \in [-a,a]$ & $x_2=0$

$$
 \sigma_{22}(x_1,x_2=0) =t_2=  0 \\
 \sigma_{12}(x_1,x_2=0) =t_1 = 0 
 $$ 

By the principle of superposition, the displacement discontinuity of the crack must balance the tractions due to the far-field stress $t_i^\infty$, such that the total traction on the crack faces vanishes.

The crack has a unit normal $\mathbf{n}$ pointing from its bottom ($-$) face to its top ($+$) face: here $\mathbf{n}=\mathbf{e}_2$. The displacement discontinuity is defined as

 $$
 \Delta u_i = u_i^+ - u_i^-
 $$

such that it is positive in opening. The traction elasto-static boundary integral equation for such a problem in an infinite medium is then

 $$
        t_i(x_1) = t_i^{\infty}(x_1) + \int_{-a}^{a} H_{ij}(x_1,y_1)\, \Delta u_j(y_1) \text{ d} y_1
 $$

 where $t_i=\sigma_{ij} n_j$ is the traction vector on the crack plane (positive in tension), and $H_{ij}$ is the hyper-singular elastostatic kernel (dislocation dipole): the traction induced at $x_1$ by a unit displacement discontinuity at $y_1$ (the integral being understood in the sense of Hadamard's finite part).

```{note}
This is the sign convention of BigWham from version 2.0 on, for every kernel: $\Delta u_i = u_i^+ - u_i^-$, positive in opening. Versions 1.x used $d_i = u_i^- - u_i^+$ (positive in overlap), so the results of scripts written for BigWham 1.x change sign. The conventions are detailed in the BigWham documentation (`docs/kernel_conventions.md`).
```

```{warning}
BigWham returns the collocation BEM matrix $\mathbb{E}_H$ of this integral operator: $\mathbb{E}_H \cdot \Delta\mathbf{u}$ is the vector of tractions induced at the collocation points by the displacement discontinuities of the elements. The discretized BIE is thus

$$
        \mathbf{T} =  \mathbf{T}^\infty  + \mathbb{E}_H \cdot \Delta\mathbf{u}
$$

```

+++

## Discretization
In this first tutorial, we will solve the problem using piece-wise constant displacement discontinuity element. We first create a simple mesh for this problem - using a constant size for each element.
For simplicity, we take a crack of length 2, symmetrically with the origin.

Bigwham requires a 2D line mesh defined via two arrays. The first array contains the coordinates ($x_1,\,x_2$) of the vertex of the elements - we thus denote it as "coor" (its entries are typically float). The second array defines the "connectivity" of the mesh - for a 2D line mesh, each row consists of the number of the left and right vertex (where the number corresponds to the row of the coordinates array).

We use 20 elements for demonstration. There are thus 20+1=21 vertex.

```{code-cell} ipython3
nelts=20
a=1
coor1D = np.linspace(-a, a, nelts + 1)  # the list of x coordinates of the element vertex
coor = np.transpose(np.array([coor1D, coor1D * 0.0])) # the y coordinates is all zero.
conn = np.fromfunction(lambda i, j: i + j, (nelts, 2), dtype=np.int_) # the connectivity of the mesh is very simple 

plt.plot(coor[conn[:],0],coor[conn[:],1],'.-b')
plt.xlabel('x')
plt.xlabel('y')
plt.title('1D mesh of a plane-strain Griffith crack in [-1,1]')
```

We set the elastic properties of the medium. Note that bigwham's input are the Young's modulus $E$ and Poisson's ratio $\nu$.

```{code-cell} ipython3
G = 1.0                # shear modulus in [Pa]
nu = 0.25              # Poisson's ratio [-]
E = (2 * G) * (1 + nu) # Young's modulus [Pa]
elas_prop = np.array([E, nu]) # an array for the BigWham interface
```

With the mesh coordinates and connectivity in hand, and the elastic properties, we can initialize a hierarchical matrix object. 
Bigwham requires several additional information, notably  a string defining the type of element and elastic kernel to be used. For 2D elasto-static, to use S0 element (piece-wise constant displacement over the element), for the hyper-singular kernel the corresponding string value is "2DS0-H".

This 2D S0 element has its collocation point located at the center of the segment.

```{code-cell} ipython3
kernel_elt = "2DS0-H"  # 2D elastic P0 element (piece-wise constant displacement discontinuity for fracture)
```

Bigwham uses a hierarchical matrix approach in order to compress the otherwise densily populated matrix. This is particularly efficient as the size of the mesh increases. For such a "tiny" mesh of 20 elements, there is no need to compress the resulting matrix. Neverheless we discuss here the 3 parameters controlling the compression of hiearchical matrix.

$\eta$ (eta in the code) controls the geometrical clustering  of groups of points between near-field and far-field interaction. The far-field interaction will be approximated as low-rank matrices. Setting a value of 0 ensures that NO compression will be performed. Otherwise, a value of 2 or 3 is a good starting point for an optimal compression.

max_leaf_size controls of the minimum size of a near-field / dense block of points. A good practice is to not have this too low, as if eta is large, a large number of "small" dense blocks will be created. A minimum of 32 is good practice. If the size of the mesh increases, it is efficient to increase the max_leaf_size (up to 2**9 or 2**10).

Finally, $\epsilon_{ACA}$ (eps_aca in the code) controls the accuracy of the low-rank approximation (by the adaptive cross approximation algorithm). A value of 1e-4 is a good starting value.

```{code-cell} ipython3
eta = 0 #  here we ensure we do not compress at all (note eta can not be less than 0)
max_leaf_size=64 # the number of 'points' in the cluster tree at its finer/deeper level 
eps_aca = 1.e-4 # this parameter controls the accuracy of the compression of the admissible low-rank blocks (if any, here there wull be none as eta=0)
```

We can now instantiate a BigWham object - which here directly construct the collocation BEM hierarchical matrix of the elasto-static problem.

```{code-cell} ipython3
:tags: [scroll-output]

h = BEMatrix(kernel_elt, coor, conn, elas_prop, max_leaf_size, eta, eps_aca,n_openMP_threads=8)
```

We can get the coordinates of the collocation points. And replot the mesh and the collocation points location, which are indeed at the middle of each elements.

```{code-cell} ipython3
col_pts=h.getCollocationPoints()
col_pts[:,0]

plt.plot(coor[conn[:],0],coor[conn[:],1],'.-b')
plt.plot(col_pts[:,0],col_pts[:,1],'*r')
plt.xlabel('x')
plt.xlabel('y')
plt.title('1D mesh of a plane-strain Griffith crack in [-1,1]')
plt.legend(['nodes',' ','collocation points'])
```

We can also check the spatial dimension of the problem via the method getSpatialDimension()

```{code-cell} ipython3
h.getSpatialDimension()==2
```

and that here, because of the choice of $\eta=0$, no compression has been performed. The degree of compression is given as the ratio with respect to the otherwise dense matrix representation. It is therefore here equal to 1.0 - all the element of the matrix are stored/there is no compression. (a value of 1  indicates that we store the fully populated matrix.)

```{code-cell} ipython3
h.getCompression()==1.0
```

Let's now solve the Griffith problem. We need to set the loading vector. The crack faces are free of traction, so the displacement discontinuities must cancel the traction due to the tensile far-field stress. The discretized BIE therefore reads:

$$
     \mathbb{E}_H \cdot \Delta\mathbf{u} = -\mathbf{T}^{\infty}
$$

$\mathbf{T}^{\infty} = [T^\infty_1(\mathbf{x}^1),T^\infty_2(\mathbf{x}^1),...,T^\infty_1(\mathbf{x}^i),T^\infty_2(\mathbf{x}^i) ,....T^\infty_1(\mathbf{x}^N),T^\infty_2(\mathbf{x}^N)] $
is a vector containing the two traction components (shear, normal) at each collocation point. The unknown vector of displacement discontinuities is organized similarly. Here the normal of the elements is $\mathbf{n}=\mathbf{e}_2$, such that $T_2^{\infty}=\sigma_{22}^\infty$.

We solve for a unit value $\sigma_{22}^\infty=1$, such that
$$
     -\mathbf{T}^{\infty} = [0,-1,...,0,-1,....0,-1]
$$

```{code-cell} ipython3
tinf = np.zeros(h.shape[0])  # right-hand side: -T^inf
tinf[1::2] = -1.             # normal component: -sigma_22^inf
```

```{warning}
By default, BigWham uses a collocation method and piece-wise discontinuous element. It therefore expresses the discretized BIE in the local (orthonormal) system of each element: $\mathbf{s}_1(,\mathbf{s}_2),\mathbf{n}$ where $\mathbf{n} $ defines the element normal and $\mathbf{s}_1$ the tangent (in 2D, $\mathbf{s}_1,\mathbf{s}_2$ in 3D). Here the local system of coordinate is the same for all elements and corresponds to the global system of coordinates of the mesh - such that the tensile direction coincides here directly to the second coordinate in the stacked vectors. 
```

+++

We are now ready to solve the linear system. We do so using an iterative method (GMRES), with a preconditioner. A very good preconditioner can be constructed by taking an incomplete LU decomposition of the full blocks of the hierarchical matrix. The function `bw.solve` combines the two, and returns the solution together with information on the convergence of the solver.

```{code-cell} ipython3
d, info = bw.solve(h, tinf, method="gmres", M="ilu", rtol=1e-6)
print(f"converged: {info.converged}, GMRES iterations: {info.iterations}")
dd = d.reshape((-1, 2))  # (shear, normal) displacement discontinuity of each element
```

```{code-cell} ipython3
w_true=width_griffith(col_pts[:,0],a=1,sig=1,G=G,nu=nu)

plt.plot(col_pts[:,0], dd[:,1], "-*")
plt.plot(col_pts[:,0], w_true, "-+r") 
plt.title('width(x)')
```

## Increasing the number of elements in the mesh

In order to obtain a more accurate solution (and to start playing with the hierarchical matrix compression), we increase significantly the number of elements. From 20 elements, we now move to discretizing the crack with 1000 elements. To keep the computational cost tractable, we now use a value of 2 for $\eta$ (which controls the acceptability condition for low-rank approximation of "far-field" blocks).

```{code-cell} ipython3
nelts=1000
a=1
coor1D = np.linspace(-a, a, nelts + 1)  # the list of x coordinates of the element vertex
coor = np.transpose(np.array([coor1D, coor1D * 0.0])) # the y coordinates is all zero.
conn = np.fromfunction(lambda i, j: i + j, (nelts, 2), dtype=np.int_) # the connectivity of the mesh is very simple 

eta =2 # we will now compress the influence of "blocks" satisfying the admissibility condition with eta =2
h = BEMatrix(kernel_elt, coor, conn, elas_prop, max_leaf_size, eta, eps_aca)
```

The hierarchical matrix has now large low-rank blocks. Of course, the diagonal dominant blocks corresponds to near-field effects & are thus not compressed: these blocks are full. We can visualize the pattern of the hierarchical matrix using the plotPattern() method. 
The compression ratio is now 0.23, which means that the hierachical representation store only 23% of the otherwise dense matrix.

-- Note: internally, BigWham performs a re-ordering of the degree of freedoms when creating the hierarchical tree via geometrical clustering. This is "hidden" from the python users, all the input & outputs are set in the original ordering corresponding to the mesh used in Python.

```{code-cell} ipython3
h.plotPattern()
h.getCompression()
```

a compression of ~0.23 indicates that the hiearchical matrix occupy only 24% of the fully-populated matrix. We see that even for a relatively small problem like this one, the gain is very significant.

We can now similarly solve the problem. We use again an iterative solver - which is now mandatory as the hierarchical matrix object in BigWham has only a method to perform matrix-vector products. For optimal convergence, we use an incomplete LU decomposition of the full blocks (diagonal dominant - see above) of the matrix.

```{code-cell} ipython3
tinf = np.zeros(h.shape[0])
tinf[1::2] = -1.   # -sigma_22^inf

d, info = bw.solve(h, tinf, method="gmres", M="ilu", rtol=1e-6)
print(f"converged: {info.converged}, GMRES iterations: {info.iterations}")
dd = d.reshape((-1, 2))
```

Let's compute the true solution on this finer mesh, and plot the numerical results and the true solution ... the two are nearly undistinguihsable.

```{code-cell} ipython3
col_pts=h.getCollocationPoints()
w_true=width_griffith(col_pts[:,0],a=1,sig=1,G=G,nu=nu)

plt.plot(col_pts[:,0], dd[:,1], "-*")
plt.plot(col_pts[:,0], w_true, "-r") 
plt.xlabel('x')
plt.ylabel('Width')
plt.title(' Griffith crack Nelts=1000')
plt.legend(['numeric','True'])
```

We can better  visualize the difference between the true and numerical solution by plotting the difference - scaled by the true width at the crack center.

```{code-cell} ipython3
w_0=width_griffith(np.array([0.]),a=1,sig=1,G=G,nu=nu)
col_pts=h.getCollocationPoints()
w_true=width_griffith(col_pts[:,0],a=1,sig=1,G=G,nu=nu)


plt.plot(col_pts[:,0], (dd[:,1]- w_true)/w_0[0], "+r") 
plt.xlabel('x')
plt.ylabel('$[w_{num}(x_i)-w_{true}(x_i)]/w_{true}(0)$')
plt.title('Scaled error on the crack width')

err = np.abs(dd[:,1] - w_true) / w_0[0]
inner = np.abs(col_pts[:,0]) < 0.9
print(f"max scaled error: {err.max():.2e} (all elements), {err[inner].max():.2e} (|x| < 0.9 a)")
```

The largest error, about 1 % of the opening at the crack center, is on the elements at the crack tips; away from the tips ($|x_1|<0.9a$) it is about 0.1 %. The numerical accuracy is poorer close to the crack tips because of the $\sqrt{s}$ asymptote of linear elastic fracture mechanics near the tip. Specially designed square-root elements would be necessary to further drive the error down. A simple correction of the tip elements proposed by {cite}`RyNa85` is also very efficient: BigWham provides it as `h.with_tip_correction()`, which here reduces the error to 0.3 % on the tip elements and to 1e-6 away from them.

## References
```{bibliography}
:filter: docname in docnames
```
