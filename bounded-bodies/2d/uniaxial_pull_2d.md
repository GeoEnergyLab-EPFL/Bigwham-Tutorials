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

# Uniaxial pull of a rectangle

Plane Elastic problem

+++

Uni-axial pull in the direction $\mathbf{e}_1$ of a rectangle of dimension $L_1 \times L_2$.

We use the hyper-singular kernel.

```{code-cell} ipython3
# %% importing BigWham 
import sys
import os
import numpy as np

import bigwham4py as bw
from bigwham4py import BEMatrix
```

```{code-cell} ipython3
#%% Elastic properties
G = 1.0
nu = 0.25
E = (2 * G) * (1 + nu)

# %% Mesh 
L1 = 1
L2 = 1
n1 = 10*1
n2= 10*1
nelts = n1*2 +n2*2

# clockwise: the body is on the right of each segment, the element normals point outward
coor1Dx = np.linspace(0, L1, n1+ 1)
coor1Dy = np.linspace(0, L2, n2+ 1)

coor =np.append(np.array([coor1Dy[0:]*0.0, coor1Dy[:] ]),np.array([coor1Dx[1:], coor1Dx[1:] * 0.0+L2]) ,axis=1)

coor = np.append(coor,np.array([np.flip(coor1Dy)[1:-1]*0.+L1,np.flip(coor1Dy)[1:-1]]),axis=1)
coor = np.append(coor,(np.array([np.flip(coor1Dx[1:]), np.flip(coor1Dx[1:]) * 0.0])),axis=1)

coor = np.transpose(coor)

conn = np.fromfunction(lambda i, j: i + j, (nelts-1, 2), dtype=np.int_)
conn = np.append(conn,np.array([[nelts-1,0]]),axis=0)
```

```{code-cell} ipython3
kernel = "2DS0-H"
elas_prop = np.array([E, nu])
eta=3.0
max_leaf_size = 64
eps_aca = 1.0e-4
h = BEMatrix(kernel, coor, conn, elas_prop, max_leaf_size, eta, eps_aca)

colpts=h.getCollocationPoints()

my_colPts = np.asarray([ np.mean(coor[conn[e]],axis=0) for e in range(nelts)  ])
np.sum(my_colPts==colpts)==nelts*2
```

```{code-cell} ipython3
# plot mesh + collocation points location
import matplotlib.pyplot as plt

for e in range(nelts):
    plt.plot(coor[conn[e],0],coor[conn[e],1])

plt.plot(colpts[:,0],colpts[:,1],'.k')
#plt.plot(my_colPts[:,0],my_colPts[:,1],'.r')
```

```{code-cell} ipython3
h.getCompression()#
#h.plotPattern()
```

```{code-cell} ipython3
# boundary conditions
#  
# traction on left + right sides, free on top & bottom sides
left_pts=np.where(colpts[:,0]==0.)[0]
right_pts=np.where(colpts[:,0]==L1)[0]
bot_pts = np.where(colpts[:,1]==0.)[0]
top_pts = np.where(colpts[:,1]==L2)[0]
```

```{code-cell} ipython3
tractions_g = np.zeros(2*nelts)
tractions_g[right_pts*2]=1.0  # pull along x1 (-> corresponds to local normal dof for right side)
tractions_g[left_pts*2]=-1.0  # pull along x1 (-> corresponds to localnormal dof for left side)

tractions=h.convert_to_local(tractions_g)
d, info = bw.solve(h, tractions, method="gmres", M="ilu", rtol=1e-6, maxiter=500, restart=500)
print(f"converged: {info.converged}, GMRES iterations: {info.iterations}")
dd_global = h.convert_to_global(d).reshape((-1, 2))

# plot displacement w.r. to the mean (to get rif of rigit body motion)
m1=np.mean(dd_global[:,0])
m2=np.mean(dd_global[:,1])
```

```{code-cell} ipython3
# plot of u_1 for left and right sides  along y ...
plt.plot(colpts[left_pts,1],dd_global[left_pts,0]-m1)
plt.plot(colpts[right_pts,1],dd_global[right_pts,0]-m1,'.-')
```

```{code-cell} ipython3
# be careful must take 1/2 of dd for the real displacement ! 
L1/E 
np.mean(dd_global[left_pts,0]-m1)
rel_error=np.abs(L1/E-np.median(dd_global[left_pts,0]-m1))/(L1/E)
print("Analytical u_x (left)",(L1/E))
print("num u_x (left)",np.median(dd_global[left_pts,0]-m1))

print('relative error ',rel_error)
```

```{warning}
The comparison above does not hold: the relative error is 54 % on $u_1$ (and 136 % on $u_2$ below), with BigWham 2.0 as with the versions 1.x. The vector `dd_global` is the displacement discontinuity of the boundary elements, $\Delta\mathbf{u}=\mathbf{u}^+-\mathbf{u}^-$, the $+$ side being outside the body (the element normals point outward) and the $-$ side inside: it is not the displacement $\mathbf{u}^-$ of the body, nor twice it, because the displacement field of the layer of displacement discontinuities outside the body, $\mathbf{u}^+$, does not vanish. The solution of the problem is the field of this layer inside the body, which can be computed at points inside the body with `h.compute_displacements` and `h.compute_stresses`.
```

```{code-cell} ipython3
# plot of u_2 along y for left and right sides (poisson's effect)
plt.plot(colpts[left_pts,1],dd_global[left_pts,1]-m2)
plt.plot(colpts[right_pts,1],dd_global[right_pts,1]-m2,'.-')
# max u_y at top of both sides :
L1/E/2 * nu
```

```{code-cell} ipython3
1-np.max(dd_global[left_pts,1]-m2)/(L1/E/2 * nu)
```

```{code-cell} ipython3
# plot of u_2 along e1 for top and bottom sides 
plt.plot(colpts[bot_pts,0],dd_global[bot_pts,1]-m2)
plt.plot(colpts[top_pts,0],dd_global[top_pts,1]-m2)

print('true u_y (top) ',(L1/E/2 * nu))
print('num median',np.median(dd_global[top_pts,1]-m2))
print('num median',np.max(dd_global[top_pts,1]-m2))

print('rel error median',np.abs(np.median(dd_global[top_pts,1]-m2)-(L1/E/2 * nu))/((L1/E/2 * nu)) )#  median relative error 
```

```{code-cell} ipython3
# plot of u_1 along e1 for top and bottom sides 
plt.plot(colpts[bot_pts,0],dd_global[bot_pts,0]-m1)
plt.plot(colpts[top_pts,0],dd_global[top_pts,0]-m1)
```

```{code-cell} ipython3
#bot_pts
#dd_global[bot_pts,0]-m1
```

```{code-cell} ipython3
(coor.shape[0]==2 or coor.shape[0] ==160 )
```

```{code-cell} ipython3
coor.shape[0] ==160
```
