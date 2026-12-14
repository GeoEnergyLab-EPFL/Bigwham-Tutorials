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

# Elastic field around a penny-shaped (radial) crack under uniform tension

3D axi-symmetric Elastic problem 

Displacements and stresses around a flat penny-shaped crack  $ r \in [0,a], \theta \in [0,2\pi] $ under pure tensile loading $\sigma$.

We test the computation of the displacement and stress at observation points by setting the solution of the collocation BEM to the analytical solution on the BE mesh.

+++

The crack displacement discontinuity is given  for $ r \in [0,a], \theta \in [0,2\pi]  $ as:

$\Delta u_z (r,\theta,z=0)= u_z (r,\theta,z=0^+)-u_z(r,\theta,z=0^-)=  \frac{8 \sigma}{ \pi E^\prime} \sqrt{a^2-r^2} =\frac{4 (1-\nu) \sigma}{\pi G} \sqrt{a^2-r^2}  $ 

$\Delta u_r (r,\theta,z=0)= \Delta u_\theta (r,\theta,z=0)= 0 $ 

where $E^\prime = E / (1-\nu^2) $ is the plane strain Young's modulus, $G = E/ (2(1+\nu)) $ the shear modulus, $E$ the Young's modulus and $\nu$ the Poisson's ratio.

```{code-cell} ipython3
import numpy as np
import matplotlib.pyplot as plt
import sys
import os

# # %% importing BigWham 
from bigwham4py import BEMatrix

# load the analytical solution 

from bwtutorials.solutions.penny_shaped_crack_uniform import displacement_tensile_penny_shaped,stresses_tensile_penny_shaped
```

```{code-cell} ipython3
#Elastic properties
G=1.
nu=0.15

rr =np.linspace(0.00001,10.,1000)
```

```{code-cell} ipython3
#%% mesh a circle with gmsh with a refinement in the center.
import pygmsh

center_res = 0.1
out_res = 0.1
Lx_ext = 1.

#   gmsh orders the vertices clockwise seen from +z (element normal -e_3):
#   below, we swap two vertices so that the normal of every element is +e_3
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
    

g_mesh.points.shape[1]
coor=g_mesh.points
conn=g_mesh.cells_dict['triangle']
swap_c = conn.copy()
swap_c[:,0]=conn[:,2]
swap_c[:,2]=conn[:,0]
conn=swap_c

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
h = BEMatrix(kernel, coor, conn, elas_prop, max_leaf_size, eta, eps_aca)
# checking that the mesh is properly ordered: the normal of every element is +e_3
all_norms = h.get_element_normals().reshape((-1, 3))
print("element normals along e_3: min", all_norms[:,2].min(), "max", all_norms[:,2].max())
```

## Stresses around a 3D penny-shaped crack under uniform remote tension

We set the displacement discontinuity of each element to the analytical opening at its collocation point. With the sign convention of BigWham (from version 2.0 on: $\Delta \mathbf{u} = \mathbf{u}^+ - \mathbf{u}^-$, the element normal $\mathbf{n}$ pointing from the $-$ face to the $+$ face, here $\mathbf{n}=\mathbf{e}_3$), an opening is a positive normal displacement discontinuity, in the local components $(s_1, s_2, n)$ of the elements. The stresses and displacements computed by BigWham are those induced by the crack: the remote stress is not included (here the analytical solutions are also the fields induced by the crack).

```{code-cell} ipython3
# collocation points - to compute analytical solutionm for width and then estimate stress & displacement at observations points
colpts=h.getCollocationPoints()
r_col = np.sqrt(colpts[:,0]**2+colpts[::,1]**2)
# Crack opening displacement discontinuity from analytical solution 
a=1
w = (4*(1-nu)/(G*np.pi))*np.sqrt(a**2-r_col**2)   
#  all DDs....
d = np.transpose([w*0.,w*0.,w])

# observation points
r_obs = rr
z_obs=0.6

obs_pts = np.transpose([r_obs , 0.*r_obs, r_obs*0.+z_obs])

sxx,syy,szz,sxy,sxz,syz  =stresses_tensile_penny_shaped(r_obs,r_obs*0,z_obs,a=1,sig=1,nu=nu,G=G)


# computation of stress observations from bigwham
import time
zt = time.process_time()
stress=h.compute_stresses(obs_pts,d)   # DD = u+ - u-, local components (s1, s2, n): the opening is positive
zt = time.process_time()
elapsed = (time.process_time() - zt) 
#print("number of active threads for Bigwham", h.get_omp_threads())
#print("elapsed time", elapsed)
```

```{code-cell} ipython3
import matplotlib.pyplot as plt

# evolution of szz along x at z=z_offset
plt.plot(r_obs,stress[:,2],'.')

plt.plot(r_obs,szz)
plt.legend(['BigWham','Analytical'])
plt.xlabel('$r$')
plt.ylabel(r'$\sigma_{33}$')

np.median(np.abs((szz-stress[:,2])/szz))
```

```{code-cell} ipython3
# evolution of srr=sxx along x at z=z_offset
plt.plot(r_obs,stress[:,0],'.')
plt.plot(r_obs,sxx)
plt.legend(['BigWham','Analytical'])
plt.xlabel('$r$')
plt.ylabel(r'$\sigma_{11}$')

np.median(np.abs((sxx-stress[:,0])/sxx))
```

```{code-cell} ipython3
# evolution of stt=s22 along x at z=z_offset
plt.plot(r_obs,stress[:,1],'.')   
plt.plot(r_obs,syy)          
plt.legend(['BigWham','Analytical'])
plt.xlabel('$r$')
plt.ylabel(r'$\sigma_{22}$')

np.median(np.abs((syy-stress[:,1])/syy))
```

```{code-cell} ipython3
# evolution of srz=s13 along x at z=z_offset
plt.plot(r_obs,stress[:,4],'.')
plt.plot(r_obs,sxz)
plt.legend(['BigWham','Analytical'])
plt.xlabel('$r$')
plt.ylabel(r'$\sigma_{13}$')

np.median(np.abs((sxz-stress[:,4])/sxz))
```

```{code-cell} ipython3
# evolution of srt=s12 along x at z=z_offset
plt.plot(r_obs,stress[:,3],'.')
plt.plot(r_obs,sxy)
plt.legend(['BigWham','Analytical'])
plt.xlabel('$r$')
plt.ylabel(r'$\sigma_{12}$')

np.median(np.abs((sxy-stress[:,3])))
```

```{code-cell} ipython3
# evolution of stz=s23 along x at z=z_offset
plt.plot(r_obs,stress[:,5],'.')
plt.plot(r_obs,syz)
plt.legend(['BigWham','Analytical'])
plt.xlabel('$r$')
plt.ylabel(r'$\sigma_{23}$')

np.median(np.abs((syz-stress[:,5])))
```

For the observation points along $x_1$ at $z=0.6a$, the median relative error of the normal stresses is about 0.45 %; the shear stresses $\sigma_{12}$ and $\sigma_{23}$ vanish on this line ($x_2=0$): we print the median of their absolute value, about $10^{-9}$.

## Displacements around a 3D penny-shaped crack under uniform remote tension

```{code-cell} ipython3
# displacements
u_x,u_y,u_z=displacement_tensile_penny_shaped(rr,0.*rr,z_obs,a=1,sig=1,nu=nu,G=G)

# via collocation bem
disp=h.compute_displacements(obs_pts,d)
```

```{code-cell} ipython3
plt.plot(r_obs,disp[:,0],'.')
plt.plot(r_obs,u_x)
plt.legend(['BigWham','Analytical'])
plt.xlabel('$r$')
plt.ylabel('$u_{1}$')
np.median(np.abs((u_x-disp[:,0])/u_x))
```

```{code-cell} ipython3
plt.plot(r_obs,disp[:,2],'.')
plt.plot(r_obs,u_z)
plt.legend(['BigWham','Analytical'])
plt.xlabel('$r$')
plt.ylabel('$u_{3}$')

np.median(np.abs((u_z-disp[:,2])/u_z))
```

#### Displacement along another line @ z=0.1

```{code-cell} ipython3
# displacements along another line 
obs_pts_2 =  np.transpose([1.*r_obs+1.3 , 0.*r_obs+0.02,0.1+ 0*r_obs])
u_x,u_y,u_z=displacement_tensile_penny_shaped(obs_pts_2[:,0],obs_pts_2[:,1],obs_pts_2[:,2],a=1,sig=1,nu=nu,G=G)

# via collocation bem
disp=h.compute_displacements(obs_pts_2,d)
```

```{code-cell} ipython3
plt.plot(r_obs,disp[:,0],'.')
plt.plot(r_obs,u_x)
plt.legend(['BigWham','Analytical'])
plt.xlabel('$r$')
plt.ylabel('$u_{1}$')

np.median(np.abs((u_x-disp[:,0])/u_x))
```

```{code-cell} ipython3
plt.plot(r_obs,disp[:,1],'.')
plt.plot(r_obs,u_y)
plt.legend(['BigWham','Analytical'])
plt.xlabel('$r$')
plt.ylabel('$u_{2}$')

np.median(np.abs((u_y-disp[:,1])/u_y))
```

```{code-cell} ipython3
plt.plot(r_obs,disp[:,2],'.')
plt.plot(r_obs,u_z)
plt.legend(['BigWham','Analytical'])
plt.xlabel('$r$')
plt.ylabel('$u_{3}$')

np.median(np.abs((u_z-disp[:,2])/u_z))
```

The median relative error of the displacements is about 0.45 % along both lines of observation points.
