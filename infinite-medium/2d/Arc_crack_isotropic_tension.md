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

# Arc crack under remote uniform isotropic tension

Plane Elastic problem

We consider a circular arc crack in a 2D plane-strain infinite uniform isotropic solid, undergoing deformation due to an isotropic tensile loading applied at infinity. Such a loading does not result in any local shear traction. Indeed, as $\boldsymbol{\sigma}=\boldsymbol{I}$, the local traction vector 
along the crack is along the local normal $\boldsymbol{T}=\boldsymbol{n}$. However, because the crack is non-planar, some induced shear traction by crack opening must be released, this results in some shear slip along the arc crack. Such a problem contains therefore both mode I (tensile) and mode II (shear) component, and is therefore a good verification test. 

The solution can be found in {cite}`Piva82`. We code here the solution for the simpler case of an uniform media: i) for the profile of shear and normal displacement discontinuity (as function of polar angle) and ii) the mode I & II stress intensity factor.

```{code-cell} ipython3
import numpy as np

# analytical solution from PIVA 1982

def ArcCrackIsotropicTension_dd(phi,theta,Ep=1,R=1,p=1):
    aux = -4*np.sqrt(2.)/Ep
    f = aux*R*np.exp(-0.5j*(2*theta+phi))*(-np.exp(1j*theta)+np.exp(1j*phi))*(-1+np.exp(1j*(theta+phi)))*np.emath.sqrt(1./(np.cos(phi)-np.cos(theta)))/(-3+np.cos(theta))
    return np.real(f),np.imag(f)

def ArcCrackIsotropicTension_SIF(theta,R=1,p=1):
    KI=p*np.emath.sqrt(np.pi*R*np.sin(theta))*np.cos(theta/2)/(1+np.sin(theta/2)**2)
    KII=np.abs(p*np.emath.sqrt(np.pi*R*np.sin(theta))*np.sin(theta/2)/(1+np.sin(theta/2)**2))
    return KI,KII 
```

We write a function to create a regular mesh over an arc with a span anple $[-\theta,\theta]$. We settle here to test the solution for $\theta=145^\circ$ (this can be easily changed if desired).

```{code-cell} ipython3
# a function for the arc crack mesh
def ArcCrackMesh(theta,R=1,Ne=10):
    Angle = [-theta + (2*theta/Ne)*i for i in range(Ne+1)]
#  (* = Nbc+2*Nbt = Total Number of Elements per fracture,   for 2 crack tips per fracture *)
    coor = np.transpose(np.array((R*np.cos(Angle), R*np.sin(Angle))))
    conn = np.fromfunction(lambda i, j: i + j, (Ne, 2), dtype=np.int_) # the connectivity of the mesh is very simple 
    return coor,conn

# for plotting
import matplotlib.pyplot as plt

theta=145/180*np.pi
Nelts = 145 # we use 1 element for every 2 degree of arc
coor,conn=ArcCrackMesh(theta,R=1,Ne=Nelts)
plt.plot(coor[conn[:],0],coor[conn[:],1],'.-b')
plt.gca().set_aspect('equal')
# imports etc.
```

We now solve the problem for an unit isotropic tension using piece-wise constant element in 2d (kernel '2DS0-H'). We set the elastic properties to: $E=2.4,\,\nu=0.2$. We first create the BE matrix (using base value for the H-matrix approximation).

```{code-cell} ipython3
import bigwham4py as bw
from bigwham4py import BEMatrix

#elastic properties
nu = 0.2             # Poisson's ratio [-]
E =  2.4 # Young's modulus [Pa]
Ep = E/(1-nu**2)
elas_prop = np.array([E, nu]) # an array for the BigWham interface

# creation of H mat
kernel="2DS0-H"
h = BEMatrix(kernel,coor,conn,elas_prop,max_leaf_size=100,eta=3.,eps_aca=1.e-5)
```

We now apply the remote tensile loading. With the sign convention of BigWham (from version 2.0 on), the displacement discontinuity is $\Delta \boldsymbol{u} = \boldsymbol{u}^+ - \boldsymbol{u}^-$, where the normal $\boldsymbol{n}$ of each element points from its $-$ face to its $+$ face, and $\mathbb{E}_H \cdot \Delta \boldsymbol{u}$ is the traction $\boldsymbol{\sigma}\cdot\boldsymbol{n}$ induced on the elements. The crack faces being free of traction, the displacement discontinuities must cancel the traction $\boldsymbol{T}^\infty=\boldsymbol{\sigma}^\infty\cdot\boldsymbol{n}$ due to the remote stress: $\mathbb{E}_H \cdot \Delta \boldsymbol{u} = -\boldsymbol{T}^\infty$. For the isotropic tension $\boldsymbol{\sigma}^\infty=\boldsymbol{I}$, $\boldsymbol{T}^\infty=\boldsymbol{n}$ whatever the orientation of the elements: its local components (shear, normal) are $(0,1)$ on every element. (Here the elements go counter-clockwise along the arc, and their normal points towards the center of the circle, as `h.get_element_normals()` shows.)

We solve the linear system with GMRES (`bw.solve`), using an ILU of the full-blocks of the hierarchical matrix as pre-conditioner.

```{code-cell} ipython3
# isotropic unit tension load results in a uniform normal traction on all elements, (with zero shear)
Tinf=np.zeros(2*Nelts)
Tinf[1::2]=1
#
print("normal of the element at phi = 0:", h.get_element_normals().reshape((-1, 2))[Nelts//2])

d, info = bw.solve(h, -Tinf, method="gmres", M="ilu", rtol=1e-6)  # E_H . DD = -T^inf
print(f"converged: {info.converged}, GMRES iterations: {info.iterations}")
dd = d.reshape((-1, 2))  # (shear, normal) DD = u^+ - u^- of each element

# computing the analytical solution at the centroid of each element where DD are located for P0 element
col_pts=h.getCollocationPoints()
phi=np.arctan2(col_pts[:,1],col_pts[:,0])

(dn,ds)=ArcCrackIsotropicTension_dd(phi,theta,Ep=Ep,R=1,p=1)
```

```{code-cell} ipython3
plt.plot(phi,dd[:,1],'.-')
plt.plot(phi,dn,'-')

plt.xlabel(r'$\phi \in [-145^\circ, 145^\circ]$  ')
plt.ylabel('Fracture aperture  ')
plt.legend(['BigWham','Analytical '])
```

```{code-cell} ipython3
plt.plot(phi,dd[:,0],'.-')
plt.plot(phi,ds,'-')
plt.xlabel(r'$\phi \in [-145^\circ, 145^\circ]$  ')
plt.ylabel('Fracture shear displacement discontinuity (slip) ')
plt.legend(['BigWham','Analytical '])
```

We compute the L2 relative error, for both the opening and shear component of the fracture displacement discontinuity.

```{code-cell} ipython3
(np.linalg.norm(dn-dd[:,1])/np.linalg.norm(dn),np.linalg.norm(ds-dd[:,0])/np.linalg.norm(ds))
```

The relative $L_2$ error is about 0.8 % on the opening and 1.4 % on the slip, for this mesh of 145 piece-wise constant elements.

## Estimation of Stress Intensity Factors (SIF)

We can estimate the SIF at the tip assuming that the displacement of the tip element is following  LEFM asymptote: 
$$ \Delta u_i (x) = \dfrac{K_i}{E^\prime} \sqrt{32/\pi} \sqrt{x} $$ 

for $\ell-x \ll 1 $, where $\ell$ is the fracture length.
Such an evaluation is not great for piece-wise constant element, even when averaging the displacement of the 2 neighbouring tip element (as we do here).

<!---
$\Delta u_i (x)= (1/h) \int_0^h \dfrac{K_i}{E^\prime}  \sqrt{32/\pi} \sqrt{x}  d x$ such that 

$$K_i = \Delta u_i(h/2) * E' / (\sqrt{32/\pi} * 2/3 \sqrt{h} )$$ 
with $h$ the element size. 
--->

```{code-cell} ipython3
h_x=np.linalg.norm(coor[1]-coor[0])
# from integral of the asymptote over the last element
#K1_num = np.abs(dd[0,1])* Ep / (np.sqrt(32./np.pi)*(2/3)*np.sqrt(h_x))
#K2_num = np.abs(dd[0,0])* Ep / (np.sqrt(32./np.pi)*(2/3)*np.sqrt(h_x))

# from dd of the last element
K1_num = np.abs(dd[0,1])* Ep / (np.sqrt(32./np.pi)*np.sqrt(h_x/2))
K2_num = np.abs(dd[0,0])* Ep / (np.sqrt(32./np.pi)*np.sqrt(h_x/2))

# from average dd of the last 2 elements
K1_num = np.abs(0.5*(dd[0,1]+dd[1,1]))* Ep / (np.sqrt(32./np.pi)*np.sqrt(1*h_x))
K2_num = np.abs(0.5*(dd[0,0]+dd[1,0]))* Ep / (np.sqrt(32./np.pi)*np.sqrt(1*h_x))

(K1_ref,K2_ref)=ArcCrackIsotropicTension_SIF(theta)

print('K_I reference:',K1_ref, 'Num est.:' , K1_num)
print('K_II reference:',K2_ref, 'Num est.:' , K2_num)

print(['Relative error K_I:',np.abs(1-(K1_num/K1_ref)),'Relative error K_II:',np.abs(1-(K2_num/K2_ref))])
```

The relative error of this simple estimate is about 22 % on $K_I$ and 13 % on $K_{II}$.

## References
```{bibliography}
:filter: docname in docnames
```
