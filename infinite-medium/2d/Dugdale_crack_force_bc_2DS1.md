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

# 2D BCSD Crack inverse problem example (2DS1)

+++

Instead of just one collocation point per element like in the case of the 2DS0-H kernel, the 2DS1-H kernel (linear displacement discontinuity over each segment) has 2 collocation points.

As before, we use the sign convention of BigWham (version 2.0 on): the displacement discontinuity $\Delta u_i = u_i^+ - u_i^-$ is positive in opening (the crack has the normal $\mathbf{n}=\mathbf{e}_2$), and tractions are positive in tension. The faces are free of traction for $|x| < a$ and carry the cohesive (tensile) traction $\tau_F$ for $a < |x| \leq c$, so that the traction induced by the displacement discontinuity, $\mathbb{E}_H \cdot \Delta\mathbf{u}$, which balances the remote tension $\sigma_A$, is prescribed as follows,
$$
t(x) =
    \begin{cases}
        -\sigma_A & \text{if } |x| \leq a\\
        \tau_F-\sigma_A & \text{if } a < |x| \leq c
    \end{cases}
$$

Then, the analytical displacement solution (opening) for the BCSD crack is given as seen in {cite}`Weer96`, 
$$
\Delta u_n(x) = {2 (1-\nu) \tau_F \over \pi G} \{ a \ln \big| {\sqrt{c^2 - a^2} + \sqrt{c^2 - x^2} \over \sqrt{c^2 - a^2} - \sqrt{c^2 - x^2}} \big| - x \ln \big| {x\sqrt{c^2 - a^2} + a\sqrt{c^2 - x^2} \over x\sqrt{c^2 - a^2} - a\sqrt{c^2 - x^2}} \big| \}
$$

```{code-cell} ipython3
import numpy as np
import sys
import os
np.set_printoptions(precision=5, suppress=True)
import matplotlib.pyplot as plt
from matplotlib import ticker, cm, colors
from scipy.sparse.linalg import gmres

%matplotlib inline
# %config InlineBackend.figure_format = 'retina'
plt.rcParams['figure.figsize'] = [3.5, 3.5]
plt.rcParams['font.size'] = 12
#plt.rcParams['text.usetex']=True
plt.rcParams["savefig.bbox"] = "tight"

plt.rcParams["savefig.pad_inches"] = 0.1
plt.rcParams["savefig.dpi"] = 100
#plt.rcParams["text.latex.preamble"] =r'\usepackage{amsmath}'+ r'\usepackage{amssymb}' + r'\usepackage{accents}'+ r'\usepackage{bm}'+ r'\boldmath'+ r'\renewcommand{\v}[1]{\boldsymbol{{#1}}}'+ r'\DeclareRobustCommand{\sot}[1]{\boldsymbol{{#1}}}'

norm1 = lambda a : np.linalg.norm(a, axis=1)
norm = lambda a : np.linalg.norm(a)

from bigwham4py import BEMatrix  # linear operator file
```

```{code-cell} ipython3
G = 1.0
nu = 0.25
E = (2 * G) * (1 + nu)
alpha = 1 - nu

tau_F = 1.0
sigma_A = (2 * tau_F)/3

ct_pressure = - sigma_A
pz_pressure = tau_F - sigma_A

pre_fac = - 2 * ((alpha*tau_F) / (np.pi*G))

a = 1.0
pz_fac = 1 / (np.cos((np.pi*sigma_A)/(2*tau_F)))
c = 2*a

def dugdale_opening(x):
    """Analytical opening of the Dugdale crack (Weertman 1996), positive in opening.
    At |x| = a the formula is of the form 0/0: we use its limit, 4 (1-nu) tau_F a ln(c/a) / (pi G)."""
    x = np.asarray(x, dtype=float)
    pzl2 = np.sqrt(c**2 - a**2)
    w = np.full(x.shape, -2 * pre_fac * a * np.log(c / a))   # value at |x| = a
    away = ~np.isclose(np.abs(x), a)
    xa = x[away]
    ctzl2 = np.sqrt(np.maximum(c**2 - xa**2, 0.))
    w[away] = pre_fac * (xa*np.log(np.abs((xa*pzl2 + a*ctzl2)/(xa*pzl2 - a*ctzl2))) - a*np.log(np.abs((pzl2 + ctzl2)/(pzl2 - ctzl2))))
    return w

#plastic zone formula
#pz_fac_2 = 1 + 2*pz_fac*np.sin((np.pi*sigma_A)/(4*tau_F))**2
#c_2 = a*pz_fac_2

# Mesh
nelts = 100
coor1D = np.linspace(-c, c, nelts + 1)
coor = np.transpose(np.array([coor1D, coor1D * 0.0]))
conn = np.fromfunction(lambda i, j: i + j, (nelts, 2), dtype=np.int_)

# H-matrix parameters
max_leaf_size = 100
eta = 3.
eps_aca = 1.e-4

# Hmatrix
kernel = "2DS1-H"
elas_prop = np.array([E, nu])
hmat = BEMatrix(kernel, coor, conn, elas_prop, max_leaf_size, eta, eps_aca)

col_pts = hmat.getMeshCollocationPoints()
```

```{code-cell} ipython3
trac = np.zeros(col_pts.shape)
trac[:, 1] = ct_pressure
for i in range(len(trac)):
    if abs(col_pts[i][0])>=a:
        trac[i][1] = pz_pressure
#print(trac)

u, info = gmres(hmat, hmat.convert_to_local(trac.flatten()))
dd_calc = hmat.convert_to_global(u)
```

```{code-cell} ipython3
plt.figure()
plt.plot(col_pts[:, 0], trac[:, 1], color='r')
plt.title("Traction BCs")
plt.xlabel("Position along crack")
plt.ylabel("Traction")
print("Pressure between x = -", a , " and +", a , "is = ", ct_pressure)
print("Pressure between |x| = ", a , " and ", c , " is = ", pz_pressure)
```

```{code-cell} ipython3
print("GMRES info:", info)
dd_calc_norm = dd_calc/(-a*pre_fac)  # opening scaled by 2 (1-nu) tau_F a / (pi G)
nodes = coor[conn].reshape(-1, 2)    # the 2DS1-H unknowns are the DD at the two nodes of each element
plt.figure()
plt.plot(nodes[:, 0], dd_calc_norm.reshape(-1, 2)[:, 1], ".")

plt.title("Displacement solution")
plt.xlabel("Position along crack")
plt.ylabel("Displacement")
```

```{code-cell} ipython3
nelts_array = [10**i for i in range(1, 5)]   # from 10 elements: with one element, both nodes are at the crack ends (zero opening)
rel_err_array = []

for nelts in nelts_array:
    # Mesh
    coor1D = np.linspace(-c, c, nelts + 1)
    coor = np.transpose(np.array([coor1D, coor1D * 0.0]))
    conn = np.fromfunction(lambda i, j: i + j, (nelts, 2), dtype=np.int_)

    # H-matrix parameters
    max_leaf_size = 100
    eta = 3.
    eps_aca = 1.e-4

    # Hmatrix
    kernel = "2DS1-H"
    elas_prop = np.array([E, nu])
    hmat = BEMatrix(kernel, coor, conn, elas_prop, max_leaf_size, eta, eps_aca)

    col_pts = hmat.getMeshCollocationPoints()

    trac = np.zeros(col_pts.shape)
    trac[:, 1] = ct_pressure
    for i in range(len(trac)):
        if abs(col_pts[i][0])>=a:
            trac[i][1] = pz_pressure
    #print(trac)

    u, info = gmres(hmat, hmat.convert_to_local(trac.flatten()))
    dd_calc = hmat.convert_to_global(u)

    dd_calc_norm = dd_calc/(-a*pre_fac)

    # analytical opening at the nodes (the 2DS1-H unknowns are nodal)
    nodes = coor[conn].reshape(-1, 2)
    dd = np.zeros(nodes.shape)
    dd[:, 1] = dugdale_opening(nodes[:, 0])

    rel_err = np.linalg.norm(dd_calc - dd.flatten()) / np.linalg.norm(dd)  # dd: analytical opening
    print("L2 Rel error {}".format(rel_err))
    rel_err_array.append(rel_err)

    '''
    info
    dd_calc_norm = dd_calc/(-a*pre_fac)
    plt.figure()
    #plt.plot(np.linalg.norm(col_pts, axis=1), dd_calc.reshape(-1, 2), ".k")
    plt.plot(col_pts[:, 0], dd_calc_norm.reshape(-1, 2)[:, 1], ".")
    plt.plot(col_pts[:, 0], dd.reshape(-1, 2)[:, 1], ".")
    #plt.ylim([-0.01, 0.01])
    '''
```

```{code-cell} ipython3
h_array = [1/nelts for nelts in nelts_array]

plt.figure()
plt.plot(h_array, rel_err_array)
plt.title("Relative error vs h")
plt.xlabel("h")
plt.ylabel("L2 relative error")
#saves fig - remember to remove
#plt.savefig('rel_err_h.png', dpi=100, bbox_inches='tight')
plt.show()
```

```{code-cell} ipython3
plt.figure()
plt.plot(h_array, rel_err_array)
plt.title("Log10 of relative error")
plt.xlabel("nelts")
plt.ylabel("L2 relative error")
plt.yscale('log')
plt.xscale('log')
#saves fig - remember to remove
#plt.savefig('log_rel_err_h.png', dpi=100, bbox_inches='tight')
plt.show()
```

```{code-cell} ipython3
print(h_array)
print(rel_err_array)

log_h = np.log(np.asarray(h_array)[1:])           # fit from 100 elements on
log_rel_array = np.log(np.asarray(rel_err_array)[1:])

m, b_fit = np.polyfit(log_h, log_rel_array, 1)   # (not c: the cohesive zone length)

print(m)
print(b_fit)
```

The relative error on the opening, $\|\Delta\mathbf{u}-\Delta\mathbf{u}^{\text{analytical}}\|_2 / \|\Delta\mathbf{u}^{\text{analytical}}\|_2$, the analytical opening being evaluated at the nodes of the elements (the 2DS1-H unknowns are nodal), decreases roughly as $h$ (fitted slope 0.88 from 100 elements on): $2.5 \times 10^{-2}$ with 10 elements, $1.8 \times 10^{-3}$ with 100 elements, $1.7 \times 10^{-4}$ with 1000 elements and $3.0 \times 10^{-5}$ with $10^4$ elements. Here $c=2a$, so that $|x|=a$ falls on a node for 100 elements and more: no element straddles the jump of the prescribed traction.

```{code-cell} ipython3
plt.figure()
plt.plot(h_array, rel_err_array, "*-")
plt.plot(h_array, 0.5*np.array(h_array) ** (m) , "--")
plt.title("Log10 of relative error in h")
plt.xlabel("h")
plt.ylabel("L2 relative error")
plt.yscale('log',base=10)
plt.xscale('log',base=10)
#saves fig - remember to remove
# plt.savefig('log2_rel_err_h.png', dpi=100, bbox_inches='tight')
# plt.show()
```

```{code-cell} ipython3

```

## References
```{bibliography}
:filter: docname in docnames
```
