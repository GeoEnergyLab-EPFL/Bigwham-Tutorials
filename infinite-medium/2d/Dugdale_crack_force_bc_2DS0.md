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

# 2d BCSD Crack inverse problem (2DS0)

+++

We use the sign convention of BigWham (version 2.0 on): the displacement discontinuity $\Delta u_i = u_i^+ - u_i^-$ is positive in opening (the crack, on $-c \leq x \leq c$, has the normal $\mathbf{n}=\mathbf{e}_2$), and tractions are positive in tension. Under the remote tension $\sigma_A$, the faces of the crack are free of traction for $|x| < a$ and carry the cohesive (tensile) traction $\tau_F$ in the cohesive zone $a < |x| \leq c$. The traction induced by the displacement discontinuity, $\mathbb{E}_H \cdot \Delta\mathbf{u}$, is thus prescribed as follows,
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
with the cohesive zone length given by $c = a / \cos\left(\pi \sigma_A / (2 \tau_F)\right)$.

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
plt.rcParams['font.size'] = 15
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
sigma_A = (4*tau_F)/9

ct_pressure = - sigma_A
pz_pressure = tau_F - sigma_A

pre_fac = - 2 * ((alpha*tau_F) / (np.pi*G))

a = 1.0
pz_fac = 1 / (np.cos((np.pi*sigma_A)/(2*tau_F)))
c = a*pz_fac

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
kernel = "2DS0-H"
elas_prop = np.array([E, nu])
hmat = BEMatrix(kernel, coor, conn, elas_prop, max_leaf_size, eta, eps_aca,n_openMP_threads=8)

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

pzl2 = np.sqrt(c**2 - a**2)
x_pzl2 = col_pts[:, 0]*pzl2
ctzl2 = np.sqrt(c**2 - col_pts[:, 0]**2)
a_ctzl2 = a*ctzl2
dd =  np.zeros(col_pts.shape)
dd[:, 1] = -(col_pts[:, 0]*np.log(abs((x_pzl2 + a_ctzl2)/(x_pzl2 - a_ctzl2))) - a*np.log(abs((pzl2 + ctzl2)/(pzl2 - ctzl2))))

plt.figure()
plt.title("Displacement solution")
plt.xlabel("Position along crack")
plt.ylabel("Displacement")
#plt.plot(np.linalg.norm(col_pts, axis=1), dd_calc.reshape(-1, 2), ".k")
plt.plot(col_pts[:, 0], dd_calc_norm.reshape(-1, 2)[:, 1], ".")
plt.plot(col_pts[:, 0], dd.reshape(-1, 2)[:, 1])
plt.legend(["Numerical", "Analytical"])
#plt.ylim([-0.01, 0.01])

err_dd = np.abs(dd_calc_norm.reshape(-1, 2)[:, 1] - dd[:, 1])
print(f"max error on the opening / max opening: {err_dd.max() / dd[:, 1].max():.2e}")
print(f"L2 relative error on the opening: {np.linalg.norm(dd_calc_norm.reshape(-1, 2)[:, 1] - dd[:, 1]) / np.linalg.norm(dd[:, 1]):.2e}")
```

With 100 elements, the error on the opening is 2.9 % of the maximum opening, and 1.5 % in the $L_2$ norm.

```{code-cell} ipython3
nelts_array = [10**i for i in range(5)]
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
    kernel = "2DS0-H"
    elas_prop = np.array([E, nu])
    hmat = BEMatrix(kernel, coor, conn, elas_prop, max_leaf_size, eta, eps_aca,n_openMP_threads=8)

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

    dd = np.zeros(col_pts.shape)
    pzl2 = np.sqrt(c**2 - a**2)
    x_pzl2 = col_pts[:, 0]*pzl2
    ctzl2 = np.sqrt(c**2 - col_pts[:, 0]**2)
    a_ctzl2 = a*ctzl2

    dd[:, 1] = pre_fac * (col_pts[:, 0]*np.log(abs((x_pzl2 + a_ctzl2)/(x_pzl2 - a_ctzl2))) - a*np.log(abs((pzl2 + ctzl2)/(pzl2 - ctzl2))))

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

log_h = np.log(np.asarray(h_array)[2:])
log_rel_array = np.log(np.asarray(rel_err_array)[2:])

m, b_fit = np.polyfit(log_h, log_rel_array, 1)   # (not c: the cohesive zone length)

print(m)
print(b_fit)
```

The relative error on the opening, $\|\Delta\mathbf{u}-\Delta\mathbf{u}^{\text{analytical}}\|_2 / \|\Delta\mathbf{u}^{\text{analytical}}\|_2$, decreases from 0.88 with one element to $1.5 \times 10^{-2}$ with 100 elements and $1.2 \times 10^{-4}$ with 1000 elements, then levels off ($1.3 \times 10^{-4}$ with $10^4$ elements): the slope fitted above is not a rate of convergence. The level is set by the load. The ends of the open part, $|x|=a$, where the prescribed traction jumps, fall inside an element (at $5.8 \times 10^{-5}$ from its edge for 1000 and $10^4$ elements), and that element carries the traction at its collocation point. Prescribing on that element the traction averaged over its length instead removes the plateau.

```{code-cell} ipython3
plt.figure()
plt.plot(h_array, rel_err_array, "*-")

plt.title("Convergence for Dugdale crack (inverse)")

plt.legend(["Numerical error"])

plt.xlabel("Mesh size (h)")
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
