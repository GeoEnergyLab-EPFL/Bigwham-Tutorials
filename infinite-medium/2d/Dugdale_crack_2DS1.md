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

# 2D BCSD Crack example (2DS1)

+++

Instead of just one collocation point per element like in the case of the 2DS0-H kernel, the 2DS1-H kernel (linear displacement discontinuity over each segment) has 2 collocation points.

We use the sign convention of BigWham (version 2.0 on): the displacement discontinuity $\Delta u_i = u_i^+ - u_i^-$ is positive in opening (the crack has the normal $\mathbf{n}=\mathbf{e}_2$), and tractions are positive in tension. The displacement discontinuity prescribed is the opening of the BCSD crack under the remote tension $\sigma_A$, with a cohesive stress $\tau_F$ in the cohesive zone $a < |x| \leq c$,
$$
\Delta u_n(x) = {2 (1-\nu) \tau_F \over \pi G} \{ a \ln \big| {\sqrt{c^2 - a^2} + \sqrt{c^2 - x^2} \over \sqrt{c^2 - a^2} - \sqrt{c^2 - x^2}} \big| - x \ln \big| {x\sqrt{c^2 - a^2} + a\sqrt{c^2 - x^2} \over x\sqrt{c^2 - a^2} - a\sqrt{c^2 - x^2}} \big| \}
$$

We construct an augmented collocation matrix to place two collocation points per element.

The faces are free of traction for $|x| < a$ and carry the cohesive (tensile) traction $\tau_F$ for $a < |x| \leq c$. The traction induced by the displacement discontinuity, $\mathbb{E}_H \cdot \Delta\mathbf{u}$, balances the remote one, $\sigma_A$: the analytical traction solution for the BCSD crack is given as seen in {cite}`Weer96`, 
$$
t(x) =
    \begin{cases}
        -\sigma_A & \text{if } |x| \leq a\\
        \tau_F-\sigma_A & \text{if } a < |x| \leq c
    \end{cases}
$$

```{code-cell} ipython3
import numpy as np
import sys
import os
np.set_printoptions(precision=5, suppress=True)
import matplotlib.pyplot as plt
from matplotlib import ticker, cm, colors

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

from bigwham4py import BEMatrix 
```

```{code-cell} ipython3
G = 1.0
nu = 0.25
E = (2 * G) * (1 + nu)
alpha = 1 - nu

tau_F = 1.0
sigma_A = (2 * tau_F)/3

ct_pressure = -sigma_A         # E_H . DD on the open part of the crack (traction-free faces)
pz_pressure = tau_F - sigma_A  # E_H . DD in the cohesive zone (cohesive traction tau_F on the faces)

pre_fac = - 2 * ((alpha*tau_F) / (np.pi*G))

a = 1.0 
c = 2.0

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
```

```{code-cell} ipython3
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
hmat = BEMatrix(kernel, coor, conn, elas_prop, max_leaf_size, eta, eps_aca,n_openMP_threads=8)

# get augmented collocation points
col_pts_aug = np.zeros((conn.shape[0] * 2, conn.shape[1]))
count = 0
col_pts_aug[count, :] = coor[0, :]
count += 1
for i in range(1, coor.shape[0] -  1):
    col_pts_aug[count, :] = coor[i, :]
    count += 1
    col_pts_aug[count, :] = coor[i, :]
    count += 1
col_pts_aug[count, :] = coor[i+1, :]
```

```{code-cell} ipython3
# the 2DS1-H unknowns are the displacement discontinuities at the two nodes of each element
dd = np.zeros(col_pts_aug.shape)
dd[:, 1] = dugdale_opening(col_pts_aug[:, 0])
```

```{code-cell} ipython3
# calculate tractions: E_H . DD at the collocation points (two per element, inside the element)
t = hmat.matvec(dd.flatten())
col_pts = hmat.getMeshCollocationPoints()

t_anal = np.zeros(col_pts.shape)
t_anal[:, 1] = ct_pressure
t_anal[np.abs(col_pts[:, 0]) >= a, 1] = pz_pressure
```

```{code-cell} ipython3
dd_norm = dd/(-a*pre_fac)
plt.plot(col_pts_aug[:, 0], dd_norm[:, 1])
plt.title("Displacement BCs")
plt.xlabel("Position along crack")
plt.ylabel("Displacement")
```

```{code-cell} ipython3
plt.plot(col_pts[:, 0], t.reshape(-1, 2)[:, 1])
plt.plot(col_pts[:, 0], t_anal[:, 1])
plt.legend(["Numerical", "Analytical"])
plt.title("Traction solution")
plt.xlabel("Position along crack")
plt.ylabel("Traction")

err_t = np.abs(t.reshape(-1, 2)[:, 1] - t_anal[:, 1]) / tau_F
near_a = np.abs(np.abs(col_pts[:, 0]) - a) < 2 * (2 * c / nelts)  # the two elements on each side of |x| = a
print(f"max error on the normal traction / tau_F: {err_t.max():.2e} (all elements), {err_t[~near_a].max():.2e} (away from |x| = a)")
```

The traction computed from the exact opening matches the analytical one, $-\sigma_A$ on the open part of the crack and $\tau_F-\sigma_A$ in the cohesive zone, away from $|x|=a$: the error is about 1 % of $\tau_F$ there. It is much larger, about 0.44 $\tau_F$, on the elements next to $|x|=a$, where the cohesive traction jumps and the slope of the opening is logarithmically singular.

```{code-cell} ipython3
nelts_array = [10**i for i in range(6)]
rel_err_array = []

plt.figure(figsize=(10,6))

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
    hmat = BEMatrix(kernel, coor, conn, elas_prop, max_leaf_size, eta, eps_aca,n_openMP_threads=8)

    # nodal DD: the two nodes of each element
    nodes = coor[conn].reshape(-1, 2)
    dd = np.zeros(nodes.shape)
    dd[:, 1] = dugdale_opening(nodes[:, 0])

    # calculate tractions at the collocation points
    t = hmat.matvec(dd.flatten())
    col_pts = hmat.getMeshCollocationPoints()

    t_anal = np.zeros(col_pts.shape)
    t_anal[:, 1] = ct_pressure
    t_anal[np.abs(col_pts[:, 0]) >= a, 1] = pz_pressure

    rel_err = np.linalg.norm(t - t_anal.flatten()) / np.linalg.norm(t_anal)
    print("L2 Rel error {}".format(rel_err))
    rel_err_array.append(rel_err)

    #plt.plot(col_pts[:, 0], t.reshape(-1, 2)[:, 1], label = 'num =' + str(nelts))

    '''
    info
    dd_calc_norm = dd_calc/(-a*pre_fac)
    plt.figure()
    #plt.plot(np.linalg.norm(col_pts, axis=1), dd_calc.reshape(-1, 2), ".k")
    plt.plot(col_pts[:, 0], dd_calc_norm.reshape(-1, 2)[:, 1], ".")
    plt.plot(col_pts[:, 0], dd.reshape(-1, 2)[:, 1], ".")
    '''

# plt.plot(col_pts[:, 0], t_anal[:, 1], label='analytical')
# plt.ylim([-3, 3])
# plt.legend()
```

```{code-cell} ipython3
h_array = [1/nelts for nelts in nelts_array]

plt.figure()
plt.plot(h_array, rel_err_array,'.')
plt.title("Relative error vs h")
plt.xlabel("h")
plt.ylabel("L2 relative error")
#saves fig - remember to remove
#plt.savefig('rel_err_h.png', dpi=100, bbox_inches='tight')
plt.show()
```

```{code-cell} ipython3
plt.figure()
plt.plot(h_array, rel_err_array, "*-")
plt.title("Log10 of relative error")
plt.xlabel("h")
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

The relative error on the traction, $\|\mathbf{t}-\mathbf{t}^{\text{analytical}}\|_2 / \|\mathbf{t}^{\text{analytical}}\|_2$ (the tractions being compared at the collocation points of the elements, while the imposed opening is the nodal one), is 1 with a single element (its two nodes are at the crack ends, where the opening vanishes), 0.12 with 10 and 100 elements, then decreases to $3.7 \times 10^{-3}$ with $10^5$ elements: it converges as $h^{1/2}$ (fitted slope 0.50 from 100 elements on). As with the 2DS0-H element, the convergence is slow because the error on the elements next to $|x|=a$ does not decrease when the mesh is refined.

```{code-cell} ipython3
plt.figure()
plt.plot(h_array, rel_err_array, "*-")
plt.plot(h_array, 0.5*np.array(h_array) ** (m) , "--")
plt.title("Log10 of relative error in h")
plt.xlabel("h")
plt.ylabel("L2 relative error")
plt.yscale('log', base=10)
plt.xscale('log', base=10)
#saves fig - remember to remove
#plt.savefig('log2_rel_err_h.png', dpi=100, bbox_inches='tight')
#plt.show()
```

```{code-cell} ipython3

```

## References
```{bibliography}
:filter: docname in docnames
```
