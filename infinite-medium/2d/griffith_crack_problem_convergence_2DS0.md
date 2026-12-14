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

# Griffith crack: convergence of the piece-wise constant element (2DS0)

Plane-strain elasticity problem

We solve the problem of a straight crack $x_1 \in [-a,a]$ under a uniform remote tension $\sigma_{22}^\infty=\sigma$ (the Griffith crack, see the first-steps tutorial for the formulation) with piece-wise constant displacement discontinuity elements (kernel `2DS0-H`), and study the convergence of the numerical opening to the analytical solution as the mesh is refined.

With the sign convention of BigWham (from version 2.0 on), the displacement discontinuity $\Delta u_i = u_i^+ - u_i^-$ is positive in opening, the normal $\mathbf{n}=\mathbf{e}_2$ of the elements pointing from their $-$ face to their $+$ face. The crack faces being free of traction, the discretized problem is $\mathbb{E}_H \cdot \Delta\mathbf{u} = -\mathbf{T}^\infty$, with $T^\infty_2=\sigma$ at every collocation point.

```{code-cell} ipython3
import numpy as np
import matplotlib.pyplot as plt

import bigwham4py as bw
from bigwham4py import BEMatrix

from bwtutorials.solutions.griffith_crack import width_griffith
```

```{code-cell} ipython3
# Material properties
G = 1.0
nu = 0.25
E = (2 * G) * (1 + nu)
```

We write a function that meshes the crack with `nelts` elements of equal size, solves the problem, and returns the numerical and analytical openings at the collocation points together with two error measures: the root mean square error and the relative $L_2$ error,

$$
\text{RMSE} = \sqrt{\frac{1}{N}\sum_{i=1}^{N} \left(w_{num}(x_i) - w_{true}(x_i)\right)^2}, \qquad
e_{L_2} = \frac{\| w_{num} - w_{true} \|_2}{\| w_{true} \|_2}.
$$

```{code-cell} ipython3
def solveGriffith(nelts, a=1, kernel="2DS0-H"):
    """Solve the Griffith problem with nelts elements of equal size."""
    coor1D = np.linspace(-a, a, nelts + 1)
    coor = np.transpose(np.array([coor1D, coor1D * 0.0]))
    conn = np.fromfunction(lambda i, j: i + j, (nelts, 2), dtype=np.int_)
    # H-matrix parameters - chosen here to have an accurate solution
    max_leaf_size = 100
    eta = 2.
    eps_aca = 1.e-5
    elas_prop = np.array([E, nu])
    h = BEMatrix(kernel, coor, conn, elas_prop, max_leaf_size, eta, eps_aca, verbose=False)
    # right-hand side -T^inf for a unit remote tension sigma_22^inf = 1:
    # element normal n = +e2, local components (shear, normal) at each collocation point
    t = np.zeros(h.shape[0])
    t[1::2] = -1.
    # GMRES with an ILU decomposition of the full blocks as preconditioner
    d, info = bw.solve(h, t, method="gmres", M="ilu", rtol=1e-6)
    assert info.converged
    dd = d.reshape((-1, 2))
    col_pts = h.getMeshCollocationPoints()
    w_true = width_griffith(col_pts[:, 0], a=a, sig=1, G=G, nu=nu)
    rmse = np.sqrt(np.sum((dd[:, 1] - w_true)**2) / w_true.size)
    l2rel = np.linalg.norm(dd[:, 1] - w_true) / np.linalg.norm(w_true)
    return col_pts, dd, w_true, rmse, l2rel
```

A first solution with 30 elements:

```{code-cell} ipython3
col_pts, dd_sol, w_true, rmse, l2rel = solveGriffith(30, a=1)

plt.plot(col_pts[:, 0], dd_sol[:, 1], "-*")
plt.plot(col_pts[:, 0], w_true, "-r")
plt.xlabel('$x_1$')
plt.ylabel('opening')
plt.legend(['BigWham (30 elements)', 'analytical'])

print(f"30 elements: RMSE {rmse:.2e}, relative L2 error {l2rel:.2e}")
```

We now refine the mesh from 10 to 10'000 elements and compute the local rates of convergence of the two error measures.

```{code-cell} ipython3
list_nelts = np.array([10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000])
rmse = []
l2_rel = []
for n in list_nelts:
    col_pts, dd_sol, wtr, rmse_n, lerel_n = solveGriffith(n, a=1)
    rmse.append(rmse_n)
    l2_rel.append(lerel_n)

# local rates of convergence
beta_rmse = [np.log(rmse[i]/rmse[i-1]) / np.log(list_nelts[i-1]/list_nelts[i]) for i in range(1, list_nelts.size)]
beta_l2 = [np.log(l2_rel[i]/l2_rel[i-1]) / np.log(list_nelts[i-1]/list_nelts[i]) for i in range(1, list_nelts.size)]
for n, e_rmse, e_l2 in zip(list_nelts, rmse, l2_rel):
    print(f"N = {n:5d}: RMSE {e_rmse:.2e}, relative L2 error {e_l2:.2e}")
print("local rates, RMSE:", np.round(beta_rmse, 2))
print("local rates, L2:  ", np.round(beta_l2, 2))
```

```{code-cell} ipython3
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
ax[0].loglog(list_nelts, rmse, "-*")
ax[0].loglog(list_nelts, 1/list_nelts, "--")
ax[0].set_xlabel('number of elements')
ax[0].set_title('RMSE')
ax[0].legend(['BigWham', '$N^{-1}$'])
ax[1].loglog(list_nelts, l2_rel, "-*")
ax[1].loglog(list_nelts, 1/list_nelts, "--")
ax[1].set_xlabel('number of elements')
ax[1].set_title('relative $L_2$ error')
ax[1].legend(['BigWham', '$N^{-1}$']);
```

With 30 elements the relative $L_2$ error on the opening is 3.4 %. It decreases from 9.2 % with 10 elements to $1.5\times 10^{-4}$ with 10'000 elements; the local rate of convergence increases from 0.90 to 0.96, close to first order. The RMSE and the relative $L_2$ error converge at the same rate: for a uniform mesh they are proportional to each other. The error is largest on the elements at the crack tips, where the opening has a $\sqrt{s}$ asymptote that a piece-wise constant element does not represent (see the first-steps tutorial for the tip correction of {cite}`RyNa85`).
