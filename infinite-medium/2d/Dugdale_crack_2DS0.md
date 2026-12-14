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

# 2d Bilby-Cottrell-Swinden-Dugdale Cohesive Crack example 
Plane-Elasticity example - using segment element with constant displacement discontinuity elements (kernel '2DS0-H').

We investigate the case of cohesive crack with a rectangular (Dugdale/Barenblatt type) traction separation law under uniform remote tension $\sigma_A$. 
The crack lies on $-c \leq x \leq c$, with the normal $\mathbf{n}=\mathbf{e}_2$, and we use the sign convention of BigWham (version 2.0 on): the displacement discontinuity $\Delta u_i = u_i^+ - u_i^-$ is positive in opening, and the traction $T_n = \sigma_{22}$ is positive in tension. The faces are free of traction for $|x| < a$, while in the cohesive zone $a < |x| \leq c$ the cohesive stress $\sigma_c$ holds them together (a tensile traction $T_n = \sigma_c$ on the faces). The total traction is the sum of the remote one, $\sigma_A$, and of the one induced by the displacement discontinuity, $\mathbb{E}_H \cdot \Delta\mathbf{u}$; the latter is thus
$$
(\mathbb{E}_H \cdot \Delta\mathbf{u})_n(x) =
    \begin{cases}
        -\sigma_A & \text{if } |x| \leq a\\
        \sigma_c-\sigma_A & \text{if } a < |x| \leq c
    \end{cases}
$$
with $ \sigma_c$ the peak tensile strength, and $c-a$ the cohesive zone length.

The corresponding normal displacement discontinuity (opening) solution is given as seen in {cite}`Weer96`, 
$$
\Delta u_n(x) = {2 (1-\nu) \sigma_c \over \pi G} \{ a \ln \big| {\sqrt{c^2 - a^2} + \sqrt{c^2 - x^2} \over \sqrt{c^2 - a^2} - \sqrt{c^2 - x^2}} \big| - x \ln \big| {x\sqrt{c^2 - a^2} + a\sqrt{c^2 - x^2} \over x\sqrt{c^2 - a^2} - a\sqrt{c^2 - x^2}} \big| \}
$$
The length of the cohesive zone follows from the condition that the stress is finite at $x=\pm c$: $c = a / \cos\left(\pi \sigma_A / (2 \sigma_c)\right)$.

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

sig_C = 1.0
sigma_A = (4*sig_C)/9

ct_pressure = -sigma_A
pz_pressure = sig_C - sigma_A

pre_fac = - 2 * ((alpha*sig_C) / (np.pi*G))

a = 1.0 
pz_fac = 1 / (np.cos((np.pi*sigma_A)/(2*sig_C)))
c = a*pz_fac

#plastic zone formula
#pz_fac_2 = 1 + 2*pz_fac*np.sin((np.pi*sigma_A)/(4*sig_C))**2
#c_2 = a*pz_fac_2

# Mesh
nelts = 60
coor1D = np.linspace(-c, c, nelts + 1)
coor = np.transpose(np.array([coor1D, coor1D * 0.0]))
conn = np.fromfunction(lambda i, j: i + j, (nelts, 2), dtype=np.int_)

# H-matrix parameters
max_leaf_size = 100
eta = 3.
eps_aca = 1.e-5

# Hmatrix
kernel = "2DS0-H"
elas_prop = np.array([E, nu])
hmat = BEMatrix(kernel, coor, conn, elas_prop, max_leaf_size, eta, eps_aca,n_openMP_threads=8)

col_pts = hmat.getMeshCollocationPoints()
```

## Prescribing the displacement discontinuity solution / checking the resulting traction 
We first test the accuracy of the traction obtained (by simple BE matrix vector multiplication) when we prescribe the exact displacement discontinuity solution.

```{code-cell} ipython3
dd = np.zeros(col_pts.shape)

pzl2 = np.sqrt(c**2 - a**2)
x_pzl2 = col_pts[:, 0]*pzl2
ctzl2 = np.sqrt(c**2 - col_pts[:, 0]**2)
a_ctzl2 = a*ctzl2

dd[:, 1] = pre_fac * (col_pts[:, 0]*np.log(abs((x_pzl2 + a_ctzl2)/(x_pzl2 - a_ctzl2))) - a*np.log(abs((pzl2 + ctzl2)/(pzl2 - ctzl2))))

# calculate tractions
t = hmat.matvec(dd.flatten())

t_anal = np.zeros(col_pts.shape)
t_anal[:, 1] = ct_pressure
for i in range(len(t_anal)):
    if abs(col_pts[i][0])>=a:
        t_anal[i][1] = pz_pressure
```

```{code-cell} ipython3
dd_norm = dd/(-a*pre_fac)
plt.plot(col_pts[:, 0], dd_norm[:, 1])
plt.title("Displacement discontinuity BCs")
plt.xlabel("Position along crack")
plt.ylabel("Displacement")
# plt.show()
plt.ylim([0, 2])
```

```{code-cell} ipython3
plt.plot(col_pts[:, 0], t.reshape(-1, 2)[:, 1], ".")
plt.plot(col_pts[:, 0], t_anal[:, 1])

plt.legend(["BigWham", "Analytical"])
# plt.xlim([-1 - 10 * 2 * c / nelts, -1 + 10 * 2 * c / nelts])
plt.title("Traction solution")
plt.xlabel("Position along crack")
plt.ylabel("Traction")

print("Calculated pressure between x = -", a , " and +", a , "is = ", t[101])
print("Calculated pressure between |x| = ", a , " and ", c , " is = ", t[1])

err_t = np.abs(t.reshape(-1, 2)[:, 1] - t_anal[:, 1]) / sig_C
near_a = np.abs(np.abs(col_pts[:, 0]) - a) < 2 * (2 * c / nelts)  # the two elements on each side of |x| = a
print(f"max error on the normal traction / sigma_c: {err_t.max():.2e} (all elements), {err_t[~near_a].max():.2e} (away from |x| = a)")
```

The traction computed from the exact opening matches the analytical one, $-\sigma_A$ on the open part of the crack and $\sigma_c-\sigma_A$ in the cohesive zone: the error is about 0.3 % of $\sigma_c$ away from the ends of the open part. It is larger, about 7 % of $\sigma_c$, on the elements next to $|x|=a$, where the cohesive traction jumps and the slope of the opening is logarithmically singular.

# Prescribing tractions and solving for the displacement discontinuities

```{code-cell} ipython3
trac = np.zeros(col_pts.shape)
trac[:, 1] = ct_pressure
for i in range(len(trac)):
    if abs(col_pts[i][0])>=a:
        trac[i][1] = pz_pressure
#print(trac)
plt.figure()
plt.plot(col_pts[:, 0], trac[:, 1], color='r')
plt.title("Traction BCs")
plt.xlabel("Position along crack")
plt.ylabel("Normal traction")
print("Pressure between x = -", a , " and +", a , "is = ", ct_pressure)
print("Pressure between |x| = ", a , " and ", c , " is = ", pz_pressure)

from scipy.sparse.linalg import gmres


u, info = gmres(hmat, hmat.convert_to_local(trac.flatten()))
dd_calc = hmat.convert_to_global(u)

print("GMRES info:", info)
dd_calc_norm = dd_calc/(-a*pre_fac)  # opening scaled by 2 (1-nu) sigma_c a / (pi G)

pzl2 = np.sqrt(c**2 - a**2)
x_pzl2 = col_pts[:, 0]*pzl2
ctzl2 = np.sqrt(c**2 - col_pts[:, 0]**2)
a_ctzl2 = a*ctzl2
dd =  np.zeros(col_pts.shape)
dd[:, 1] = -(col_pts[:, 0]*np.log(abs((x_pzl2 + a_ctzl2)/(x_pzl2 - a_ctzl2))) - a*np.log(abs((pzl2 + ctzl2)/(pzl2 - ctzl2))))

plt.figure()
plt.title("Displacement discontinuity solution")
plt.xlabel("Position along crack")
plt.ylabel("$\\Delta u_n$ (scaled)")
#plt.plot(np.linalg.norm(col_pts, axis=1), dd_calc.reshape(-1, 2), ".k")
plt.plot(col_pts[:, 0], dd_calc_norm.reshape(-1, 2)[:, 1], ".")
plt.plot(col_pts[:, 0], dd.reshape(-1, 2)[:, 1])
plt.legend(["BigWham", "Analytical"])
#plt.ylim([-0.01, 0.01])

err_dd = np.abs(dd_calc_norm.reshape(-1, 2)[:, 1] - dd[:, 1])
print(f"max error on the opening / max opening: {err_dd.max() / dd[:, 1].max():.2e}")
print(f"L2 relative error on the opening: {np.linalg.norm(dd_calc_norm.reshape(-1, 2)[:, 1] - dd[:, 1]) / np.linalg.norm(dd[:, 1]):.2e}")
```

The opening obtained with 60 elements matches the analytical solution: the error is 0.6 % of the maximum opening, and 0.25 % in the $L_2$ norm.

# Convergence study with number of elements

## Prescribing the displacement discontinuity solution

```{code-cell} ipython3
nelts_array = [10**i for i in range(6)]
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

    dd = np.zeros(col_pts.shape)

    pzl2 = np.sqrt(c**2 - a**2)
    x_pzl2 = col_pts[:, 0]*pzl2
    ctzl2 = np.sqrt(c**2 - col_pts[:, 0]**2)
    a_ctzl2 = a*ctzl2

    dd[:, 1] = pre_fac * (col_pts[:, 0]*np.log(abs((x_pzl2 + a_ctzl2)/(x_pzl2 - a_ctzl2))) - a*np.log(abs((pzl2 + ctzl2)/(pzl2 - ctzl2))))

    # calculate tractions
    t = hmat.matvec(dd.flatten())

    t_anal = np.zeros(col_pts.shape)
    t_anal[:, 1] = ct_pressure
    for i in range(len(t_anal)):
        if abs(col_pts[i][0])>=a:
            t_anal[i][1] = pz_pressure

    rel_err = np.linalg.norm(t - t_anal.flatten()) / np.linalg.norm(t_anal)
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

The relative error on the traction, $\|\mathbf{t}-\mathbf{t}^{\text{analytical}}\|_2 / \|\mathbf{t}^{\text{analytical}}\|_2$, decreases from 0.47 with one element to $1.8 \times 10^{-3}$ with $10^5$ elements, as $h^{1/2}$ (fitted slope 0.51). The convergence is slow because the error on the elements next to $|x|=a$ does not decrease when the mesh is refined (it stays between 0.07 and 0.25 $\sigma_c$ from 10 to $10^5$ elements): only the length of the region where the error is large decreases.

```{code-cell} ipython3
plt.figure()
plt.plot(h_array, rel_err_array, "*-")
plt.plot(h_array, 0.6*np.array(h_array) ** (0.5) , "--")
plt.title("Convergence for Dugdale crack")

plt.text(0.001, 0.007, r'$m$' + ' = 0.5', rotation=42)
plt.legend(["Numerical error", "0.5 slope line"])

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
