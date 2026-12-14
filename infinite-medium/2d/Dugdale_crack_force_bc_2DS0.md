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

# 2d BCSD Crack inverse problem (2DP0)

+++

When the traction boundary conditions are specified as follows,
$$
t(x) =
    \begin{cases}
        -\sigma_A & \text{if } x \leq |a|\\
        \tau_F-\sigma_A & \text{if } |c| \geq x > |a|
    \end{cases}
$$

Then, the analytical displacement solution for the BCSD crack is given as seen in Weertman (1996), 
$$
D(x) = {2 (1-\nu) \tau_F \over \pi G} \{ x \ln \big| {x\sqrt{c^2 - a^2} + a\sqrt{c^2 - x^2} \over x\sqrt{c^2 - a^2} - a\sqrt{c^2 - x^2}} \big| - a \ln \big| {\sqrt{c^2 - a^2} + \sqrt{c^2 - x^2} \over \sqrt{c^2 - a^2} - \sqrt{c^2 - x^2}} \big| \}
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
kernel = "2DP0-H"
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
info
dd_calc_norm = dd_calc/(a*pre_fac)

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
```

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
    kernel = "2DP0-H"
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

    dd_calc_norm = dd_calc/(a*pre_fac)

    dd = np.zeros(col_pts.shape)
    pzl2 = np.sqrt(c**2 - a**2)
    x_pzl2 = col_pts[:, 0]*pzl2
    ctzl2 = np.sqrt(c**2 - col_pts[:, 0]**2)
    a_ctzl2 = a*ctzl2

    dd[:, 1] = pre_fac * (col_pts[:, 0]*np.log(abs((x_pzl2 + a_ctzl2)/(x_pzl2 - a_ctzl2))) - a*np.log(abs((pzl2 + ctzl2)/(pzl2 - ctzl2))))

    rel_err = np.linalg.norm(dd.flatten() - dd_calc_norm) / dd.shape[0]
    print("L2 Rel error {}".format(rel_err))
    rel_err_array.append(rel_err)

    '''
    info
    dd_calc_norm = dd_calc/(a*pre_fac)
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

m, c = np.polyfit(log_h, log_rel_array, 1)

print(m)
print(c)
```

```{code-cell} ipython3
plt.figure()
plt.plot(h_array, rel_err_array, "*-")
plt.plot(h_array, 0.5*np.array(h_array) ** (0.5) , "--")

plt.title("Convergence for Dugdale crack (inverse)")

plt.text(0.005, 0.017, r'$m$' + ' = 0.5', rotation=37)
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
