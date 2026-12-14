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

# 2D BCSD Crack example (2DP1)

+++

Instead of just one collocation point per element like in the case of the 2DP0 kernel, the 2DP1 kernel has 2 collocation points.

The displacement boundary conditions are specified as follows,
$$
D(x) = {2 (1-\nu) \tau_F \over \pi G} \{ x \ln \big| {x\sqrt{c^2 - a^2} + a\sqrt{c^2 - x^2} \over x\sqrt{c^2 - a^2} - a\sqrt{c^2 - x^2}} \big| - a \ln \big| {\sqrt{c^2 - a^2} + \sqrt{c^2 - x^2} \over \sqrt{c^2 - a^2} - \sqrt{c^2 - x^2}} \big| \}
$$

We construct an augmented collocation matrix to place two collocation points per element.

The analytical traction solution for the BCSD crack is given as seen in Weertman (1996), 
$$
t(x) =
    \begin{cases}
        \sigma_A & \text{if } x \leq |a|\\
        \sigma_A-\tau_F & \text{if } |c| \geq x > |a|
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

ct_pressure = sigma_A
pz_pressure = sigma_A - tau_F

pre_fac = - 2 * ((alpha*tau_F) / (np.pi*G))

a = 1.0 
c = 2.0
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
dd = np.zeros(col_pts_aug.shape)

pzl2 = np.sqrt(c**2 - a**2) 
x_pzl2 = col_pts_aug[:, 0]*pzl2
ctzl2 = np.sqrt(c**2 - col_pts_aug[:, 0]**2)
a_ctzl2 = a*ctzl2

dd[:, 1] = pre_fac * (col_pts_aug[:, 0]*np.log(abs((x_pzl2 + a_ctzl2)/(x_pzl2 - a_ctzl2))) - a*np.log(abs((pzl2 + ctzl2)/(pzl2 - ctzl2))))

#due to nan value at derivative discontinuity at x=+/-a for dd, the following substitutions are made
dd[:, 1][int(len(dd)/4)-1] = 0.6618431437
dd[:, 1][int(len(dd)/4)] = 0.6618431437
dd[:, 1][int(3*len(dd)/4)-1] = 0.6618431437
dd[:, 1][int(3*len(dd)/4)] = 0.6618431437

#runtime warnings below are to be ignored
```

```{code-cell} ipython3
# calculate tractions
t = hmat.matvec(dd.flatten())

t_anal = np.zeros(col_pts_aug.shape)
t_anal[:, 1] = ct_pressure

for i in range(len(t_anal)):
    if abs(col_pts_aug[i][0])>=a:
        t_anal[i][1] = pz_pressure
```

```{code-cell} ipython3
dd_norm = dd/(-a*pre_fac)
plt.plot(col_pts_aug[:, 0], dd_norm[:, 1])
plt.title("Displacement BCs")
plt.xlabel("Position along crack")
plt.ylabel("Displacement")
```

```{code-cell} ipython3
plt.plot(col_pts_aug[:, 0], t.reshape(-1, 2)[:, 1])
plt.plot(col_pts_aug[:, 0], t_anal[:, 1])
plt.legend(["Numerical", "Analytical"])
plt.title("Traction solution")
plt.xlabel("Position along crack")
plt.ylabel("Traction")
```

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

    col_pts = np.zeros((conn.shape[0] * 2, conn.shape[1]))
    count = 0
    col_pts[count, :] = coor[0, :]
    count += 1
    for i in range(1, coor.shape[0] -  1):
        col_pts[count, :] = coor[i, :]
        count += 1
        col_pts[count, :] = coor[i, :]
        count += 1
    #col_pts[count, :] = coor[i+1, :]

    dd = np.zeros(col_pts.shape)

    pzl2 = np.sqrt(c**2 - a**2)
    x_pzl2 = col_pts[:, 0]*pzl2
    ctzl2 = np.sqrt(c**2 - col_pts[:, 0]**2)
    a_ctzl2 = a*ctzl2

    dd[:, 1] = pre_fac * (col_pts[:, 0]*np.log(abs((x_pzl2 + a_ctzl2)/(x_pzl2 - a_ctzl2))) - a*np.log(abs((pzl2 + ctzl2)/(pzl2 - ctzl2))))

    #if nelts > 20:
    dd[:, 1][int(len(dd)/4)-1] = 0.6618431437
    dd[:, 1][int(len(dd)/4)] = 0.6618431437
    dd[:, 1][int(3*len(dd)/4)-1] = 0.6618431437
    dd[:, 1][int(3*len(dd)/4)] = 0.6618431437

    # calculate tractions
    t = hmat.matvec(dd.flatten())

    t_anal = np.zeros(col_pts.shape)
    t_anal[:, 1] = ct_pressure
    for i in range(len(t_anal)):
        if abs(col_pts[i][0])>=a:
            t_anal[i][1] = pz_pressure

    rel_err = np.linalg.norm(t - t_anal.flatten()) / t.shape[0]
    print("L2 Rel error {}".format(rel_err))
    rel_err_array.append(rel_err)

    #plt.plot(col_pts[:, 0], t.reshape(-1, 2)[:, 1], label = 'num =' + str(nelts))

    '''
    info
    dd_calc_norm = dd_calc/(a*pre_fac)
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

m, c = np.polyfit(log_h, log_rel_array, 1)

print(m)
print(c)
```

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
