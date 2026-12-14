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

# Penny-shaped crack under point load tension (at origin) - axisymmetric mode I crack problem

Axisymmetric problem 
Straight penny-shaped fracture of radius $R$ in an infinite isotropic elastic medium under a point load $P$ (opening the crack) at its center $r=0$.

Note - the axisymmetric kernel `Axi3DS0-H` (formerly `Axi3DP0-H`) assumes a zero Poisson's ratio, as it is coded up also for circular shear ruptures with a unique slip direction (Salamon & Dundurs, 1971, 1977).

```{code-cell} ipython3
# imports etc.
import bigwham4py as bw
from bigwham4py import BEMatrix
import numpy as np

from bwtutorials.solutions.penny_shaped_crack_non_uniform import width_ptload, width_finite_region
import matplotlib.pyplot as plt
```

We set the elastic properties of the medium. Note that bigwham's input are the Young's modulus $E$ and Poisson's ratio $\nu$. We use a unit crack radius $R=1$ and a unit load $P=1$.

```{code-cell} ipython3
G = 1.0
nu = 0.0
E = (2 * G) * (1 + nu)
R = 1.0
P = 1.0
```

## Two closed-form solutions

For an axisymmetric pressure on the faces of a penny-shaped crack, the opening follows from Sneddon's integral solution (Sneddon, 1946). For a point load $P$ at the center, it reads
$$
w_P(r) = \frac{2(1-\nu)P}{\pi^2 G}\,\frac{\arccos(r/R)}{r},
$$
which is singular as $1/r$ at the center (`width_ptload`). A point load cannot be represented exactly by piece-wise constant elements: numerically, the load must be spread over a small central disk $r<a_w$. For a uniform pressure $\sigma=P/(\pi a_w^2)$ on $r<a_w$ (same resultant force $P$), the opening has a closed form in terms of incomplete elliptic integrals (`width_finite_region`), finite at the center. This solution is the exact reference for the numerical problem; it tends to the point-load solution away from the center as $a_w\rightarrow 0$.

We quantify this limit by the maximum relative difference between the two solutions for $0.1\leq r\leq 0.9$.

```{code-cell} ipython3
def width_disk(r, a_w):
    """Opening for a uniform pressure P/(pi a_w^2) on r < a_w (resultant force P)"""
    return width_finite_region(r, R=R, R_w=a_w, sig=P / (np.pi * a_w**2), G=G, nu=nu)

r_far = np.linspace(0.1, 0.9, 801)
w_P_far = width_ptload(r_far, R=R, P=P, G=G, nu=nu)
list_aw = np.array([0.05, 0.02, 0.01, 0.005, 0.002])
diff_aw = np.array([np.max(np.abs(width_disk(r_far, a_w) - w_P_far) / w_P_far) for a_w in list_aw])
rate_aw = np.log(diff_aw[1:] / diff_aw[:-1]) / np.log(list_aw[1:] / list_aw[:-1])
for a_w, d in zip(list_aw, diff_aw):
    print(f"a_w = {a_w:6.3f}: max relative difference for 0.1 <= r <= 0.9: {d:.2e}")
print("rate in a_w:", np.round(rate_aw, 2))
```

```{code-cell} ipython3
r_plot = np.logspace(-4, np.log10(0.999), 400)
for a_w in [0.05, 0.01]:
    plt.loglog(r_plot, width_disk(r_plot, a_w), label=f"uniform pressure on $r<{a_w}$")
plt.loglog(r_plot, width_ptload(r_plot, R=R, P=P, G=G, nu=nu), "--k", label="point load")
plt.xlabel("r")
plt.ylabel("width")
plt.legend()
plt.title("closed-form solutions")
```

The opening under a load spread on $r<a_w$ departs from the point-load solution only for $r\lesssim a_w$, where it saturates to a finite value. For $0.1\leq r\leq 0.9$, the relative difference is 3.7 % for $a_w=0.05$, 0.54 % for $a_w=0.02$, 0.13 % for $a_w=0.01$ and 0.033 % for $a_w=0.005$: it decreases as $a_w^2$ (rates of 2.0 to 2.1), and is largest at $r=0.1$ (it is about $0.13\,(a_w/r)^2$ there).

## Numerical model

The mesh is a set of $N$ rings of equal size $h=R/N$ along the radial coordinate $r\in[0,R]$ (the first coordinate of the mesh), each carrying a piece-wise constant displacement discontinuity with two components ordered as (shear, normal). From version 2.0, BigWham defines the displacement discontinuity as $\Delta u_i = u_i^+ - u_i^-$, the normal of the elements ($\mathbf{n}=\mathbf{e}_z$, along the second coordinate of the mesh) pointing from the $-$ face to the $+$ face: an opening crack has a positive normal displacement discontinuity. The BEM matrix $\mathbb{E}_H$ gives the traction $\boldsymbol{\sigma}\cdot\mathbf{n}$ (positive in tension) induced by the displacement discontinuities. A pressure $p$ on the crack faces gives a traction $-p$, so that we solve
$$
\mathbb{E}_H \cdot \Delta\mathbf{u} = [0,-p_1,\ldots,0,-p_N],
$$
where $p_i$ is the pressure on ring $i$. (In BigWham 1.x, the blocks of this kernel had the opposite sign, and the right-hand side was $+p_i$.)

The load is a uniform pressure $\sigma=P/(\pi a_w^2)$ on $r<a_w$. Ring $i$, $r\in[r_i,r_{i+1}]$, carries the pressure $\sigma$ times the fraction of its area inside $r<a_w$:
$$
p_i = \sigma\,\frac{\max\left(0,\min(r_{i+1},a_w)^2-r_i^2\right)}{r_{i+1}^2-r_i^2},
$$
so that the resultant force is exactly $P$ for any mesh. When $a_w$ is a node of the mesh, the rings inside $a_w$ carry $\sigma$ and the others nothing. When $h\geq a_w$, the whole load is on the first ring, with the pressure $P/(\pi h^2)$. (Loading only the rings whose collocation point lies in $r<a_w$ does not conserve the force: with $a_w=0.01$ and 50 rings or fewer, no collocation point lies in $r<a_w$ and the load vector vanishes.)

```{code-cell} ipython3
def solvePennyShaped_disk_load(nelts, a_w=0.01, kernel="Axi3DS0-H"):
    """Penny-shaped crack, N rings of equal size, uniform pressure P/(pi a_w^2) on r < a_w"""
    coor1D = np.linspace(0, R, nelts + 1)
    coor = np.transpose(np.array([coor1D, coor1D * 0.0]))
    conn = np.fromfunction(lambda i, j: i + j, (nelts, 2), dtype=np.int_)
    # H-matrix parameters - choosen here to have an accurate solution
    max_leaf_size = 100
    eta = 2.
    eps_aca = 1.e-5
    elas_prop = np.array([E, nu])
    h = BEMatrix(kernel, coor, conn, elas_prop, max_leaf_size, eta, eps_aca, verbose=False)
    r_coor_ = h.getMeshCollocationPoints()[:, 0]
    # fraction of the area of each ring inside r < a_w
    r_in, r_out = coor1D[:-1], coor1D[1:]
    frac = np.clip(np.minimum(r_out, a_w)**2 - r_in**2, 0., None) / (r_out**2 - r_in**2)
    t = np.zeros(h.shape[0])
    t[1::2] = -P / (np.pi * a_w**2) * frac  # -p on each ring
    d, info = bw.solve(h, t, method="gmres", M="ilu", rtol=1e-8)  # GMRES with an ILU preconditioner
    assert info.converged, f"GMRES did not converge ({nelts} elements)"
    dd = d.reshape((-1, 2))  # (shear, normal) displacement discontinuity of each ring
    return r_coor_, dd[:, 1]

def errors(r, w, a_w):
    """relative L2 error w.r.t. the uniform-pressure solution, and maximum relative errors
    for 0.1 < r < 0.9 w.r.t. the uniform-pressure and the point-load solutions"""
    w_disk = width_disk(r, a_w)
    w_P = width_ptload(r, R=R, P=P, G=G, nu=nu)
    far = (r > 0.1) & (r < 0.9)
    l2rel = np.linalg.norm(w - w_disk) / np.linalg.norm(w_disk)
    far_disk = np.max(np.abs(w[far] - w_disk[far]) / w_disk[far])
    far_P = np.max(np.abs(w[far] - w_P[far]) / w_P[far])
    return l2rel, far_disk, far_P
```

We solve with $N=1000$ rings and $a_w=0.01$ (10 rings across the loaded disk).

```{code-cell} ipython3
a_w = 0.01
xcorr, w_bem = solvePennyShaped_disk_load(1000, a_w=a_w)
l2rel, far_disk, far_P = errors(xcorr, w_bem, a_w)

plt.loglog(xcorr, w_bem, ".", label="BEM")
plt.loglog(xcorr, width_disk(xcorr, a_w), "-r", label=f"uniform pressure on $r<{a_w}$")
plt.loglog(xcorr, width_ptload(xcorr, R=R, P=P, G=G, nu=nu), "--k", label="point load")
plt.xlabel("r")
plt.ylabel("width")
plt.legend()
plt.title("width(r), N = 1000")
print(f"relative L2 error w.r.t. the uniform-pressure solution: {l2rel:.2e}")
print(f"max relative error for 0.1 < r < 0.9, w.r.t. the uniform-pressure solution: {far_disk:.2e}")
print(f"max relative error for 0.1 < r < 0.9, w.r.t. the point-load solution: {far_P:.2e}")
```

```{code-cell} ipython3
w_disk = width_disk(xcorr, a_w)
plt.semilogx(xcorr, (w_bem - w_disk) / w_disk, ".")
plt.xlabel("r")
plt.title("relative error w.r.t. the uniform-pressure solution")
```

With 1000 rings, the relative $L_2$ error with respect to the exact solution of the numerical problem (uniform pressure on $r<a_w$) is 1.5 %, and the relative error for $0.1<r<0.9$ is at most 2.3 %. With respect to the point-load solution, the error for $0.1<r<0.9$ is also 2.3 %: at this resolution it is the discretisation error, the difference between the two closed-form solutions there being only 0.13 %. Near the center, the point-load solution is singular and cannot be compared with the numerical one.

## Mesh convergence

We now refine the mesh from 10 to 10'000 rings, with $a_w=0.01$, and compare with the uniform-pressure solution. The relative $L_2$ norm is defined as
 $$L_{2 rel} = \frac{\||  \mathbf{num} - \mathbf{true} \||_2}{\|| \mathbf{true} \||_2}$$
over the collocation points. (The relative $L_2$ error with respect to the point-load solution has no meaning: that solution is not square integrable at the center, and its norm over the collocation points grows without bound under refinement.)

To estimate the rate of convergence of an error metric $e$, we compute:
$$ \beta = \log{(e_2/e_1)}/\log{(N_1/N_2)} $$

where $e_1$ is the error for $N_1$ unknowns, respectively for $e_2$ (with $N_2<N_1$).

```{code-cell} ipython3
list_nelts = np.array([10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000])
l2_rel, far_rel = [], []
for n in list_nelts:
    r_n, w_n = solvePennyShaped_disk_load(n, a_w=a_w)
    e = errors(r_n, w_n, a_w)
    l2_rel.append(e[0])
    far_rel.append(e[1])
l2_rel, far_rel = np.array(l2_rel), np.array(far_rel)

# rate of convergence once the loaded disk spans several rings (N >= 200)
fine = list_nelts >= 200
beta_l2 = np.log(l2_rel[fine][1:] / l2_rel[fine][:-1]) / np.log(list_nelts[fine][:-1] / list_nelts[fine][1:])
beta_far = np.log(far_rel[fine][1:] / far_rel[fine][:-1]) / np.log(list_nelts[fine][:-1] / list_nelts[fine][1:])
print("rings across the loaded disk:", a_w * list_nelts)
fmt = {"float_kind": lambda x: f"{x:.2e}"}
print("relative L2 error:", np.array2string(l2_rel, formatter=fmt))
print("max relative error for 0.1 < r < 0.9:", np.array2string(far_rel, formatter=fmt))
print("rates (L2, N >= 200):", np.round(beta_l2, 2))
print("rates (0.1 < r < 0.9, N >= 200):", np.round(beta_far, 2))
print("max relative error for 0.1 < r < 0.9 x (rings across the disk):", np.round(far_rel[fine] * a_w * list_nelts[fine], 3))
```

```{code-cell} ipython3
plt.loglog(list_nelts, l2_rel, "-*", label="relative $L_2$ error")
plt.loglog(list_nelts, far_rel, "-o", label="max relative error, $0.1<r<0.9$")
plt.loglog(list_nelts[fine], 15 / list_nelts[fine], "--k", label="$\\propto 1/N$")
plt.axvline(1 / a_w, color="gray", lw=0.5)
plt.xlabel("N")
plt.legend()
plt.title("error w.r.t. the uniform-pressure solution ($a_w=0.01$)")
```

Two regimes appear. As long as the rings are larger than the loaded disk ($N\leq 100$, left of the vertical line), the whole load is on the first ring and the error does not decrease: the relative $L_2$ error stays between 9 % and 16 %, and the error for $0.1<r<0.9$ between 19 % and 27 %. Once the loaded disk spans several rings, both errors converge linearly (rates of 1.0 for the relative $L_2$ error, 0.93 to 1.0 for the error for $0.1<r<0.9$): the relative $L_2$ error decreases from 7.6 % with 200 rings to $1.5\times10^{-3}$ with 10'000 rings, and the error for $0.1<r<0.9$ from 10 % to $2.3\times10^{-3}$. Away from the center, the error is set by the number of rings across the loaded disk, $a_w/h$: it is about $0.2\,h/a_w$ (19 %, 10 %, 4.4 %, 2.3 % and 1.1 % for 1, 2, 5, 10 and 20 rings across the disk; the product of the error and $a_w/h$ goes from 0.19 to 0.23). An accurate opening far from the load thus requires to resolve the loaded region, not only the far field.

## Load on a single ring

A simple way to approximate a point load is to apply it on the first ring only, with the pressure $P/(\pi h^2)$: this is the case $a_w=h$ above, with one ring across the loaded disk. We compare with the point-load solution for $0.1<r<0.9$ as the rings get smaller.

```{code-cell} ipython3
for n in [100, 1000, 5000]:
    r_n, w_n = solvePennyShaped_disk_load(n, a_w=R / n)
    l2rel_n, far_disk_n, far_P_n = errors(r_n, w_n, R / n)
    print(f"N = {n:5d}: max relative error for 0.1 < r < 0.9 w.r.t. the point load: {far_P_n:.3f} "
          f"(w.r.t. the uniform pressure on r < h: {far_disk_n:.3f})")
    far = (r_n > 0.1) & (r_n < 0.9)
    w_P = width_ptload(r_n, R=R, P=P, G=G, nu=nu)
    plt.plot(r_n[far], (w_n[far] - w_P[far]) / w_P[far], label=f"N = {n}")
plt.xlabel("r")
plt.legend()
plt.title("relative error w.r.t. the point load, load on the first ring")
```

With the load on the first ring only, the opening away from the center is overestimated by about 18 % (19 %, 18 % and 18 % for 100, 1000 and 5000 rings), whatever the size of the rings: refining the mesh makes the loaded disk smaller as well, and the number of rings across it stays equal to one. This is a resolution effect of the loaded region (the first entry of the table above), not a lack of convergence of the far field. The single-ring loading is therefore not a consistent approximation of a point load.

## Point-load limit

The error with respect to the point-load solution, away from the center, is the sum of the discretisation error (about $0.2\,h/a_w$) and of the difference between the two closed-form solutions (about $0.13\,(a_w/0.1)^2$ at $r=0.1$). For a given mesh, decreasing $a_w$ reduces the second and increases the first. We illustrate this trade-off with $N=5000$ rings.

```{code-cell} ipython3
n = 5000
for a_w_k in [0.05, 0.02, 0.01, 0.005]:
    r_n, w_n = solvePennyShaped_disk_load(n, a_w=a_w_k)
    l2rel_n, far_disk_n, far_P_n = errors(r_n, w_n, a_w_k)
    print(f"a_w = {a_w_k:5.3f} ({a_w_k * n:4.0f} rings): max relative error for 0.1 < r < 0.9 "
          f"w.r.t. the point load: {far_P_n:.2e}, w.r.t. the uniform pressure: {far_disk_n:.2e}")
```

With 5000 rings, the error with respect to the point-load solution for $0.1<r<0.9$ is 3.8 % for $a_w=0.05$ (dominated by the finite size of the loaded disk), 0.76 % for $a_w=0.02$, 0.57 % for $a_w=0.01$ and 0.91 % for $a_w=0.005$ (dominated by the discretisation of the loaded disk). The BEM converges to the point-load solution away from the center when both $a_w\rightarrow0$ and $h/a_w\rightarrow0$; minimising the sum of the two estimates above gives $a_w\approx(0.008\,h)^{1/3}$, about 0.012 for $N=5000$, close to the best value of the table.

**Reference**

Sneddon, I. N. (1946). The distribution of stress in the neighbourhood of a crack in an elastic solid. *Proceedings of the Royal Society of London A*, 187(1009), 229–260.
