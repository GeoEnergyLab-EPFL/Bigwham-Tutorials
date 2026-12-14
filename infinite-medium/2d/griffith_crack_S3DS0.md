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

# Blade-like crack of finite height: the simplified 3D kernel S3DS0

We solve the Griffith problem (a straight crack $x_1 \in [-a, a]$ under a uniform remote tension $\sigma_{22}^\infty = \sigma$) with the simplified 3D kernel `S3DS0-H` of BigWham, and we study the effect of the crack height $H$: from the plane-strain Griffith crack ($H \gg a$) to a long blade of small height ($H \ll a$).

## The simplified 3D kernel

The kernel `S3DS0-H` follows the simplified three-dimensional displacement discontinuity method of {cite}`WuOl15`. In BigWham (source: `src/elasticity/fullspace_iso_sp3d_segment/`):

- the mesh is a 2D mesh of straight segments, as for the plane-strain kernel `2DS0-H`; each segment is the trace, in the plane $(x_1, x_2)$, of a rectangular crack element of length $h$ (the segment length) and height $H$ in the out-of-plane direction $x_3$. The crack is a vertical blade of constant height $H$, centred on the plane $x_3 = 0$;
- the unknowns are the shear and normal displacement discontinuities of each segment, constant over the element and over the height;
- the traction at a collocation point (the segment midpoint) is the stress, in the mid-plane $x_3 = 0$, of the rectangular dislocations of a 3D infinite medium (Rongved's solution), multiplied by the correction factors of Wu and Olson,
  $$
  C = 1 - \frac{D^{\beta} H^{4}}{\left(D^{2} + H^{2}\right)^{(\beta + 4)/2}},
  $$
  with $D$ the distance from the centre of the source element to the collocation point, $\beta = 1.5$ for the normal stress components and $\beta = 1.8$ for the shear stress component;
- the properties are $(E, \nu, H)$: Young's modulus, Poisson's ratio and the height (BigWham checks $H > 0$).

As $H \to \infty$, the kernel tends to the plane-strain kernel `2DS0-H`: the tests of BigWham check this limit at the level of the matrix entries. Here we check it on the solution of a crack problem, and we follow the departure from it as $H$ decreases.

The sign convention is that of BigWham 2.0, as for every kernel: the displacement discontinuity is $\Delta u_i = u_i^+ - u_i^-$ (the normal pointing from the $-$ to the $+$ face), positive in opening, and $\mathbb{E}_H \cdot \Delta\mathbf{u}$ is the traction $\sigma_{ij} n_j$ (tension positive) induced at the collocation points. A traction-free crack under the remote tension $\sigma$ thus solves

$$
\mathbb{E}_H \cdot \Delta\mathbf{u} = -\mathbf{T}^\infty, \qquad T^\infty_{\text{normal}} = \sigma, \quad T^\infty_{\text{shear}} = 0 .
$$

```{code-cell} ipython3
import time

import matplotlib.pyplot as plt
import numpy as np

import bigwham4py as bw
from bigwham4py import BEMatrix

from bwtutorials.solutions.griffith_crack import width_griffith
```

Material, crack half-length and load: $G = 1$, $\nu = 0.25$, $a = 1$, $\sigma = 1$. The plane-strain modulus is $E' = E/(1-\nu^2)$; the Griffith opening is $w(x_1) = \frac{4\sigma}{E'}\sqrt{a^2 - x_1^2}$.

```{code-cell} ipython3
G = 1.0
nu = 0.25
E = 2 * G * (1 + nu)
Ep = E / (1 - nu**2)  # plane-strain modulus
a = 1.0
sig = 1.0


def solve_s3ds0(nelts, height, a=a):
    """Crack [-a, a] of height `height` meshed with nelts S3DS0 elements under a remote tension sig.
    Returns the collocation points x_1 and the DD (shear, opening) per element."""
    x = np.linspace(-a, a, nelts + 1)
    coor = np.column_stack([x, np.zeros_like(x)])
    conn = np.column_stack([np.arange(nelts), np.arange(1, nelts + 1)])
    h = BEMatrix("S3DS0-H", coor, conn, np.array([E, nu, height]),
                 max_leaf_size=100, eta=2.0, eps_aca=1.0e-5, verbose=False)
    t = np.zeros(h.shape[0])
    t[1::2] = -sig  # E_H . DD = -T^inf: normal component -sigma, shear 0
    dd, info = bw.solve(h, t, M="ilu", rtol=1.0e-8)
    assert info.converged
    return h.getMeshCollocationPoints()[:, 0], dd.reshape((-1, 2))
```

## Large height: the plane-strain limit

With $H = 1000\,a$, the solution must be the Griffith opening. We measure the relative $L^2$ error at the collocation points, $\|w - w_{\text{Griffith}}\|_2 / \|w_{\text{Griffith}}\|_2$, and the RMSE, $\sqrt{\frac{1}{N}\sum_i (w_i - w_{\text{Griffith},i})^2}$, for an increasing number of elements $N$.

```{code-cell} ipython3
H_large = 1000.0 * a
list_n = 25 * 2 ** np.arange(9)  # 25 to 6400 elements
l2_rel, rmse = [], []
t0 = time.time()
for n in list_n:
    xc, dd = solve_s3ds0(n, H_large)
    w_true = width_griffith(xc, a=a, sig=sig, G=G, nu=nu)
    l2_rel.append(np.linalg.norm(dd[:, 1] - w_true) / np.linalg.norm(w_true))
    rmse.append(np.sqrt(np.mean((dd[:, 1] - w_true) ** 2)))
l2_rel, rmse = np.array(l2_rel), np.array(rmse)
rate_l2 = np.log(l2_rel[1:] / l2_rel[:-1]) / np.log(list_n[:-1] / list_n[1:])
rate_rmse = np.log(rmse[1:] / rmse[:-1]) / np.log(list_n[:-1] / list_n[1:])
print(f"H = {H_large:g} a ({time.time() - t0:.1f} s)")
print("    N   rel. L2 error      RMSE   rate L2  rate RMSE")
for i, n in enumerate(list_n):
    rates = f"{rate_l2[i-1]:9.2f} {rate_rmse[i-1]:9.2f}" if i > 0 else ""
    print(f"{n:5d}   {l2_rel[i]:.3e}   {rmse[i]:.3e} {rates}")
```

```{code-cell} ipython3
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
xc, dd = solve_s3ds0(50, H_large)
xf = np.linspace(-a, a, 401)
ax[0].plot(xf, width_griffith(xf, a=a, sig=sig, G=G, nu=nu), "r-", label="Griffith (plane strain)")
ax[0].plot(xc, dd[:, 1], "b.", label=f"S3DS0, $H = {H_large:g}\\,a$, $N = 50$")
ax[0].set_xlabel("$x_1 / a$")
ax[0].set_ylabel(r"opening $w\, G / (\sigma a)$")
ax[0].legend()
ax[1].loglog(list_n, l2_rel, "o-", label=r"relative $L^2$ error")
ax[1].loglog(list_n, rmse, "s-", label="RMSE")
ax[1].loglog(list_n, l2_rel[0] * (list_n / list_n[0]) ** -1.0, "k--", label=r"$N^{-1}$")
ax[1].set_xlabel("number of elements $N$")
ax[1].set_ylabel("error on the opening")
ax[1].legend()
plt.tight_layout()
```

With $H = 1000\,a$ the S3DS0 solution converges to the plane-strain Griffith opening: the relative $L^2$ error decreases from $4.0\times10^{-2}$ ($N = 25$) to $5.9\times10^{-3}$ ($N = 200$) and $2.1\times10^{-4}$ ($N = 6400$). The local rate increases from 0.92 to 1.00: the error is of first order in the element size. The RMSE has the same rates (it differs from the relative $L^2$ error by the factor $\|w_{\text{Griffith}}\|_2/\sqrt{N}$, which tends to a constant); it is $2.5\times10^{-4}$ at $N = 6400$.

## Mesh dependence at finite height

At finite height, the element size $h = 2a/N$ must be compared with $H$ as well as with $a$. We refine the mesh, $N = 200$ to $6400$, for $H = 0.05\,a$ (a long blade) and $H = a$, and follow the opening at the centre, $w(0)$ (the mean of the two central elements, $N$ being even). We print the increment between two successive meshes, the local rate $p$ (increments $\propto N^{-p}$) and an extrapolated value $w(0) + \delta\, r/(1 - r)$, with $\delta$ the last increment and $r$ the ratio of the last two increments.

```{code-cell} ipython3
w0_griffith = 4 * sig * a / Ep  # Griffith opening at the centre
list_n_h = 200 * 2 ** np.arange(6)  # 200 to 6400 elements
w0_extrapolated = {}
for H in [0.05 * a, 1.0 * a]:
    w0 = []
    for n in list_n_h:
        xc, dd = solve_s3ds0(n, H)
        w0.append(np.interp(0.0, xc, dd[:, 1]) / w0_griffith)
    w0 = np.array(w0)
    inc = np.diff(w0)
    p = np.log2(inc[:-1] / inc[1:])
    r = inc[-1] / inc[-2]
    w0_extrapolated[H] = w0[-1] + inc[-1] * r / (1 - r)
    print(f"H/a = {H / a:g}")
    print("     N    H/h   w(0)/w_G(0)   increment  rate p   error vs extrapolated")
    for i, n in enumerate(list_n_h):
        inc_i = f"{inc[i-1]: .2e}" if i > 0 else ""
        p_i = f"{p[i-2]:.2f}" if i > 1 else ""
        err = w0[i] / w0_extrapolated[H] - 1
        print(f"  {n:5d} {n * H / (2 * a):6.0f}   {w0[i]:.5f}   {inc_i:>10}  {p_i:>6}   {err:+.1%}")
    print(f"  extrapolated: w(0)/w_G(0) = {w0_extrapolated[H]:.4f}, "
          f"w(0)/(2 sig H/E') = {w0_extrapolated[H] * w0_griffith / (2 * sig * H / Ep):.3f}\n")
```

The convergence is slower at finite height. For both heights the increments of $w(0)$ decrease as $N^{-p}$ with $p \approx 0.5$ (last local rates 0.55 for $H = 0.05\,a$ and 0.51 for $H = a$), whereas the rate is about 1 in the plane-strain limit above. The extrapolated openings are $w(0)/w_{\text{Griffith}}(0) = 0.0237$ for $H = 0.05\,a$ and $0.4194$ for $H = a$. With $N = 6400$ the opening is above these values by 2.4 % ($H = 0.05\,a$, $H/h = 160$) and 0.5 % ($H = a$); a coarse mesh overestimates it: by 17.5 % for $H = 0.05\,a$ with $N = 200$ ($h = H/5$), and by 2.8 % for $H = a$ with $N = 200$.

The rate 1/2 is an observation; a plausible origin, which we have not checked, is the correction factor: for $D \ll H$ it departs from 1 as $(D/H)^{1.5}$, and it is evaluated at the centre of each source element (a one-point quadrature of a non-smooth function of the distance). The extrapolation assumes that the measured rate holds on finer meshes, so the extrapolated values are estimates, not reference values.

## Effect of the height

We now vary $H/a$ from $0.05$ to $1000$, with $N = 6400$ elements.

For a long blade ($H \ll a$), far from its ends, each cross-section $x_1 = $ const. is close to a plane-strain crack of length $H$ in the plane $(x_2, x_3)$; its opening at mid-height is $2\sigma H/E'$, the opening of the PKN model (here $2(1-\nu^2)\sigma H/E$). In units of the Griffith opening at the centre, $4\sigma a/E'$, this is $H/(2a)$.

```{code-cell} ipython3
n_sweep = 6400
H_list = np.array([0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 100.0, 1000.0]) * a
profiles = {}
t0 = time.time()
print("   H/a   w(0)/w_G(0)   w(0)/(2 sig H/E')")
for H in H_list:
    xc, dd = solve_s3ds0(n_sweep, H)
    w0 = np.interp(0.0, xc, dd[:, 1])
    profiles[H] = (xc, dd[:, 1])
    print(f"{H / a:6g}   {w0 / w0_griffith:11.4f}   {w0 / (2 * sig * H / Ep):11.4f}")
print(f"({time.time() - t0:.1f} s)")
```

```{code-cell} ipython3
w0_ratio = np.array([np.interp(0.0, *profiles[H]) for H in H_list]) / w0_griffith
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].loglog(H_list / a, w0_ratio, "o-", label=f"S3DS0, $N = {n_sweep}$")
ax[0].axhline(1.0, color="k", ls="--", label="plane strain (Griffith)")
Hs = np.logspace(np.log10(H_list[0]), np.log10(2.0), 50)
ax[0].loglog(Hs / a, Hs / (2 * a), "r:", label=r"$2\sigma H/E'$ (PKN)")
ax[0].set_xlabel("$H / a$")
ax[0].set_ylabel(r"$w(0) / w_{\mathrm{Griffith}}(0)$")
ax[0].set_ylim(1.0e-2, 2.0)
ax[0].legend()
for H in [0.05, 0.2, 1.0, 5.0, 1000.0]:
    xc, w = profiles[H * a]
    w_shape = w / np.interp(0.0, xc, w)
    ax[1].plot(xc, w_shape, label=f"$H/a = {H:g}$")
    print(f"H/a = {H:6g}: max |w/w(0) - sqrt(1 - x1^2/a^2)| = {np.max(np.abs(w_shape - np.sqrt(1 - (xc / a) ** 2))):.3f}")
ax[1].plot(xf, np.sqrt(1 - (xf / a) ** 2), "k--", label="Griffith (ellipse)")
ax[1].set_xlabel("$x_1 / a$")
ax[1].set_ylabel(r"$w(x_1) / w(0)$")
ax[1].legend()
plt.tight_layout()
```

The opening at the centre goes from the long-blade regime to the plane-strain regime as $H/a$ increases (values for $N = 6400$, mesh error of the order of 2.4 % at $H/a = 0.05$ and 0.5 % at $H/a = 1$, see above):

- $H/a \ge 100$: the plane-strain Griffith crack, $w(0)/w_{\text{Griffith}}(0) = 0.9990$ for $H/a = 100$ and $1.0000$ for $H/a = 1000$;
- intermediate heights: $w(0)/w_{\text{Griffith}}(0) = 0.986$, $0.960$, $0.887$, $0.658$, $0.421$ for $H/a = 20$, $10$, $5$, $2$, $1$. Down to $H/a = 5$ the profile keeps the elliptical shape of the Griffith crack (largest difference of $w/w(0)$ from $\sqrt{1 - x_1^2/a^2}$: 0.006 for $H/a = 5$, 0.004 for $H/a = 1000$, the latter at the tip elements), with a smaller amplitude; the shape departs from the ellipse at $H/a = 1$ (difference 0.104);
- $H/a \le 0.2$: the opening is nearly uniform along the blade and drops to zero within a distance of order $H$ of the ends, as in the PKN model. Its value at the centre is close to $2\sigma H/E'$: $w(0)/(2\sigma H/E') = 0.972$, $0.964$, $0.956$ for $H/a = 0.05$, $0.1$, $0.2$ with $N = 6400$, and $0.949$ extrapolated to $h \to 0$ for $H/a = 0.05$.

The value $2\sigma H/E'$ is the opening at mid-height of the plane-strain cross-section of an infinitely long blade, an exact result of elasticity. The S3DS0 model, with a displacement discontinuity uniform over the height and empirical correction factors, is not built on this cross-section: its long-blade limit is about 5 % below $2\sigma H/E'$ on the mesh-converged estimate, and above it on coarse meshes ($h \gtrsim H/40$ for $H/a = 0.05$). We did not derive the exact long-blade limit of the S3DS0 kernel.

## Summary

- `S3DS0-H` (properties $E$, $\nu$, $H$) models a blade-like crack of constant height $H$ with a 2D mesh of segments {cite}`WuOl15`. Its sign convention is that of BigWham 2.0: $\Delta u = u^+ - u^-$, positive in opening, and $\mathbb{E}_H\cdot\Delta\mathbf{u} = -\sigma$ for a remote tension $\sigma$.
- For $H = 1000\,a$ it gives the plane-strain Griffith opening, with a first-order convergence (relative $L^2$ error $2.1\times10^{-4}$ with 6400 elements).
- The opening at the centre decreases with the height: $w(0)/w_{\text{Griffith}}(0) = 0.999$ at $H/a = 100$, $0.96$ at $H/a = 10$, $0.42$ at $H/a = 1$, $0.024$ at $H/a = 0.05$. For $H \ll a$ it is within about 5 % of the PKN opening $2\sigma H/E'$, and the profile is nearly uniform along the blade.
- At finite height the element size must be small compared with $H$, and the convergence is slow ($\propto N^{-1/2}$): with $h = H/5$ the opening of a long blade is overestimated by about 18 %, with $h = H/160$ by about 2 %.

## References
```{bibliography}
:filter: docname in docnames
```
