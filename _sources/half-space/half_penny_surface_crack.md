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

# Half-penny-shaped surface crack in a half space

A crack of radius $a$, shaped as a half disk, lies in a vertical plane and cuts the traction-free surface of an elastic half space along a diameter. It is opened by a uniform tension $\sigma$ normal to its plane (or, equivalently, by a uniform pressure $\sigma$ on its faces). We compute the mode I stress intensity factor along the front with the half-space triangle kernel `HS-3DT0-H` and compare it with the approximate solution of {cite}`TaPa00` (§28.1, after Smith, Hartranft, Tracey, Merkle and Raju):

$$
K_I(\theta) = \frac{2}{\pi}\,\sigma\sqrt{\pi a}\;F(\theta), \qquad F(\theta) = 1.211 - 0.186\sqrt{\sin\theta} \quad (10° < \theta < 170°),
$$

given to 2 %, $\theta$ being the angle of the front point measured from the free surface. $\frac{2}{\pi}\sigma\sqrt{\pi a}$ is the stress intensity factor of a penny-shaped crack of radius $a$ in an infinite medium ($F=1$): the free surface raises $K_I$ by 2.5 % at the deepest point and by about 20 % near the surface.

The value of Poisson's ratio is not reported in {cite}`TaPa00`. We adopt $\nu = 0.3$, the value taken by {cite}`FrNo02` for the corresponding finite-body problem, a semi-circular surface crack in a plate under tension, which they compare with the finite-element results of {cite}`RaNe79`. The finite body will be treated in a separate notebook.

```{code-cell} ipython3
import time

import gmsh
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MaxNLocator
from matplotlib.tri import Triangulation

import bigwham4py as bw
from bigwham4py import BEMatrix
from bigwham4py.fracture import crack_front, stress_intensity_factors

from bwtutorials.solutions.penny_shaped_crack_uniform import stresses_tensile_penny_shaped
from bwtutorials.solutions.penny_shaped_crack_uniform import width as width_penny
```

## Problem and conventions

The half space is $x_3 \le 0$, its surface $x_3 = 0$ is traction free (BigWham convention for the half-space kernels, `docs/kernel_conventions.md` §10). The crack lies in the plane $x_2 = 0$:

$$
\mathcal{C} = \{(x_1, 0, x_3):\ x_1^2 + x_3^2 \le a^2,\ x_3 \le 0\},
$$

with the normal $\mathbf{n} = \mathbf{e}_2$ for every triangle. The remote stress is $\sigma_{22}^\infty = \sigma$, the crack faces are traction free; by superposition the displacement discontinuity $\Delta\mathbf{u} = \mathbf{u}^+ - \mathbf{u}^-$ solves

$$
\mathbf{H}\cdot\Delta\mathbf{u} = -\boldsymbol{\sigma}^\infty\cdot\mathbf{n} = -(0, 0, \sigma)
$$

in the local frame $(\mathbf{s}_1, \mathbf{s}_2, \mathbf{n})$ of each element. A front point is $(a\cos\theta, 0, -a\sin\theta)$: $\theta = 0$ and $180°$ are the two points where the front meets the free surface, $\theta = 90°$ the deepest point.

The parameters below can be changed to explore: element size, Poisson's ratio, H-matrix accuracy.

```{code-cell} ipython3
a = 1.0          # crack radius
sigma = 1.0      # remote tension normal to the crack
E = 1.0          # Young's modulus
nu = 0.3         # Poisson's ratio (not reported by Tada et al.; value of Frangi et al., 2002)
h = 0.05         # element size (uniform mesh)

eta, eps_aca, max_leaf_size = 3.0, 1e-4, 64
```

## Mesh

The half disk is meshed with gmsh in a plane $(u, v)$, $v \ge 0$, from two quarter disks, and mapped to the crack plane by $(u, v) \mapsto (x_1, x_2, x_3) = (u, 0, -v)$. The curve loops are counterclockwise in $(u, v)$, so that the normal $(\mathbf{v}_2 - \mathbf{v}_1)\times(\mathbf{v}_3 - \mathbf{v}_1)$ of every triangle is $\mathbf{e}_1 \times (-\mathbf{e}_3) = +\mathbf{e}_2$. The element size is given at the centre and on the front and interpolated by gmsh in between.

```{code-cell} ipython3
def half_disk_mesh(a=1.0, h_center=0.05, h_front=0.05, algorithm=2):
    """Triangles of the half disk x1^2 + x3^2 <= a^2, x3 <= 0, in the plane x2 = 0
    (normals +e2). Element size h_center at the centre, h_front on the front.
    Returns coor (n, 3), conn (m, 3)."""
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("half_disk")
        g = gmsh.model.geo
        c = g.addPoint(0, 0, 0, h_center)
        p_right, p_bottom, p_left = (g.addPoint(a * np.cos(t), a * np.sin(t), 0, h_front)
                                     for t in (0.0, 0.5 * np.pi, np.pi))
        r_right, r_bottom, r_left = g.addLine(c, p_right), g.addLine(c, p_bottom), g.addLine(c, p_left)
        arc1 = g.addCircleArc(p_right, c, p_bottom)
        arc2 = g.addCircleArc(p_bottom, c, p_left)
        g.addPlaneSurface([g.addCurveLoop([r_right, arc1, -r_bottom])])
        g.addPlaneSurface([g.addCurveLoop([r_bottom, arc2, -r_left])])
        g.synchronize()
        gmsh.option.setNumber("Mesh.Algorithm", algorithm)
        gmsh.model.mesh.generate(2)
        tags, xyz, _ = gmsh.model.mesh.getNodes()
        _, tri = gmsh.model.mesh.getElementsByType(2)
    finally:
        gmsh.finalize()
    index = np.zeros(int(tags.max()) + 1, dtype=np.int64)
    index[tags.astype(np.int64)] = np.arange(len(tags))
    conn = index[np.asarray(tri, dtype=np.int64)].reshape(-1, 3)
    used = np.unique(conn)                       # drop nodes not used by a triangle
    renum = -np.ones(len(tags), dtype=np.int64)
    renum[used] = np.arange(len(used))
    uv = xyz.reshape(-1, 3)[used, :2]
    coor = np.c_[uv[:, 0], np.zeros(len(uv)), -uv[:, 1]]
    coor[np.abs(coor[:, 2]) < 1e-12 * a, 2] = 0.0  # nodes of the diameter exactly on the surface
    return coor, renum[conn]


coor, conn = half_disk_mesh(a, h, h)
frames = bw.mesh.element_frames(coor, conn)
surface_nodes = np.flatnonzero(coor[:, 2] == 0.0)
print(f"{len(conn)} triangles, {len(coor)} nodes, {len(surface_nodes)} nodes on the free surface")
print("normals:", np.unique(np.round(frames.normals, 12), axis=0))

fig, ax = plt.subplots(figsize=(7, 3.8))
ax.triplot(coor[:, 0], coor[:, 2], conn, lw=0.4, color="k")
ax.plot(coor[surface_nodes, 0], coor[surface_nodes, 2], "r.", ms=4, label="nodes on $x_3=0$")
ax.set_aspect("equal"); ax.set_xlabel("$x_1$"); ax.set_ylabel("$x_3$")
ax.set_title("Crack mesh in the plane $x_2=0$"); ax.legend(loc="lower right");
```

## H-matrix and crack front

```{code-cell} ipython3
t0 = time.perf_counter()
H = BEMatrix("HS-3DT0-H", coor, conn, np.array([E, nu]), max_leaf_size, eta, eps_aca, verbose=False)
print(f"H-matrix built in {time.perf_counter() - t0:.2f} s, compression {H.getCompression():.3f}")
```

The crack front is the half circle. The edges of the mesh on the diameter are also free edges (shared by one triangle only), but they are the trace of the crack on the free surface, not a front: the nodes on $x_3 = 0$ are passed as `exclude_nodes` to `crack_front` and to `with_tip_correction`, so that no edge between two of them is taken as a front edge. The triangles at the two ends of the front, which have one edge on the front and one node on the surface, are front elements.

```{code-cell} ipython3
front = crack_front(H, exclude_nodes=surface_nodes)
front_wrong = crack_front(H)
print(f"front elements: {len(front.elements)} with exclude_nodes, {len(front_wrong.elements)} without "
      f"(the triangles along the surface trace are then taken as front elements)")
```

## Solution

```{code-cell} ipython3
rhs = np.zeros(H.shape[0])
rhs[2::3] = -sigma                       # -(0, 0, sigma) in the local frame (s1, s2, n)

Hc = H.with_tip_correction(exclude_nodes=surface_nodes)
d_plain, info_plain = bw.solve(H, rhs, M="ilu", rtol=1e-8)
d_tip, info_tip = bw.solve(Hc, rhs, M="ilu", rtol=1e-8)
print(f"GMRES iterations: {info_plain.iterations} (no tip correction), {info_tip.iterations} (tip correction)")

K_plain = stress_intensity_factors(H, d_plain, front=front)
K_tip = stress_intensity_factors(Hc, d_tip)  # uses Hc.front (exclude_nodes passed above)
```

```{code-cell} ipython3
K_penny = 2 / np.pi * sigma * np.sqrt(np.pi * a)


def F_tada(theta_deg):
    return 1.211 - 0.186 * np.sqrt(np.sin(np.radians(theta_deg)))


def front_angle(points):
    return np.degrees(np.arctan2(-points[:, 2], points[:, 0]))


theta = front_angle(K_tip.points)
order = np.argsort(theta)
F_tip, F_plain = K_tip.KI / K_penny, K_plain.KI / K_penny
valid = (theta > 10) & (theta < 170)
ratio = F_tip[valid] / F_tada(theta[valid])
print(f"K_I / K_Tada for 10 < theta < 170 deg: min {ratio.min():.3f}, median {np.median(ratio):.3f}, max {ratio.max():.3f}")
print(f"without the tip correction: median {np.median(F_plain[valid] / F_tada(theta[valid])):.3f}")
print(f"max |K_II|, |K_III| / K_penny: {np.abs(K_tip.KII).max() / K_penny:.1e}, {np.abs(K_tip.KIII).max() / K_penny:.1e}")
```

```{code-cell} ipython3
th = np.linspace(0, 180, 361)
fig, ax = plt.subplots(figsize=(7, 4))
ax.plot(theta[order], F_plain[order], ".", color="0.6", label="BigWham, no tip correction")
ax.plot(theta[order], F_tip[order], "o", ms=4, label="BigWham, tip correction")
ax.plot(th, F_tada(th), "k-", label="Tada et al., $1.211 - 0.186\\sqrt{\\sin\\theta}$")
ax.fill_between(th, 0.98 * F_tada(th), 1.02 * F_tada(th), color="k", alpha=0.1, label="$\\pm 2$ %")
ax.axvspan(0, 10, color="r", alpha=0.07); ax.axvspan(170, 180, color="r", alpha=0.07)
ax.axhline(1.0, color="k", ls=":", lw=1, label="penny-shaped crack, infinite medium")
ax.set_xlim(0, 180); ax.set_ylim(0.9, 1.7)
ax.set_xlabel("$\\theta$ (degrees, from the free surface)"); ax.set_ylabel("$K_I / (\\frac{2}{\\pi}\\sigma\\sqrt{\\pi a})$")
ax.legend(fontsize=8, loc="upper center");
```

With the tip correction, the stress intensity factor agrees with Tada's formula within its stated accuracy on average, and within about ±4 % element by element. The scatter from one element to the next is that of the triangle tip correction (its calibration gives 0.976–1.018 on a penny-shaped crack, `bigwham4py.fracture`). Without the correction, the front elements are too open and $K_I$ is about 40 % too large, as for a penny-shaped crack. $K_{II}$ and $K_{III}$ vanish to round-off: the symmetric loading of a crack normal to the surface gives pure mode I.

In the shaded bands ($\theta < 10°$ and $\theta > 170°$), Tada's formula does not apply. Where the front meets the free surface, the stress singularity is no longer the $r^{-1/2}$ singularity of a crack front: it is a corner singularity whose exponent depends on $\nu$ {cite}`BaEs79`, and $K_I$ defined with $\sqrt{r}$ has no limit there. The elements nearest the surface are, in any case, poorly resolved by piece-wise constant triangles.

+++

## Mesh convergence

We repeat the computation for element sizes $h = a/10,\ a/20,\ a/28$ (a few seconds in all).

```{code-cell} ipython3
rows = []
for hk in [0.1, 0.05, 0.035]:
    c_k, t_k = half_disk_mesh(a, hk, hk)
    surf_k = np.flatnonzero(c_k[:, 2] == 0.0)
    t0 = time.perf_counter()
    H_k = BEMatrix("HS-3DT0-H", c_k, t_k, np.array([E, nu]), max_leaf_size, eta, eps_aca, verbose=False)
    Hc_k = H_k.with_tip_correction(exclude_nodes=surf_k)
    r_k = np.zeros(H_k.shape[0]); r_k[2::3] = -sigma
    d_k, _ = bw.solve(Hc_k, r_k, M="ilu", rtol=1e-8)
    K_k = stress_intensity_factors(Hc_k, d_k)
    th_k = front_angle(K_k.points)
    m_k = (th_k > 10) & (th_k < 170)
    q = K_k.KI[m_k] / K_penny / F_tada(th_k[m_k])
    deep = np.abs(th_k - 90) < 15
    rows.append((hk, len(t_k), len(K_k.elements), q.min(), np.median(q), q.max(),
                 np.mean(K_k.KI[deep]) / K_penny, time.perf_counter() - t0))
print(f"{'h/a':>6s} {'triangles':>9s} {'front':>6s}   K/K_Tada: min  median  max    F(75-105 deg)  time")
for r in rows:
    print(f"{r[0]:6.3f} {r[1]:9d} {r[2]:6d}              {r[3]:.3f}  {r[4]:.3f}  {r[5]:.3f}      {r[6]:.3f}     {r[7]:4.1f} s")
print(f"Tada, F(90 deg) = {F_tada(90.0):.3f}")
```

The median ratio stays within about 1 % of Tada's formula on all three meshes, and the mean over $75° < \theta < 105°$ within 2 % of $F(90°)$; and the element scatter does not decrease with $h$: it is a property of the tip correction on unstructured triangles, not a discretisation error that refinement removes. Averaging $K_I$ over a few neighbouring front elements removes most of it.

```{admonition} Mesh grading
:class: warning
The tip correction of triangles is calibrated on meshes of nearly uniform size near the front. On meshes strongly graded towards the front (for instance a gmsh `Threshold` size field going from $a/50$ on the front to $a/7$ within $0.5a$), $K_I$ was found about 9–10 % too large, both here and for a penny-shaped crack in an infinite medium with `3DT0-H`. Keep the element size nearly uniform over a few element sizes behind the front.
```

+++

## Opening of the crack

The free surface makes the crack more compliant near the surface: the opening at the surface is about 30 % larger than that of the penny-shaped crack at the same radius. We compare the opening $\Delta u_n$ with the opening of a penny-shaped crack of the same radius in an infinite medium {cite}`Sned46`, $w(r) = \frac{8(1-\nu^2)}{\pi E}\sigma\sqrt{a^2 - r^2}$.

```{code-cell} ipython3
xc = H.getCollocationPoints()
w = d_tip[2::3]
r = np.hypot(xc[:, 0], xc[:, 2])
w_sneddon = width_penny(r, R=a, sig=sigma, G=E / (2 * (1 + nu)), nu=nu)

tri = Triangulation(coor[:, 0], coor[:, 2], conn)
fig, axs = plt.subplots(1, 2, figsize=(11, 3.4), layout="constrained")
im = axs[0].tripcolor(tri, facecolors=w, cmap="viridis")
fig.colorbar(im, ax=axs[0], label="opening $\\Delta u_n$")
inner = r < 0.9 * a
im = axs[1].tripcolor(tri, facecolors=np.where(inner, w / w_sneddon, np.nan), cmap="magma")
fig.colorbar(im, ax=axs[1], label="$\\Delta u_n / w_{\\mathrm{penny}}(r)$")
for ax_, t_ in zip(axs, ["Opening", "Opening / penny-shaped crack ($r < 0.9a$)"]):
    ax_.set_aspect("equal"); ax_.set_xlabel("$x_1$"); ax_.set_ylabel("$x_3$"); ax_.set_title(t_)
print(f"opening at the surface centre / penny centre: {w[np.argmin(np.hypot(xc[:, 0], xc[:, 2]))] / w_sneddon.max():.3f}")
print(f"ratio to the penny opening for r < 0.9a: {np.nanmin(w[inner] / w_sneddon[inner]):.3f} to {np.nanmax(w[inner] / w_sneddon[inner]):.3f}")
```

## Displacements of the free surface

`H.compute_displacements(points, d_tip)` gives the displacement, in the global axes, at points on $x_3 = 0$. This is the displacement due to the crack alone, i.e. that of a crack with a uniform pressure $\sigma$ on its faces. For the remote tension, the uniform field $(-\nu x_1,\ x_2,\ 0)\,\sigma/E$ of the half space without a crack must be added on the surface.

The trace of the crack, $|x_1| \le a$, $x_2 = 0$, is excluded: the displacement jumps across it (the kernel returns NaN there). The two sides $x_2 > 0$ and $x_2 < 0$ are therefore computed and contoured separately, with grid points refined towards the trace.

```{code-cell} ipython3
L = 2.0 * a                                             # half-width of the window
x1 = np.linspace(-L, L, 121)
x2 = a * np.geomspace(0.02, 1.0 + 0.02, 35) - 0.02 * a  # refined towards the trace
x2 = np.unique(np.r_[x2[1:], np.linspace(a, L, 15)])
x2 = np.r_[1e-3 * a, x2[x2 > 1e-3 * a]]                 # first line just beside the trace

t0 = time.perf_counter()
sides = []
for s in (+1, -1):
    X1, X2 = np.meshgrid(x1, s * x2)
    points = np.c_[X1.ravel(), X2.ravel(), np.zeros(X1.size)]
    u = H.compute_displacements(points, d_tip).reshape(*X1.shape, 3)
    sides.append((X1, X2, u * E / (sigma * a)))         # normalised by sigma a / E
print(f"{2 * X1.size} points in {time.perf_counter() - t0:.1f} s")

(_, _, u_p), (_, _, u_m) = sides
print(f"symmetry about x2 = 0: max |u1+ - u1-| = {np.abs(u_p[..., 0] - u_m[..., 0]).max():.1e}, "
      f"|u2+ + u2-| = {np.abs(u_p[..., 1] + u_m[..., 1]).max():.1e}, "
      f"|u3+ - u3-| = {np.abs(u_p[..., 2] - u_m[..., 2]).max():.1e}")

# jump of u2 across the trace against the opening of the elements that reach the surface
mouth = np.flatnonzero((coor[conn, 2] == 0.0).sum(axis=1) == 2)
e = 1e-4 * a
pts = np.c_[xc[mouth, 0], np.full(len(mouth), e), np.zeros(len(mouth))]
jump = (H.compute_displacements(pts, d_tip) - H.compute_displacements(pts * [1, -1, 1], d_tip))[:, 1]
print(f"jump of u2 across the trace / opening of the element: {(jump / w[mouth]).min():.4f} to {(jump / w[mouth]).max():.4f}")
for i, name in enumerate(["u1", "u2", "u3"]):
    print(f"{name} E / (sigma a): min {min(u_p[..., i].min(), u_m[..., i].min()):+.3f}, max {max(u_p[..., i].max(), u_m[..., i].max()):+.3f}")
```

```{code-cell} ipython3
fig, axs = plt.subplots(1, 3, figsize=(14, 4.4), layout="constrained", sharey=True)
titles = ["$u_1$, along the crack", "$u_2$, normal to the crack", "$u_3$, vertical (up)"]
for i, (ax_, t_) in enumerate(zip(axs, titles)):
    values = np.concatenate([u[..., i].ravel() for _, _, u in sides])
    if values.min() < -0.05 * values.max():             # signed component: diverging map centred on 0
        m = np.abs(values).max()
        levels, cmap = MaxNLocator(20, symmetric=True).tick_values(-m, m), "RdBu_r"
    else:                                               # one sign: sequential map
        levels, cmap = MaxNLocator(16).tick_values(0.0, values.max()), "Blues"
    for X1, X2, u in sides:
        im = ax_.contourf(X1, X2, u[..., i], levels=levels, cmap=cmap)
        ax_.contour(X1, X2, u[..., i], levels=levels, colors="k", linewidths=0.3, linestyles="solid")
    ax_.plot([-a, a], [0, 0], "k-", lw=2.5, solid_capstyle="butt")
    fig.colorbar(im, ax=ax_, shrink=0.85, format="%.2f", label=f"$u_{i + 1}\\,E/(\\sigma a)$")
    ax_.set_aspect("equal"); ax_.set_xlabel("$x_1/a$"); ax_.set_title(t_)
axs[0].set_ylabel("$x_2/a$")
fig.suptitle("Displacements of the free surface $x_3=0$ due to the crack (thick line: trace of the crack)");
```

The two faces move apart ($u_2$ has the sign of $x_2$ and jumps by the crack opening across the trace), and the surface is uplifted on both sides of the crack, by up to about half of $|u_2|$ at the centre of the mouth. The component $u_1$, about eight times smaller than $u_2$, points away from the plane $x_1 = 0$ on the flanks of the crack and towards it close to the trace and ahead of its ends.

Close to the trace the piece-wise constant opening is visible to the surface points, and the displacements are less accurate. Against a mesh twice finer ($h = a/40$), along lines $|x_2| \ge h$ they change by less than 1 % of the maximum of each component; right next to the trace ($|x_2| = 10^{-3}a$), the change reaches about 6 % of the maximum for $u_2$ and $u_3$.

## Stresses around the crack

`H.compute_stresses(points, d_tip)` gives the stresses $(\sigma_{11}, \sigma_{22}, \sigma_{33}, \sigma_{12}, \sigma_{13}, \sigma_{23})$ in the global axes. As for the displacements, they are the stresses due to the crack alone ($\sigma_{22} = -\sigma$ on the crack faces); for the remote tension, add $\sigma$ to $\sigma_{22}$.

### Tractions on the free surface and on the crack faces

The traction on the surface $x_3 = 0$ is $(\sigma_{13}, \sigma_{23}, \sigma_{33})$ and must vanish. On the crack faces, $(\sigma_{12}, \sigma_{22}+\sigma, \sigma_{23})$ must vanish; it is computed at the centroids of the elements, just beside the two faces. The elements that touch the front are left out: the tip correction changes the equation solved there, on purpose.

```{code-cell} ipython3
# free surface, at least one element size away from the trace of the crack
g2 = np.linspace(h, L, 20)
g1, g2 = np.meshgrid(np.linspace(-L, L, 41), np.r_[-g2[::-1], g2])
S = H.compute_stresses(np.c_[g1.ravel(), g2.ravel(), np.zeros(g1.size)], d_tip) / sigma
m = np.abs(S).max(axis=0)
print(f"free surface, {len(S)} points, |x2| >= {np.abs(g2).min():.2f}")
print(f"  traction:         max |s13| = {m[4]:.1e}, |s23| = {m[5]:.1e}, |s33| = {m[2]:.1e}")
print(f"  other components: max |s11| = {m[0]:.1e}, |s22| = {m[1]:.1e}, |s12| = {m[3]:.1e}")

# crack faces
inner_el = np.setdiff1d(np.arange(len(conn)), np.r_[front.elements, front.vertex])
print(f"crack faces, {len(inner_el)} elements that do not touch the front")
for side in (+1, -1):
    S = H.compute_stresses(xc[inner_el] + [0, side * 1e-9 * a, 0], d_tip) / sigma
    print(f"  x2 = 0{'+' if side > 0 else '-'}: max |s12| = {np.abs(S[:, 3]).max():.1e}, "
          f"|s22 + sigma| = {np.abs(S[:, 1] + 1).max():.1e}, |s23| = {np.abs(S[:, 5]).max():.1e}")
```

The free surface is traction free to round-off at every point. This checks the half-space kernel, which satisfies the condition for any displacement discontinuity, and not the discretisation of the crack. On the crack faces, the condition holds to about $10^{-4}\sigma$ (the accuracy `eps_aca` of the H-matrix used to solve the problem): $\mathbf{H}\cdot\Delta\mathbf{u} = -\boldsymbol{\sigma}^\infty\cdot\mathbf{n}$ is imposed at these points, which checks the solution and the signs, again not the discretisation.

### Plane $x_1 = 0$, normal to the crack

The plane $x_1 = 0$ cuts the crack at its deepest point $(0, 0, -a)$. By symmetry $\sigma_{12} = \sigma_{13} = 0$ on it. The displacement discontinuity is constant in each triangle, so that the stresses are singular on every edge of the mesh, and the plane $x_1=0$ contains a line of edges: the points closer to the crack than one element size $h$ are left out. With a mesh twice finer, the stresses in the plane change by at most $0.03\sigma$ at distances larger than $2h$ from the crack, and by up to $0.17\sigma$ at the distance $h$, close to the front.

```{code-cell} ipython3
y2 = np.linspace(-1.5 * a, 1.5 * a, 121)
y3 = np.linspace(-2.0 * a, 0.0, 81)
Y2, Y3 = np.meshgrid(y2, y3)
distance = np.hypot(Y2, np.minimum(Y3 + a, 0.0))        # to the crack, in the plane x1 = 0
far = distance > 0.999 * h

t0 = time.perf_counter()
S_plane = np.full((*Y2.shape, 6), np.nan)
S_plane[far] = H.compute_stresses(np.c_[np.zeros(far.sum()), Y2[far], Y3[far]], d_tip) / sigma
print(f"{far.sum()} points in {time.perf_counter() - t0:.1f} s")
print(f"max |s12|, |s13| on the plane: {np.nanmax(np.abs(S_plane[..., 3])):.1e}, {np.nanmax(np.abs(S_plane[..., 4])):.1e}")
```

```{code-cell} ipython3
fig, axs = plt.subplots(2, 2, figsize=(10.5, 7.2), layout="constrained", sharex=True, sharey=True)
levels = np.linspace(-1.2, 1.2, 25)
panels = [(1, "$\\sigma_{22}$, normal to the crack"), (2, "$\\sigma_{33}$, vertical"),
          (5, "$\\sigma_{23}$, shear"), (0, "$\\sigma_{11}$, out of plane")]
for ax_, (k, t_) in zip(axs.flat, panels):
    im = ax_.contourf(Y2, Y3, S_plane[..., k], levels=levels, cmap="RdBu_r", extend="both")
    ax_.contour(Y2, Y3, S_plane[..., k], levels=levels, colors="k", linewidths=0.3, linestyles="solid")
    ax_.plot([0, 0], [-a, 0], "k-", lw=2.5, solid_capstyle="butt")
    ax_.set_aspect("equal"); ax_.set_title(t_)
for ax_ in axs[-1]:
    ax_.set_xlabel("$x_2/a$")
for ax_ in axs[:, 0]:
    ax_.set_ylabel("$x_3/a$")
fig.colorbar(im, ax=axs, shrink=0.8, label="stress / $\\sigma$")
fig.suptitle("Stresses due to the crack in the plane $x_1=0$ (thick line: crack)");
```

The stresses $\sigma_{33}$ and $\sigma_{23}$ vanish at the free surface, $\sigma_{22}$ tends to $-\sigma$ on the crack faces (the crack shields the material on its sides from the remote tension) and is concentrated ahead of the front. $\sigma_{22}$, $\sigma_{33}$ and $\sigma_{11}$ are even in $x_2$, $\sigma_{23}$ is odd.

### Ahead of the deepest point

On the line $x_1 = x_2 = 0$, at the distance $r = -x_3 - a$ below the crack, we compare $\sigma_{22}$ with the stress ahead of a penny-shaped crack of the same radius in an infinite medium {cite}`Sned46`,

$$
\frac{\sigma_{22}}{\sigma} = \frac{2}{\pi}\left[\frac{a}{\sqrt{\rho^2 - a^2}} - \arcsin\frac{a}{\rho}\right], \qquad \rho = a + r.
$$

Near the front the ratio to the penny-shaped crack must be that of the stress intensity factors, $F(90°) = 1.025$ according to {cite}`TaPa00`.

```{code-cell} ipython3
def s22_penny(r):
    return stresses_tensile_penny_shaped(a + r, 0.0 * r, 0.0, a=a, sig=sigma, G=E / (2 * (1 + nu)), nu=nu)[2] / sigma


KI_deep = K_tip.KI[np.abs(theta - 90) < 15].mean()
r_line = np.geomspace(h, 2.0 * a, 40)
s22_line = H.compute_stresses(np.c_[0 * r_line, 0 * r_line, -a - r_line], d_tip)[:, 1] / sigma

fig, ax = plt.subplots(figsize=(6.5, 4))
ax.loglog(r_line, s22_line, "o", ms=4, label="BigWham")
ax.loglog(r_line, s22_penny(r_line), "k-", label="penny-shaped crack, infinite medium")
ax.set_xlabel("$r/a$, distance below the deepest point"); ax.set_ylabel("$\\sigma_{22}/\\sigma$")
ax.legend()

r_tab = a * np.array([0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0])
s22_tab = H.compute_stresses(np.c_[0 * r_tab, 0 * r_tab, -a - r_tab], d_tip)[:, 1] / sigma
print(f"K_I(deepest point) / K_penny = {KI_deep / K_penny:.3f} (Tada: {F_tada(90.0):.3f})")
print("  r/a    s22/sigma   ratio to the penny-shaped crack")
for r_, s_, p_ in zip(r_tab, s22_tab, s22_penny(r_tab)):
    print(f"{r_ / a:5.2f}   {s_:9.4f}   {s_ / p_:.3f}")
```

For $2h \le r \le 0.3a$ the ratio is 1.06 to 1.03, close to the ratio of the stress intensity factors, 1.04 here and 1.025 for {cite}`TaPa00`. At $r = h$, one element from the front, it is 1.07: the piece-wise constant elements overestimate the stress there. Further away the stress decreases faster than in the infinite medium.
