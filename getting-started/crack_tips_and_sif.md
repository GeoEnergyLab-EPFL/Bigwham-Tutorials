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

# Crack tips: tip correction and stress intensity factors

Near the tip of a crack in a linear elastic solid, the displacement discontinuity grows like the square root of the distance $d$ to the tip (2D) or to the front (3D). Piece-wise constant (P0) elements cannot represent this profile: the DD of the tip element is too large, by about a third. The module `bw.fracture` of bigwham4py provides:

- `bw.crack_front(H)`: the tip elements (2D) or front elements (3D) of the crack mesh of an operator, with a local *front frame* at each;
- `H.with_tip_correction()`: the operator $\mathbb{E}_H$ plus a correction of the stiffness of the tip elements, after Ryder and Napier {cite}`RyNa85`, calibrated for each element shape;
- `bw.stress_intensity_factors(H, dd)`: $K_I$, $K_{II}$ (and $K_{III}$ in 3D) at each front element, by displacement correlation.

We test them on a 2D Griffith crack under a pressure (mode I) and under a shear (mode II), with a mesh-refinement study, and on a 3D penny-shaped crack under a pressure and under a shear (modes I, II and III), against the closed-form stress intensity factors.

These functions work with the elastic hypersingular kernels of P0 elements: `2DS0-H`, `3DT0-H`, `3DR0-H` and the half-space kernels `HS-3DT0-H`, `HS-3DR0-H`.

```{code-cell} ipython3
import gmsh
import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial import Delaunay

import bigwham4py as bw
from bwtutorials.solutions.griffith_crack import width_griffith
from bwtutorials.solutions.penny_shaped_crack_uniform import width as width_penny
```

## The near-tip profile and the displacement correlation

In the front frame of a front element ($x_1$ in the plane of the crack, perpendicular to the front and pointing ahead of it; $x_2$ normal to the crack; $x_3 = x_1 \times x_2$ along the front in 3D), the DD near the front is

$$
\Delta u_2 = \frac{8}{E'} K_I \sqrt{\frac{d}{2\pi}}, \qquad
\Delta u_1 = \frac{8}{E'} K_{II} \sqrt{\frac{d}{2\pi}}, \qquad
\Delta u_3 = \frac{8}{E'(1-\nu)} K_{III} \sqrt{\frac{d}{2\pi}},
$$

with $E' = E/(1-\nu^2)$ (plane strain in 2D) and $\Delta \mathbf{u} = \mathbf{u}^+ - \mathbf{u}^-$, the $+$ face being on the side $x_2 > 0$.

`stress_intensity_factors` inverts these relations with the DD of each front element, of size $h$ perpendicular to the front. With the default rule `rule="average"`, the DD of the element is taken as the mean of $\sqrt{d}$ over the element: $\tfrac{2}{3}\sqrt{h}$ for a segment or a rectangle with a side on the front, $\tfrac{8}{15}\sqrt{h}$ for a triangle with an edge on the front. The other rule, `rule="midpoint"`, takes it as the value at the collocation point ($d = h/2$, or $h/3$ for a triangle).

The front frame fixes the signs:

- in 3D, $x_2 = \mathbf{n}$, the element normal, and $x_3 = x_1 \times x_2$. For a penny-shaped crack with normal $+\mathbf{e}_3$, $x_1 = \mathbf{e}_r$, $x_2 = \mathbf{e}_3$ and $x_3 = -\mathbf{e}_\theta$;
- in 2D, $x_3 = \mathbf{e}_3$ and $x_2 = \mathbf{e}_3 \times x_1$. Thus $x_2 = \mathbf{n}$ at the tip ahead of the element direction and $x_2 = -\mathbf{n}$ at the other tip, so that $K_{II}$ has the usual sign at both tips (a crack loaded by a uniform shear has the same $K_{II}$ at both tips).

## The tip correction

The P0 tip element of a $\sqrt{d}$ crack is too open: by about 33 % in 2D, and 42 % for a triangle with an edge on the front (`fracture.py`, measured in BigWham). Its DD then gives a value of $K$ too large by the same factor, and the error spreads to the neighbouring elements. Ryder and Napier {cite}`RyNa85` stiffen the tip element: its stiffness $-\mathbb{E}_H$ is increased by $\alpha E'/(4h)$ in the front frame, with $\alpha = 1/3$ (and a factor $(1-\nu)$ on the mode III component). bigwham4py uses:

- **segments (2D) and rectangles**: the Ryder–Napier correction with $\alpha = 1/3$. A straight front of rectangles is exactly the 2D problem;
- **triangles**: a correction calibrated in BigWham, $\gamma \mathbb{E}_{ee}$ added to the self block $\mathbb{E}_{ee}$ of each front triangle ($\gamma = 0.242$) and of each triangle touching the front by a vertex only ($\gamma = 0.0366$). It was fitted on the opening of penny-shaped and strip cracks (BigWham Status.md, #60).

`H.with_tip_correction()` returns the sum of $\mathbb{E}_H$ and the sparse correction (an `OperatorSum`), which is solved with `bw.solve` and has the same preconditioners. It changes the equations, not the fields: the DD solved with it are used as usual, e.g. in `compute_stresses`.

```{warning}
The correction is opt-in, never applied by default. It assumes a $\sqrt{d}$ profile at the front: it is wrong for a cohesive crack (e.g. a Dugdale crack), whose tips close like $d^{3/2}$. With cohesive tractions, use $\mathbb{E}_H$ alone.
```

## 2D: Griffith crack

A crack $|x_1| < a$ in plane strain, under a uniform pressure $p$ or a uniform shear traction $\tau$ on its faces. With the sign convention of BigWham 2.0 the system is $\mathbb{E}_H\cdot\Delta\mathbf{u} = -(\tau, p)$ in the local frame (shear, normal) of each element. The DD and the stress intensity factors are

$$
\Delta u(x_1) = \frac{4(1-\nu^2)}{E}\, q \sqrt{a^2 - x_1^2}, \qquad K = q\sqrt{\pi a},
$$

with $q = p$ for the opening and $K_I$, $q = \tau$ for the slip and $K_{II}$, at both tips.

```{code-cell} ipython3
G, nu = 1.0, 0.25
E = 2 * G * (1 + nu)
Ep = E / (1 - nu**2)  # plane-strain modulus E'
a = 1.0


def griffith_operator(n):
    """2DS0-H operator of the crack |x1| < a, n equal segments."""
    x = np.linspace(-a, a, n + 1)
    coor = np.c_[x, np.zeros_like(x)]
    conn = np.c_[np.arange(n), np.arange(1, n + 1)]
    return bw.BEMatrix("2DS0-H", coor, conn, [E, nu], max_leaf_size=32, eta=3.0, eps_aca=1e-6,
                       verbose=False)


H = griffith_operator(40)
front = bw.crack_front(H)
print("tip elements:", front.elements)
print("tip points:", front.points.tolist())
print("h:", front.h)
for e, F in zip(front.elements, front.frames):
    print(f"element {e}: x1 = {F[0]}, x2 = {F[1]}")
```

The two tip elements are found (the segments with a free end), with $x_1$ pointing away from the crack at each tip. The element normals are $+\mathbf{e}_2$ (segments from left to right), so $x_2 = \mathbf{n}$ at the right tip and $x_2 = -\mathbf{n}$ at the left tip.

### Mode I: pressure

```{code-cell} ipython3
p = 1.0
n = 40
t = np.zeros((n, 2))
t[:, 1] = p  # local (shear, normal)
b = -t.ravel()  # H . DD = -(tau, p)

H_tip = H.with_tip_correction()
print("operator:", type(H_tip).__name__, "alpha =", H_tip.alpha)
dd0, info0 = bw.solve(H, b, M="ilu", rtol=1e-10)
dd1, info1 = bw.solve(H_tip, b, M="ilu", rtol=1e-10)
assert info0.converged and info1.converged

K_exact = p * np.sqrt(np.pi * a)
K0 = bw.stress_intensity_factors(H, dd0)
K1 = bw.stress_intensity_factors(H_tip, dd1)
K1_mid = bw.stress_intensity_factors(H_tip, dd1, rule="midpoint")
print(f"K_I / K_exact without the correction: {K0.KI / K_exact}")
print(f"K_I / K_exact with the correction:    {K1.KI / K_exact}")
print(f"  (midpoint rule, with the correction: {K1_mid.KI / K_exact})")
print(f"K_II (should be 0): {np.abs(K0.KII).max():.1e}, {np.abs(K1.KII).max():.1e}")
```

The opening near the right tip, against the closed form. For the tip element, the relevant comparison is with the mean of the exact opening over the element (the P0 element carries one value):

```{code-cell} ipython3
xc = H.getCollocationPoints()[:, 0]
w_exact = width_griffith(xc, a, p, G, nu)
w0, w1 = dd0.reshape(-1, 2)[:, 1], dd1.reshape(-1, 2)[:, 1]


def mean_exact_opening(x0, x1):
    """Mean of the exact opening over [x0, x1]."""
    F = lambda x: 0.5 * (x * np.sqrt(a**2 - x**2) + a**2 * np.arcsin(x / a))  # primitive of sqrt(a^2-x^2)
    return 4 * (1 - nu**2) * p / E * (F(x1) - F(x0)) / (x1 - x0)


h = 2 * a / n
w_tip_mean = mean_exact_opening(a - h, a)
print(f"tip element: opening / exact element mean = {w0[-1] / w_tip_mean:.4f} without,"
      f" {w1[-1] / w_tip_mean:.4f} with the correction")
inner = np.abs(xc) < 0.8 * a
rel = lambda w: np.linalg.norm(w[inner] - w_exact[inner]) / np.linalg.norm(w_exact[inner])
print(f"relative L2 error of the opening for |x1| < 0.8 a: {rel(w0):.2e} without, {rel(w1):.2e} with")

xf = np.linspace(0.6, 1.0, 400)
fig, ax = plt.subplots(figsize=(7, 4))
ax.plot(xf, width_griffith(xf, a, p, G, nu), "k-", label="closed form")
edges = np.linspace(-a, a, n + 1)
for w, style, label in ((w0, "C0", "P0, no correction"), (w1, "C3", "P0, tip correction")):
    sel = edges[:-1] >= 0.6 - 1e-12
    ax.stairs(w[sel], edges[np.r_[sel, True]], color=style, label=label)
ax.set_xlabel("$x_1 / a$")
ax.set_ylabel("opening $w$")
ax.set_title("Griffith crack, 40 elements: opening near the tip")
ax.legend()
plt.show()
```

At 40 elements, without the correction, the tip element is 1.335 times too open with respect to the exact element mean, and $K_I$ is too large by 32.5 % (ratio 1.325 at both tips). With the correction, the opening of the tip element equals the exact element mean (ratio 0.9999), $K_I$ is within 0.8 % (0.992), and the error of the opening away from the tips drops from $1.7\times 10^{-2}$ to $7.0\times10^{-5}$: the excess opening of the tip element was polluting the whole crack. These are the values reported in the BigWham release notes (#55: 1.325 → 0.992).

The rule matters: the `"average"` rule matches the corrected elements, whose DD is the element mean of the $\sqrt{d}$ profile. The `"midpoint"` rule applied to the same corrected DD gives 0.936, 6 % low: use the default rule with the correction.

### Mode II: shear

Under a uniform shear $\tau$ along $\mathbf{e}_1$ on the faces, the same steps give $K_{II}$, which should be $+\tau\sqrt{\pi a}$ at both tips:

```{code-cell} ipython3
tau = 1.0
t = np.zeros((n, 2))
t[:, 0] = tau
b = -t.ravel()
dd0, _ = bw.solve(H, b, M="ilu", rtol=1e-10)
dd1, _ = bw.solve(H_tip, b, M="ilu", rtol=1e-10)
K0 = bw.stress_intensity_factors(H, dd0)
K1 = bw.stress_intensity_factors(H_tip, dd1)
print("tip points x1:", K1.points[:, 0])
print(f"K_II / (tau sqrt(pi a)) without the correction: {K0.KII / (tau * np.sqrt(np.pi * a))}")
print(f"K_II / (tau sqrt(pi a)) with the correction:    {K1.KII / (tau * np.sqrt(np.pi * a))}")
print(f"K_I (should be 0): {np.abs(K1.KI).max():.1e}")
```

$K_{II}$ is positive at both tips, with the same ratios as in mode I (1.325 without, 0.992 with the correction): for straight 2D elements the normal and shear components of the self-effect are equal, and the two modes are uncoupled.

### Convergence with refinement

```{code-cell} ipython3
print(f"{'elements':>8s} {'K/K_exact (no corr.)':>21s} {'K/K_exact (corr.)':>18s}"
      f" {'inner error (no corr.)':>23s} {'inner error (corr.)':>20s}")
conv = []
for n in (20, 40, 80, 160):
    Hn = griffith_operator(n)
    b = np.zeros((n, 2))
    b[:, 1] = -p
    b = b.ravel()
    xc = Hn.getCollocationPoints()[:, 0]
    w_exact = width_griffith(xc, a, p, G, nu)
    inner = np.abs(xc) < 0.8 * a
    row = [n]
    for op in (Hn, Hn.with_tip_correction()):
        dd, info = bw.solve(op, b, M="ilu", rtol=1e-10)
        K = bw.stress_intensity_factors(op, dd).KI / K_exact
        w = dd.reshape(-1, 2)[:, 1]
        row += [K[1], np.linalg.norm(w[inner] - w_exact[inner]) / np.linalg.norm(w_exact[inner])]
    conv.append(row)
    print(f"{n:8d} {row[1]:21.4f} {row[3]:18.4f} {row[2]:23.2e} {row[4]:20.2e}")
conv = np.array(conv)
```

- Without the correction, $K_I$ does not converge to the exact value: the ratio stays near 1.32–1.33 at every mesh size, because the tip element is too open by a fixed fraction, whatever its size. The inner opening converges at order 1.
- With the correction, $K_I$ is within 1.3 % at 20 elements and 0.4 % at 160 elements (0.988, 0.992, 0.995, 0.996): it approaches the exact value, slowly. The inner opening converges at order 2 (ratios of about 4 per halving of $h$).

```{code-cell} ipython3
print("ratios of the inner error per halving, with the correction:", conv[:-1, 4] / conv[1:, 4])
print("ratios without the correction:", conv[:-1, 2] / conv[1:, 2])
```

## 3D: penny-shaped crack

A circular crack of radius $a$ in the plane $x_3 = 0$. Under a uniform pressure $p$, {cite}`Sned46`

$$
K_I = \frac{2}{\sqrt{\pi}}\, p\sqrt{a}
$$

along the whole front. We mesh the disk with triangles with the gmsh Python API, and check that the normals are $+\mathbf{e}_3$ (gmsh orients the plane disk this way; otherwise `bw.mesh.flip(conn)` reverses them). The mesh is an inscribed polygon: we compare with the closed form at the radius $a_{eq}$ of the disk of the same area as the mesh.

```{code-cell} ipython3
def gmsh_disk(h, radius=1.0):
    """Triangulated disk of the given radius in the plane x3 = 0, element size h."""
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("penny")
    gmsh.model.occ.addDisk(0, 0, 0, radius, radius)
    gmsh.model.occ.synchronize()
    gmsh.option.setNumber("Mesh.MeshSizeMin", h)
    gmsh.option.setNumber("Mesh.MeshSizeMax", h)
    gmsh.model.mesh.generate(2)
    tags, xyz, _ = gmsh.model.mesh.getNodes()
    _, node_tags = gmsh.model.mesh.getElementsByType(2)  # 3-node triangles
    gmsh.finalize()
    index = np.zeros(int(tags.max()) + 1, dtype=np.int64)
    index[tags.astype(np.int64)] = np.arange(len(tags))
    conn = index[node_tags.astype(np.int64)].reshape(-1, 3)
    used, conn = np.unique(conn, return_inverse=True)  # keep the nodes of the triangles only
    return xyz.reshape(-1, 3)[used], conn.reshape(-1, 3)


def equal_area_radius(coor, conn):
    v = coor[conn]
    return np.sqrt(0.5 * np.cross(v[:, 1] - v[:, 0], v[:, 2] - v[:, 0])[:, 2].sum() / np.pi)


def penny_operator(coor, conn):
    H = bw.BEMatrix("3DT0-H", coor, conn, [E, nu], max_leaf_size=32, eta=3.0, eps_aca=1e-5,
                    verbose=False)
    normals = H.get_element_normals().reshape(-1, 3)
    assert np.allclose(normals, [0.0, 0.0, 1.0]), "normals are not +e3"
    return H


coor, conn = gmsh_disk(0.0625)
H3 = penny_operator(coor, conn)
a_eq = equal_area_radius(coor, conn)
front3 = bw.crack_front(H3)
print(f"{len(conn)} triangles, a_eq = {a_eq:.5f}")
print(f"front triangles (one edge on the front): {len(front3.elements)}, "
      f"touching the front by a vertex: {len(front3.vertex)}, others: {len(front3.others)}")

fig, ax = plt.subplots(figsize=(4.5, 4.5))
ax.triplot(coor[:, 0], coor[:, 1], conn, lw=0.3, color="0.5")
ax.tripcolor(coor[:, 0], coor[:, 1], conn[front3.elements], np.ones(len(front3.elements)),
             cmap="Reds", vmin=0, vmax=1.5)
ax.tripcolor(coor[:, 0], coor[:, 1], conn[front3.vertex], np.ones(len(front3.vertex)),
             cmap="Blues", vmin=0, vmax=1.5)
ax.set_aspect("equal")
ax.set_title("front triangles (red) and vertex triangles (blue)")
plt.show()
```

### Mode I: pressure

```{code-cell} ipython3
def solve_penny(H, traction, correction):
    """Solve for a uniform traction (global components) on the faces: H . DD = -traction."""
    op = H.with_tip_correction() if correction else H
    b = -H.convert_to_local(np.tile(traction, H.shape[0] // 3))
    dd, info = bw.solve(op, b, M="ilu", rtol=1e-10)
    assert info.converged
    return op, dd


KI_exact = 2 * p * np.sqrt(a_eq / np.pi)
sif3 = {}
for correction in (False, True):
    op, dd = solve_penny(H3, [0.0, 0.0, p], correction)
    sif3[correction] = bw.stress_intensity_factors(op, dd)
    r = sif3[correction].KI / KI_exact
    print(f"correction {str(correction):5s}: K_I / K_exact mean {r.mean():.4f}, min {r.min():.4f},"
          f" max {r.max():.4f}, std {r.std():.4f}; |K_II|, |K_III| max"
          f" {np.abs(sif3[correction].KII).max():.1e}, {np.abs(sif3[correction].KIII).max():.1e}")
    if correction:
        xc = H3.getCollocationPoints()
        w = H3.convert_to_global(dd).reshape(-1, 3)[:, 2]
        w_ex = width_penny(np.hypot(xc[:, 0], xc[:, 1]), a_eq, p, G, nu)
        print(f"  opening: relative L2 error {np.linalg.norm(w - w_ex) / np.linalg.norm(w_ex):.2e}")

fig, ax = plt.subplots(figsize=(7, 3.5))
for correction, c, label in ((False, "C0", "no correction"), (True, "C3", "tip correction")):
    s = sif3[correction]
    theta = np.degrees(np.arctan2(s.points[:, 1], s.points[:, 0]))
    order = np.argsort(theta)
    ax.plot(theta[order], s.KI[order] / KI_exact, ".-", color=c, label=label)
ax.axhline(1.0, color="k", lw=0.8)
ax.set_xlabel(r"polar angle $\theta$ of the front element (degrees)")
ax.set_ylabel(r"$K_I / K_I^{exact}$")
ax.set_title("penny-shaped crack under pressure, gmsh mesh h = a/16")
ax.legend()
plt.show()
```

Without the correction, $K_I$ is too large by 39 % on average (ratios 1.365 to 1.444), as expected from front triangles about 40 % too open. With the correction, the mean is 1.006, each front element is between 0.983 and 1.038, and the relative $L_2$ error of the opening drops to $5.3\times10^{-3}$. The scatter follows the shapes of the front triangles of the unstructured mesh.

The convergence of the mean and of the scatter with the element size, and the effect of the mesh: the same crack meshed with concentric rings of nodes (the mesh of the notebook on solvers):

```{code-cell} ipython3
def disk_triangles(n_rings, radius=1.0):
    """Disk: the centre and n_rings rings of 6k nodes, Delaunay triangles, normal +e3."""
    pts = [np.zeros(2)]
    for k in range(1, n_rings + 1):
        t = 2 * np.pi * np.arange(6 * k) / (6 * k)
        pts.append(k * radius / n_rings * np.c_[np.cos(t), np.sin(t)])
    xy = np.vstack(pts)
    conn = Delaunay(xy).simplices.copy()
    d1, d2 = xy[conn[:, 1]] - xy[conn[:, 0]], xy[conn[:, 2]] - xy[conn[:, 0]]
    clockwise = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0] < 0
    conn[clockwise] = conn[clockwise][:, [0, 2, 1]]
    return np.c_[xy, np.zeros(len(xy))], conn


meshes = {"gmsh h = a/10": gmsh_disk(0.1), "gmsh h = a/16": (coor, conn),
          "gmsh h = a/25": gmsh_disk(0.04), "rings, 16": disk_triangles(16)}
print(f"{'mesh':15s} {'triangles':>9s} {'mean (no corr.)':>15s} {'mean':>7s} {'min':>7s} {'max':>7s}"
      f" {'std':>7s} {'within 2 %':>10s}")
ring_sif = None
for name, (cm, cn) in meshes.items():
    Hm = penny_operator(cm, cn)
    K_ex = 2 * p * np.sqrt(equal_area_radius(cm, cn) / np.pi)
    op, dd = solve_penny(Hm, [0.0, 0.0, p], False)
    r0 = bw.stress_intensity_factors(op, dd).KI / K_ex
    op, dd = solve_penny(Hm, [0.0, 0.0, p], True)
    s = bw.stress_intensity_factors(op, dd)
    r = s.KI / K_ex
    if name.startswith("rings"):
        ring_sif = (s, r)
    print(f"{name:15s} {len(cn):9d} {r0.mean():15.4f} {r.mean():7.4f} {r.min():7.4f} {r.max():7.4f}"
          f" {r.std():7.4f} {np.mean(np.abs(r - 1) < 0.02):10.0%}")
```

With the correction, on the three gmsh meshes the mean of $K_I$ is within 1 % of the exact value and the standard deviation along the front is about 1 %; the extreme values (about $-2.5$ % and $+4$ %) do not decrease with refinement. They depend on the shape of the individual front triangles, not on their size. On the ring mesh, the mean is 0.995 and 88 % of the front elements are within 2 %, but a few are 5 % low (minimum 0.948):

```{code-cell} ipython3
s, r = ring_sif
theta = np.degrees(np.arctan2(s.points[:, 1], s.points[:, 0]))
low = r < 0.97
print("front elements more than 3 % low, polar angles (degrees):", np.sort(np.round(theta[low], 1)))
```

These twelve elements lie on either side of the six directions $0°$, $\pm 60°$, $\pm 120°$ and $180°$, where the triangles between the two outer rings change orientation (the hexagonal structure of the ring mesh). Without the correction, the ratio is 1.39–1.41 on every mesh: the correction removes the bias, and the remaining scatter, a few per cent, is the accuracy to expect from P0 triangles at the front.

### Modes II and III: shear

Under a uniform shear $\tau$ along $\mathbf{e}_1$ on the faces, the stress intensity factors in the front frame ($x_1 = \mathbf{e}_r$, $x_2 = \mathbf{e}_3$, $x_3 = -\mathbf{e}_\theta$) are {cite}`KaSi75`

$$
K_{II} = \frac{4\tau}{2-\nu}\sqrt{\frac{a}{\pi}}\cos\theta, \qquad
K_{III} = \frac{4(1-\nu)\tau}{2-\nu}\sqrt{\frac{a}{\pi}}\sin\theta .
$$

The sign of $K_{III}$ follows from the frame: the slip is along $\mathbf{e}_1$, whose component on $x_3 = -\mathbf{e}_\theta$ is $\sin\theta$. In a frame with $x_3 = +\mathbf{e}_\theta$ (that of Kassir and Sih), $K_{III}$ changes sign.

```{code-cell} ipython3
c = 4 * tau / (2 - nu) * np.sqrt(a_eq / np.pi)
fig, axes = plt.subplots(1, 2, figsize=(11, 3.5), sharex=True)
for correction, col, label in ((False, "C0", "no correction"), (True, "C3", "tip correction")):
    op, dd = solve_penny(H3, [tau, 0.0, 0.0], correction)
    s = bw.stress_intensity_factors(op, dd)
    theta = np.arctan2(s.points[:, 1], s.points[:, 0])
    KII_ex, KIII_ex = c * np.cos(theta), c * (1 - nu) * np.sin(theta)
    eII = np.abs(s.KII - KII_ex).max() / c
    eIII = np.abs(s.KIII - KIII_ex).max() / (c * (1 - nu))
    m2, m3 = np.abs(KII_ex) > 0.5 * c, np.abs(KIII_ex) > 0.5 * c * (1 - nu)
    print(f"correction {str(correction):5s}: K_II / exact mean {np.mean(s.KII[m2] / KII_ex[m2]):.4f},"
          f" K_III / exact mean {np.mean(s.KIII[m3] / KIII_ex[m3]):.4f} (where |K| > half its maximum);"
          f" max error / max K: {eII:.3f} (II), {eIII:.3f} (III); |K_I| max {np.abs(s.KI).max():.1e}")
    order = np.argsort(theta)
    axes[0].plot(np.degrees(theta[order]), s.KII[order] / c, ".", color=col, ms=4, label=label)
    axes[1].plot(np.degrees(theta[order]), s.KIII[order] / c, ".", color=col, ms=4, label=label)
th = np.linspace(-np.pi, np.pi, 200)
axes[0].plot(np.degrees(th), np.cos(th), "k-", label="closed form")
axes[1].plot(np.degrees(th), (1 - nu) * np.sin(th), "k-", label="closed form")
axes[0].set_ylabel(r"$K_{II}\,(2-\nu)\,/\,(4\tau\sqrt{a/\pi})$")
axes[1].set_ylabel(r"$K_{III}\,(2-\nu)\,/\,(4\tau\sqrt{a/\pi})$")
for ax in axes:
    ax.set_xlabel(r"$\theta$ (degrees)")
    ax.legend(fontsize=8)
plt.tight_layout()
plt.show()
```

With the correction, $K_{II}$ and $K_{III}$ follow the closed form with the expected signs, and the mean ratios are 1.007 ($K_{II}$) and 0.995 ($K_{III}$) where the factor is larger than half its maximum. Without it, they are 1.36 and 1.43. With the correction, the largest pointwise errors are 3.1 % ($K_{II}$) and 3.4 % ($K_{III}$) of the maximum value; $K_I$ vanishes (below $10^{-15}$). BigWham's own calibration reports mode II within 0.996–1.020 and mode III within 0.945–1.015 at $\nu = 0.25$ (Status.md, #60).

## Summary

- `bw.crack_front(H)` finds the tip and front elements of a P0 crack mesh and their front frames; `bw.stress_intensity_factors(H, dd)` returns $K_I$, $K_{II}$ (and $K_{III}$) by displacement correlation with the DD of these elements, with signs fixed by the front frame.
- Without the tip correction, the P0 tip elements are too open, and $K$ is biased high by a mesh-independent factor: 1.325 in 2D (Griffith, every mesh), about 1.39–1.41 on 3D triangles. Refining the mesh does not remove it.
- With `H.with_tip_correction()`: in 2D, $K$ within 0.8 % at 40 elements, converging toward the exact value, and the inner opening converging at order 2 instead of 1; in 3D, on triangles, the mean of $K_I$, $K_{II}$, $K_{III}$ within 1 % and each front element within a few per cent (about 4 % on the gmsh meshes, 5 % at twelve elements of the ring mesh).
- The correction is opt-in, and not for cohesive cracks, whose tips close like $d^{3/2}$.
