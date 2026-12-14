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

# The BEMatrix object: kernels, frames, fields at points, saving and loading

The first tutorial solved a Griffith crack with a `BEMatrix` and `bw.solve`. This notebook goes through the rest of the toolbox of the `BEMatrix` class of `bigwham4py`:

1. the kernels of the build (`bw.list_kernels()`);
2. square and rectangular matrices (a receiver mesh, or receiver points), and the parameters of the hierarchical matrix;
3. the local frames of the elements and the conversions between local and global components;
4. displacements, stresses and displacement gradients at points, from a solution;
5. saving an operator to a file and loading it back.

Each feature is checked against a reference: a closed-form solution, finite differences, or an independent computation with another method of the library.

```{code-cell} ipython3
import os
import tempfile
import time

import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial import Delaunay

import bigwham4py as bw
from bigwham4py import BEMatrix
from bwtutorials.solutions.griffith_crack import displacement_griffith, stress_griffith, width_griffith
from bwtutorials.solutions.penny_shaped_crack_uniform import width as width_penny

G = 1.0                  # shear modulus
nu = 0.25                # Poisson's ratio
E = 2 * G * (1 + nu)     # Young's modulus
elas_prop = np.array([E, nu])
```

## The kernels of the build

`bw.list_kernels()` returns the kernel table of the compiled library, one dictionary per kernel. The keys are documented in its docstring: the name and its aliases, the properties to pass (in order), the spatial dimension, whether one mesh gives a square matrix or the receivers are points, which fields can be computed at points from a solution, the type of the source (displacement discontinuity or traction), and whether the kernel is for a half space. We print a compact view.

```{code-cell} ipython3
kernels = bw.list_kernels()
print(f"{len(kernels)} kernels; keys: {list(kernels[0].keys())}\n")

def yn(b):
    return "x" if b else "."

print(f"{'name':16s} {'dim':>3s}  {'source':8s} {'receivers':9s} {'u':>2s} {'sig':>3s} {'grad':>4s} {'HS':>2s}  properties")
for k in kernels:
    src = "DD" if k["source"] == "displacement discontinuity" else "traction"
    rec = "points" if k["point_receivers"] else "elements"
    print(f"{k['name']:16s} {k['dimension']:3d}  {src:8s} {rec:9s} {yn(k['displacement']):>2s} "
          f"{yn(k['stress']):>3s} {yn(k['displacement_gradient']):>4s} {yn(k['half_space']):>2s}  {', '.join(k['properties'])}")
```

The names follow `<element>-<type>` for element-to-element kernels and `<element>-<point>-<type>` for kernels with point receivers (BigWham `docs/kernel_conventions.md`, §2 and §5). The types are:

- `H`: traction $\boldsymbol{\sigma}\cdot\mathbf{n}$ at the receiver due to a displacement discontinuity (DD), the hypersingular operator of crack problems;
- `T`: displacement due to a DD (double layer);
- `U`: displacement due to a traction (single layer);
- `Tadj`: traction due to a traction (adjoint double layer).

The columns `u`, `sig` and `grad` say whether `compute_displacements`, `compute_stresses` and `compute_displacement_gradients` are available for the kernel. The displacement gradient is implemented for the 3D piece-wise constant elements (triangles `3DT0`, rectangles `3DR0`) only; the simplified 3D (`S3DS0`), axisymmetric (`Axi3DS0`) and quadratic triangle (`3DT6`) kernels provide the matrix but no field at points. The full row of one kernel:

```{code-cell} ipython3
print([k for k in kernels if k["name"] == "S3DS0-H"][0])
```

`S3DS0-H` takes a third property, the height of the fracture, after $E$ and $\nu$.

+++

## Building a BEMatrix

### Square matrix and hierarchical-matrix parameters

One mesh gives a square matrix: the receivers are the collocation points of the source elements. The constructor is

```python
BEMatrix(kernel, coor, conn, properties, max_leaf_size=32, eta=3.0, eps_aca=1e-3,
         n_openMP_threads=8, verbose=True, ...)
```

where three parameters control the hierarchical matrix:

- `max_leaf_size`: the largest number of collocation points in a leaf of the cluster tree;
- `eta`: the admissibility parameter: a pair of clusters whose distance is larger than about their diameter divided by `eta` is approximated by a low-rank block; `eta=0` gives a dense matrix;
- `eps_aca`: the relative tolerance of the adaptive cross approximation (ACA) of the low-rank blocks.

We build the operator of a straight crack of 1000 elements, dense (`eta=0`) and compressed with two values of `eps_aca`, and compare the compressed mat-vecs with the dense one for a random vector.

```{code-cell} ipython3
def straight_crack(n, a=1.0):
    """Segment |x| < a on y = 0, n equal elements (normal +e_2)."""
    x = np.linspace(-a, a, n + 1)
    return np.c_[x, np.zeros_like(x)], np.c_[np.arange(n), np.arange(1, n + 1)]

coor, conn = straight_crack(1000)
H_dense = BEMatrix("2DS0-H", coor, conn, elas_prop, max_leaf_size=32, eta=0.0, verbose=False)
x = np.random.default_rng(0).normal(size=H_dense.shape[1])
y_dense = H_dense @ x
print(f"dense: shape {H_dense.shape}, compression {H_dense.getCompression():.3f}")
for eps in [1e-3, 1e-5]:
    Hc = BEMatrix("2DS0-H", coor, conn, elas_prop, max_leaf_size=32, eta=3.0, eps_aca=eps, verbose=False)
    err = np.linalg.norm(Hc @ x - y_dense) / np.linalg.norm(y_dense)
    print(f"eta = 3, eps_aca = {eps:.0e}: compression {Hc.getCompression():.3f}, "
          f"relative mat-vec error {err:.1e}")
```

With `eta=3`, the H-matrix stores about 15 % of the entries of the dense matrix, and the relative error of the mat-vec ($2\times10^{-8}$ and $5\times10^{-10}$) is far below `eps_aca`, which bounds the error of each low-rank block, not of the product. A smaller `eps_aca` costs a little more storage. The pattern of the last matrix: the full-rank blocks (near field, along the diagonal) and the low-rank blocks (far field) are shown in two colours.

```{code-cell} ipython3
fig = Hc.plotPattern()
fig.axes[0].set_title("H-matrix pattern, 2DS0-H, 1000 elements")
plt.show()
print(f"number of OpenMP threads used: {Hc.get_omp_threads()}")
print(f"spatial dimension {Hc.getSpatialDimension()}, dof per collocation point {Hc.getDofDimension()}, "
      f"square: {Hc.is_square}")
```

`n_openMP_threads` (default 8) sets the number of threads of the build, the mat-vec and the fields at points; `get_omp_threads()` returns it. The matrix is ordered as the mesh: the unknowns of element $e$ are at rows $2e, 2e+1$ in 2D ($3e, \dots, 3e+2$ in 3D). BigWham reorders the collocation points internally for the clustering (`getPermutation()`), but the input and output vectors are always in the order of the mesh.

### Rectangular matrix: a receiver mesh

Passing a receiver mesh with the keyword arguments `coor_rec` and `conn_rec` gives a rectangular matrix: the effect of the DD of the source elements at the collocation points of the receiver elements. Its rows are in the local frames of the receiver elements, as for a square matrix. As an example, the receiver is a segment inclined at 45°, above the crack, and we compute the traction on it due to the opening of a Griffith crack.

```{code-cell} ipython3
coor, conn = straight_crack(200)
H = BEMatrix("2DS0-H", coor, conn, elas_prop, max_leaf_size=32, eta=3.0, eps_aca=1e-4, verbose=False)
dd_griffith = np.zeros(H.shape[1])
xc = H.getCollocationPoints()[:, 0]
dd_griffith[1::2] = width_griffith(xc, a=1.0, sig=1.0, G=G, nu=nu)   # analytical opening

s_rec = np.linspace(0.0, 1.0, 11)
coor_rec = np.c_[0.5 + s_rec / np.sqrt(2), 0.3 + s_rec / np.sqrt(2)]
conn_rec = np.c_[np.arange(10), np.arange(1, 11)]
H_rec = BEMatrix("2DS0-H", coor, conn, elas_prop, verbose=False, coor_rec=coor_rec, conn_rec=conn_rec)
print(f"shape {H_rec.shape}, square: {H_rec.is_square}")
t_rec = (H_rec @ dd_griffith).reshape(-1, 2)   # (t_s, t_n) on each receiver element
```

The same traction follows from the stresses at the receiver collocation points (`compute_stresses`, below) projected on the frame of the receiver, $t_s = \mathbf{s}\cdot\boldsymbol{\sigma}\cdot\mathbf{n}$ and $t_n = \mathbf{n}\cdot\boldsymbol{\sigma}\cdot\mathbf{n}$, with $\mathbf{s} = (1,1)/\sqrt{2}$ and $\mathbf{n} = \mathbf{e}_3\times\mathbf{s} = (-1,1)/\sqrt{2}$:

```{code-cell} ipython3
sig = H.compute_stresses(H_rec.getCollocationPoints(), dd_griffith)   # (s11, s22, s12)
S = np.stack([np.c_[sig[:, 0], sig[:, 2]], np.c_[sig[:, 2], sig[:, 1]]], axis=1)   # (n, 2, 2)
s_vec, n_vec = np.array([1.0, 1.0]) / np.sqrt(2), np.array([-1.0, 1.0]) / np.sqrt(2)
t_check = np.c_[s_vec @ S @ n_vec, n_vec @ S @ n_vec]
print(f"max |t(H_rec) - t(stresses)| = {np.abs(t_rec - t_check).max():.1e} "
      f"(max |t| = {np.abs(t_check).max():.2f})")
```

The two agree to round-off: the rectangular matrix is the same operator as the stresses at points, contracted with the normal of the receiver.

### Rectangular matrix: receiver points

The kernels with point receivers (`2DS0-2DP-T`, `3DT0-3DP-T`, ...; column `receivers` = `points` above) take the receiver coordinates as `coor_rec` alone, without `conn_rec`. The `T` kernel gives the displacement at the points due to the DD of the source elements, with rows in **global** axes. It is the matrix form of `compute_displacements`: useful when the displacement at the same points is needed for many DD vectors (e.g. at every time step of a simulation).

```{code-cell} ipython3
pts = np.c_[np.linspace(-2.0, 2.0, 9), np.full(9, 0.5)]
H_pts = BEMatrix("2DS0-2DP-T", coor, conn, elas_prop, verbose=False, coor_rec=pts)
print(f"shape {H_pts.shape} = (2 x {len(pts)} points, 2 x {len(conn)} elements)")
u_matrix = (H_pts @ dd_griffith).reshape(-1, 2)
u_points = H.compute_displacements(pts, dd_griffith)
print(f"max |u(H_pts) - u(compute_displacements)| = {np.abs(u_matrix - u_points).max():.1e}")
```

Only the displacement kernels (`T`, `U`) exist with point receivers: the H-matrix uses square blocks, and the stresses at points are computed with `compute_stresses` (`docs/kernel_conventions.md`, §5).

+++

## Element frames

BigWham writes the equations and the unknowns in the local frame of each element (`docs/kernel_conventions.md`, §1):

- 2D: a segment from node A to node B has the tangent $\mathbf{s} = (\mathbf{B}-\mathbf{A})/|\mathbf{B}-\mathbf{A}|$ and the normal $\mathbf{n} = \mathbf{e}_3\times\mathbf{s} = (-s_2, s_1)$;
- 3D: a triangle $(\mathbf{v}_1,\mathbf{v}_2,\mathbf{v}_3)$ has $\mathbf{s}_1 = (\mathbf{v}_2-\mathbf{v}_1)/|\mathbf{v}_2-\mathbf{v}_1|$, $\mathbf{n}\propto(\mathbf{v}_2-\mathbf{v}_1)\times(\mathbf{v}_3-\mathbf{v}_1)$ (the vertices are counterclockwise seen from the + side) and $\mathbf{s}_2 = \mathbf{n}\times\mathbf{s}_1$.

The normal component is always the last one. `get_rotation_matrix()` returns, for each element, the matrix $\mathbf{R}_e$ whose rows are $(\mathbf{s},\mathbf{n})$ in 2D, $(\mathbf{s}_1,\mathbf{s}_2,\mathbf{n})$ in 3D, flattened; local components are $\mathbf{v}' = \mathbf{R}_e\,\mathbf{v}$. `get_element_normals()` returns the normals, flattened. `convert_to_local` and `convert_to_global` apply $\mathbf{R}_e$ and $\mathbf{R}_e^T$ to a vector with one component vector per collocation point (`convert_to_local` uses the source mesh, `convert_to_global` the receiver mesh: the same for a square matrix).

### An inclined crack in 2D

We mesh a crack of half-length $a=1$ inclined at $\theta = 30°$, loaded by an internal pressure $p=1$: $\mathbf{H}\cdot\Delta\mathbf{u} = -(0, p)$ in the local frame of each element, whatever the inclination.

```{code-cell} ipython3
theta = np.deg2rad(30.0)
n_el = 200
s_nodes = np.linspace(-1.0, 1.0, n_el + 1)
coor_inc = np.c_[s_nodes * np.cos(theta), s_nodes * np.sin(theta)]
conn_inc = np.c_[np.arange(n_el), np.arange(1, n_el + 1)]
H_inc = BEMatrix("2DS0-H", coor_inc, conn_inc, elas_prop, max_leaf_size=32, eta=3.0, eps_aca=1e-4, verbose=False)

R = H_inc.get_rotation_matrix().reshape(-1, 2, 2)
normals = H_inc.get_element_normals().reshape(-1, 2)
print("rotation matrix of element 0 (rows s, n):\n", R[0])
print("normal of element 0:", normals[0], " expected (-sin, cos):", np.array([-np.sin(theta), np.cos(theta)]))
```

We first check the conversions on a random vector: the round trip local → global gives the vector back, and the normal local component equals $\mathbf{v}\cdot\mathbf{n}$.

```{code-cell} ipython3
v = np.random.default_rng(1).normal(size=H_inc.shape[0])        # one 2D vector per collocation point
v_loc = H_inc.convert_to_local(v)
print(f"max |global(local(v)) - v| = {np.abs(H_inc.convert_to_global(v_loc) - v).max():.1e}")
print(f"max |v'_n - v.n|           = {np.abs(v_loc[1::2] - np.sum(v.reshape(-1, 2) * normals, axis=1)).max():.1e}")
print(f"max |v' - R v|             = {np.abs(v_loc.reshape(-1, 2) - np.einsum('eij,ej->ei', R, v.reshape(-1, 2))).max():.1e}")
```

We then solve the pressurised crack. The local DD is (slip, opening); the opening is compared with the Griffith solution $w = 4(1-\nu^2)p\sqrt{a^2-s^2}/E$, $s$ the abscissa along the crack, and `convert_to_global` gives the global DD vector, $\Delta\mathbf{u} = w\,\mathbf{n}$.

```{code-cell} ipython3
t_loc = np.zeros(H_inc.shape[0])
t_loc[1::2] = -1.0                        # -(t_s, t_n) = -(0, p)
d_loc, info = bw.solve(H_inc, t_loc, M="ilu", rtol=1e-10)
d_loc = d_loc.reshape(-1, 2)
s_col = H_inc.getCollocationPoints() @ np.array([np.cos(theta), np.sin(theta)])   # abscissa along the crack
w_ref = width_griffith(s_col, a=1.0, sig=1.0, G=G, nu=nu)
d_glob = H_inc.convert_to_global(d_loc.ravel()).reshape(-1, 2)

inner = np.abs(s_col) < 0.9
print(f"GMRES iterations: {info.iterations}; max |slip| = {np.abs(d_loc[:, 0]).max():.1e}")
print(f"opening error / w(0): {np.abs(d_loc[:, 1] - w_ref).max() / w_ref.max():.1e} (all elements), "
      f"{np.abs(d_loc[inner, 1] - w_ref[inner]).max() / w_ref.max():.1e} (|s| < 0.9 a)")
print(f"max |global DD - w n| = {np.abs(d_glob - w_ref[:, None] * normals).max() / w_ref.max():.1e} (scaled by w(0))")
```

The slip vanishes to round-off. The error of the opening, 2.5 % of $w(0)$ on the tip elements and 0.6 % for $|s|<0.9a$, is the discretisation error of 200 piece-wise constant elements: a horizontal crack with the same mesh gives the same errors to $10^{-15}$ (with 1000 elements, as in the first tutorial, they drop to 1.1 % and 0.1 %). The global DD vector differs from $w\,\mathbf{n}$ by the same discretisation error, `convert_to_global` itself being exact to round-off.

### A tilted triangle in 3D

```{code-cell} ipython3
tri = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.2], [0.3, 0.9, 0.5]])
H_tri = BEMatrix("3DT0-H", tri, np.array([[0, 1, 2]]), elas_prop, verbose=False)
R3 = H_tri.get_rotation_matrix().reshape(3, 3)
s1 = (tri[1] - tri[0]) / np.linalg.norm(tri[1] - tri[0])
n3 = np.cross(tri[1] - tri[0], tri[2] - tri[0]); n3 /= np.linalg.norm(n3)
print("rows of R (s1, s2, n):\n", R3)
print(f"|s1 - (v2-v1)/|v2-v1|| = {np.linalg.norm(R3[0] - s1):.1e}, |n - n_cross| = {np.linalg.norm(R3[2] - n3):.1e}, "
      f"|s2 - n x s1| = {np.linalg.norm(R3[1] - np.cross(n3, s1)):.1e}")
print(f"collocation point {H_tri.getCollocationPoints()[0]}, centroid {tri.mean(axis=0)}")

v3 = np.array([0.3, -0.2, 1.1])
v3_loc = H_tri.convert_to_local(v3)
print(f"local components {v3_loc}; v.n = {v3 @ n3:.6f}; "
      f"|global(local(v)) - v| = {np.linalg.norm(H_tri.convert_to_global(v3_loc) - v3):.1e}")
```

The collocation point of a piece-wise constant element is its centroid (`getCollocationPoints()`; `getMeshCollocationPoints()` is an alias kept for older scripts).

+++

## Fields at points from a solution

`compute_displacements(points, dd)` and `compute_stresses(points, dd)` return the displacement and stress induced at points by a DD vector `dd` given in the local frames of the elements (the solution of `bw.solve`). The outputs are in **global** axes: displacements $(n,\mathrm{dim})$, stresses $(n,3)$ ordered $(\sigma_{11},\sigma_{22},\sigma_{12})$ in 2D and $(n,6)$ ordered $(\sigma_{11},\sigma_{22},\sigma_{33},\sigma_{12},\sigma_{13},\sigma_{23})$ in 3D. They are the fields of the DD alone: the remote stress of the problem must be added to obtain the total stress.

### Griffith crack, from the BEM solution

We solve the traction-free Griffith crack under the remote tension $\sigma_{22}^\infty = 1$ ($\mathbf{H}\cdot\Delta\mathbf{u} = -\boldsymbol{\sigma}^\infty\cdot\mathbf{n}$) on 200 elements, with and without the tip correction of {cite}`RyNa85` (`with_tip_correction()`), and compare the fields at a few points off the crack with the closed-form perturbation fields of `bwtutorials.solutions.griffith_crack` (Westergaard's solution, crack-induced part).

```{code-cell} ipython3
rhs = np.zeros(H.shape[0])
rhs[1::2] = -1.0
d_plain, _ = bw.solve(H, rhs, M="ilu", rtol=1e-10)
d_tip, _ = bw.solve(H.with_tip_correction(), rhs, M="ilu", rtol=1e-10)

obs = np.array([[0.0, 0.5], [0.5, 0.5], [1.5, 0.2], [-2.0, 1.0], [0.0, -0.3], [1.2, 0.0]])
z = obs[:, 0] + 1j * obs[:, 1]
u_ref = np.column_stack(displacement_griffith(z, a=1.0, sig=1.0, G=G, nu=nu))   # (u1, u2)
s_ref = np.column_stack(stress_griffith(z, a=1.0, sig=1.0, nu=nu))              # (s11, s22, s12)

for label, d in [("no tip correction", d_plain), ("tip correction", d_tip)]:
    u = H.compute_displacements(obs, d)
    s = H.compute_stresses(obs, d)
    eu = np.abs(u - u_ref).max(axis=1) / np.abs(u_ref).max()
    es = np.abs(s - s_ref).max(axis=1)
    print(f"{label}:")
    for p, a_, b_ in zip(obs, eu, es):
        print(f"   x = ({p[0]:5.2f}, {p[1]:5.2f}): displacement error {a_:.1e}, stress error {b_:.1e}")
```

The displacement error is scaled by the largest displacement of the set, the stress error is absolute (in units of $\sigma_{22}^\infty$). Without the tip correction, the error is a few $10^{-3}$, and $10^{-2}$ in stress at $(1.2, 0)$, a point on the crack line $0.2a$ ahead of the tip: it is the error of the computed DD, too large on the tip elements, seen through the representation integral. With the correction, the error drops to $10^{-5}$ (displacement) and $2\times10^{-4}$ (stress). The fields at points are thus as accurate as the DD from which they are computed.

### Displacement gradients in 3D

`compute_displacement_gradients(points, dd)` returns an $(n,3,3)$ array, entry $[p,i,l] = \partial u_i/\partial x_l$ at point $p$ in global axes (3D piece-wise constant elements only). We check it on the tilted triangle with a DD $(0.3,-0.2,1.0)$ (local components) against central finite differences of `compute_displacements` with a step $h = 10^{-4}$, at six random points around the element, then with $h/2$.

```{code-cell} ipython3
dd_tri = np.array([0.3, -0.2, 1.0])
pts3 = H_tri.getCollocationPoints() + np.random.default_rng(2).normal(scale=0.5, size=(6, 3))
grad = H_tri.compute_displacement_gradients(pts3, dd_tri)

print(f"gradient shape {grad.shape}")
for h in [1e-4, 5e-5]:
    grad_fd = np.zeros_like(grad)
    for l in range(3):
        e = np.zeros(3); e[l] = h
        grad_fd[:, :, l] = (H_tri.compute_displacements(pts3 + e, dd_tri)
                            - H_tri.compute_displacements(pts3 - e, dd_tri)) / (2 * h)
    rel = np.abs(grad - grad_fd).max(axis=(1, 2)) / np.abs(grad).max(axis=(1, 2))
    print(f"h = {h:.0e}: relative difference with finite differences, per point: {np.array2string(rel, precision=1)}")
```

The difference, from $2\times10^{-8}$ to $6\times10^{-6}$ depending on the point, is divided by 4 when $h$ is halved: it is the $O(h^2)$ truncation error of the finite differences, and the gradient of BigWham is exact to that level. The gradient is also consistent with the stresses: Hooke's law applied to the symmetric part of the gradient gives `compute_stresses` to round-off.

```{code-cell} ipython3
lam = 2 * G * nu / (1 - 2 * nu)
eps_t = 0.5 * (grad + grad.transpose(0, 2, 1))
sig_t = lam * np.trace(eps_t, axis1=1, axis2=2)[:, None, None] * np.eye(3) + 2 * G * eps_t
sig_hooke = np.c_[sig_t[:, 0, 0], sig_t[:, 1, 1], sig_t[:, 2, 2], sig_t[:, 0, 1], sig_t[:, 0, 2], sig_t[:, 1, 2]]
sig_bw = H_tri.compute_stresses(pts3, dd_tri)
print(f"max |sigma(Hooke, gradient) - sigma(compute_stresses)| / max |sigma| = "
      f"{np.abs(sig_hooke - sig_bw).max() / np.abs(sig_bw).max():.1e}")
```

### Points on an element

The fields are singular on the elements: a point lying on an element is a geometry error, and BigWham returns NaN there rather than an exception (`docs/kernel_conventions.md`, §4). We take a triangle in the plane $x_3=0$ and a segment on $x_2=0$.

```{code-cell} ipython3
tri0 = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.3, 0.9, 0.0]])
H_tri0 = BEMatrix("3DT0-H", tri0, np.array([[0, 1, 2]]), elas_prop, verbose=False)
p3 = np.array([[0.4, 0.3, 0.0],        # on the triangle
               [0.4, 0.3, 1e-12],      # just above it
               [2.0, 2.0, 0.0]])       # in its plane, outside it
print("3D displacements:\n", H_tri0.compute_displacements(p3, dd_tri))
print("3D gradient at the first point is NaN:", np.isnan(H_tri0.compute_displacement_gradients(p3, dd_tri)[0]).all())
p2 = np.array([[0.0025, 0.0], [1.5, 0.0]])   # on an element of the straight crack; on the crack line, outside the crack
print("2D stresses:\n", H.compute_stresses(p2, d_plain))
```

A point exactly on the element gives NaN; a point just off it gives the limit on that side; a point in the plane of the element but outside it is regular. For an inclined element, the local normal coordinate of a point given by its global coordinates is computed with round-off (for the tilted triangle above, the collocation point has $x_3' \approx -3\times10^{-17}$, not 0): such a point is not detected and returns the limit on the side selected by the round-off. Points on (or very close to) the elements should therefore be avoided, not relied on to give NaN.

+++

## Saving and loading an operator

Building an H-matrix is the most expensive step of most computations. `BEMatrix.save(filename)` writes the operator (kernel, properties, meshes, build options, and the blocks of the H-matrix) to a `.bwh` file; `BEMatrix.load(filename)` reads it back without clustering or ACA, and every method works on the loaded operator as on the saved one. `bw.read_operator_metadata(filename)` reads only the header. The format is described in BigWham `docs/hmat_file_format.md` (a JSON header and raw little-endian arrays, readable with numpy alone).

We take a penny-shaped crack of radius $a = 1$ meshed with 3750 triangles (the centre and 25 rings of nodes, Delaunay triangles, the same mesh as the BigWham benchmarks), and build two operators: the full-space kernel `3DT0-H`, and the half-space kernel `HS-3DT0-H` with the crack at depth 1 below the free surface (the half-space kernels are about two orders of magnitude more expensive per entry). The files are written in a temporary directory, removed at the end.

```{code-cell} ipython3
def disk_triangles(n_rings, a=1.0, depth=0.0):
    """Disk of radius a in the plane x3 = -depth: the centre and n_rings rings of 6k nodes,
    Delaunay triangles, counterclockwise seen from +x3 (normal +e_3)."""
    xy = [np.zeros(2)]
    for k in range(1, n_rings + 1):
        t = 2 * np.pi * np.arange(6 * k) / (6 * k)
        xy.append(k * a / n_rings * np.c_[np.cos(t), np.sin(t)])
    xy = np.vstack(xy)
    conn = Delaunay(xy).simplices.copy()
    d1, d2 = xy[conn[:, 1]] - xy[conn[:, 0]], xy[conn[:, 2]] - xy[conn[:, 0]]
    cw = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0] < 0
    conn[cw] = conn[cw][:, [0, 2, 1]]
    return np.c_[xy, np.full(len(xy), -depth)], conn

coor3, conn3 = disk_triangles(25, depth=1.0)
print(f"{len(conn3)} triangles, {3 * len(conn3)} unknowns")

tmpdir = tempfile.mkdtemp()
results = {}
for kernel in ["3DT0-H", "HS-3DT0-H"]:
    t0 = time.perf_counter()
    Hk = BEMatrix(kernel, coor3, conn3, elas_prop, max_leaf_size=64, eta=3.0, eps_aca=1e-3, verbose=False)
    t_build = time.perf_counter() - t0
    fname = os.path.join(tmpdir, f"penny_{kernel}.bwh")
    t0 = time.perf_counter()
    Hk.save(fname)
    t_save = time.perf_counter() - t0
    t0 = time.perf_counter()
    Hk_loaded = BEMatrix.load(fname, verbose=False)
    t_load = time.perf_counter() - t0
    results[kernel] = (Hk, Hk_loaded, fname)
    print(f"{kernel:10s}: build {t_build:5.2f} s, save {t_save:4.2f} s, load {t_load:4.2f} s "
          f"(build / load = {t_build / t_load:4.1f}), file {os.path.getsize(fname) / 1e6:4.0f} MB, "
          f"compression {Hk.getCompression():.3f}")
```

For the full-space kernel, whose build takes a fraction of a second here, loading saves little (in repeated runs the build / load ratio was between about 1 and 3). For the half-space kernel, about five times more expensive to build, loading is 5 to 15 times faster than building. The times depend on the machine, the number of threads and the disk. The file holds the stored entries of the H-matrix in double precision, about $8 \times (\text{compression}) \times n^2$ bytes for an $n\times n$ matrix: 200 MB here. Saving thus pays off for expensive kernels (half space), large meshes, and operators reused across sessions or shared between scripts. The metadata:

```{code-cell} ipython3
meta = bw.read_operator_metadata(results["HS-3DT0-H"][2])
for key in ["kernel", "properties", "square", "n_rows", "n_cols", "max_leaf_size", "eta", "eps_aca",
            "n_FRB", "n_LRB", "compression_ratio", "hmat_time", "bigwham_version", "dd_convention"]:
    print(f"{key:18s} {meta[key]}")
```

The loaded operator gives the same mat-vec as the original one, and the same solution. We solve the full-space penny-shaped crack under a uniform pressure $p = 1$ with both and compare the opening with Sneddon's solution {cite}`Sned46`, $w = 8(1-\nu^2)p\sqrt{a^2-r^2}/(\pi E)$.

```{code-cell} ipython3
rng = np.random.default_rng(3)
for kernel, (Hk, Hk_loaded, _) in results.items():
    xk = rng.normal(size=Hk.shape[1])
    yk = Hk @ xk
    print(f"{kernel:10s}: max |H x - H_loaded x| / max |H x| = {np.abs(yk - Hk_loaded @ xk).max() / np.abs(yk).max():.1e}")

H_full, H_full_loaded, _ = results["3DT0-H"]
rhs3 = np.zeros(H_full.shape[0])
rhs3[2::3] = -1.0                                 # -(tau_1, tau_2, p)
d_orig, info_orig = bw.solve(H_full, rhs3, M="ilu", rtol=1e-8)
d_load, info_load = bw.solve(H_full_loaded, rhs3, M="ilu", rtol=1e-8)
r_col = np.linalg.norm(H_full_loaded.getCollocationPoints()[:, :2], axis=1)
w_ref3 = width_penny(r_col, R=1.0, sig=1.0, G=G, nu=nu)
inner3 = r_col < 0.9
print(f"GMRES iterations: {info_orig.iterations} (original), {info_load.iterations} (loaded); "
      f"max |d_orig - d_loaded| = {np.abs(d_orig - d_load).max():.1e}")
print(f"opening error / w(0), r < 0.9a: {np.abs(d_load[2::3] - w_ref3)[inner3].max() / w_ref3.max():.1e}")
```

The mat-vecs and the solutions agree to round-off. The opening agrees with Sneddon's solution to about 2 % of the central opening away from the front, the discretisation error of piece-wise constant triangles of this size (the elements along the front are too open: `with_tip_correction()` reduces this error, see the penny-shaped crack notebooks). Finally we remove the files.

```{code-cell} ipython3
for _, _, fname in results.values():
    os.remove(fname)
os.rmdir(tmpdir)
print("temporary directory removed:", not os.path.exists(tmpdir))
```

## Summary

| Task | Method | Checked against | Agreement |
|---|---|---|---|
| Kernels of the build | `bw.list_kernels()` | | |
| Square / rectangular operator | `BEMatrix(...)`, `coor_rec`, `conn_rec` | stresses at points projected on the receiver frame; `compute_displacements` | round-off |
| H-matrix accuracy | `eta`, `eps_aca`, `getCompression()`, `plotPattern()` | dense matrix (`eta=0`) | below `eps_aca` |
| Frames | `get_rotation_matrix()`, `get_element_normals()`, `convert_to_local` / `convert_to_global` | definitions of the frames, round trip | round-off |
| Fields at points | `compute_displacements`, `compute_stresses` | Westergaard (Griffith crack) | $10^{-3}$–$10^{-2}$; $10^{-5}$–$10^{-4}$ with the tip correction |
| Displacement gradient (3D) | `compute_displacement_gradients` | finite differences; Hooke's law vs `compute_stresses` | $10^{-8}$–$10^{-5}$, $O(h^2)$ (FD truncation); round-off |
| Save / load | `save`, `BEMatrix.load`, `read_operator_metadata` | the original operator; Sneddon | round-off |
