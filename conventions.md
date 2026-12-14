# Conventions of BigWham

This page gathers what is needed to set up a problem with `bigwham4py` 2.0 and to read its results: the sign of the displacement discontinuity and of the tractions, the local frame of each element, the names and types of the kernels, the properties and the geometry errors. It is a summary for users of the following documents of the BigWham repository ([GeoEnergyLab-EPFL/BigWham](https://github.com/GeoEnergyLab-EPFL/BigWham), branch `dev` until the 2.0 release): `docs/kernel_conventions.md` (the reference), the section "Sign convention" of `README.md`, and the release notes at the end of `Status.md`. Every statement below was checked against those documents and, where marked "checked", by a computation with `bigwham4py` 2.0.0.

## Displacement discontinuity and traction

Every element carries a unit normal $\mathbf{n}$ pointing from its $-$ face to its $+$ face. With stresses positive in tension:

| Quantity | Definition | Sign |
|---|---|---|
| Displacement discontinuity (DD) | $\Delta\mathbf{u} = \mathbf{u}^+ - \mathbf{u}^-$ | opening $\Delta u_n > 0$, interpenetration $\Delta u_n < 0$ |
| Traction | $\mathbf{t} = \boldsymbol{\sigma}\cdot\mathbf{n}$ (the traction on the $-$ face) | tension positive |
| Local components | $\Delta u_s = \Delta\mathbf{u}\cdot\mathbf{s}$, $\Delta u_n = \Delta\mathbf{u}\cdot\mathbf{n}$; $t_s = \mathbf{s}\cdot\boldsymbol{\sigma}\cdot\mathbf{n}$, $t_n = \mathbf{n}\cdot\boldsymbol{\sigma}\cdot\mathbf{n}$ | normal component last |

Checked: for a segment carrying a unit normal DD, `compute_displacements` at $\pm 10^{-7}$ from the element gives $\mathbf{u}^+ - \mathbf{u}^- = \mathbf{n}$; for a unit shear DD it gives $\mathbf{s}$ (same check in 3D on an inclined triangle).

### Right-hand side of a crack problem

The hypersingular operator $\mathbb{H}$ (kernel type `H`) gives the traction $\boldsymbol{\sigma}\cdot\mathbf{n}$ induced on the crack plane by the DD. By superposition, the DD must make up the difference between the traction the crack faces carry and the traction $\boldsymbol{\sigma}^0\cdot\mathbf{n}$ of the uncracked body under the same remote (or in-situ) stress $\boldsymbol{\sigma}^0$:

$$
\mathbb{H}\,\Delta\mathbf{u} = \mathbf{t}^{\text{faces}} - \boldsymbol{\sigma}^0\cdot\mathbf{n},
$$

in the local components of each element. The usual cases:

| Problem | Right-hand side (local components) | Solution |
|---|---|---|
| Faces loaded by a fluid pressure $p$ and a shear $\tau$, no remote stress | $-(\tau, p)$ in 2D, $-(\tau_1, \tau_2, p)$ in 3D | $\Delta u_n > 0$ for $p > 0$; $\Delta u_s > 0$ for $\tau > 0$ |
| Traction-free crack under a remote stress $\boldsymbol{\sigma}^\infty$ | $-\boldsymbol{\sigma}^\infty\cdot\mathbf{n}$ | opening where $\sigma^\infty_{nn} > 0$ |
| Crack with fluid pressure $p$ under an in-situ stress $\boldsymbol{\sigma}^0$ | $-p\,\mathbf{n} - \boldsymbol{\sigma}^0\cdot\mathbf{n}$ | normal component $-(p + \sigma^0_{nn})$: minus the net pressure when $\sigma^0_{nn}$ is compressive |

The shear $\tau$ of the first line is the shear stress resolved on the crack plane that drives a positive slip (the $s$ component of $\boldsymbol{\sigma}^\infty\cdot\mathbf{n}$ in the second line). For piece-wise constant elements, the right-hand side of a remote stress is formed in global axes and rotated to the element frames:

```python
dim = 2                                             # 3 in 3D
n = H.get_element_normals().reshape(-1, dim)        # unit normals, global axes, one per element
t_global = -(n @ sigma_inf)                         # -sigma_inf . n (sigma symmetric)
rhs = H.convert_to_local(t_global.ravel())          # (shear, normal) of each element
dd, info = bw.solve(H, rhs, M="ilu")
```

Checked: a 2DS0 crack inclined at 0.6 rad, 200 elements, under a remote stress with $\sigma^\infty_{nn} = 0.59$ and $\sigma^\infty_{sn} = 0.40$: opening and slip both positive and within 2.5 % (maximum error, at the tip elements) of the Griffith solution $4(1-\nu^2)\sigma\sqrt{a^2-x^2}/E$.

```{note}
**Change from BigWham 1.x.** Versions up to 1.x used $\Delta\mathbf{u} = \mathbf{u}^- - \mathbf{u}^+$ (opening negative). From 2.0 every kernel uses $\mathbf{u}^+ - \mathbf{u}^-$: the right-hand sides above are unchanged, but every DD, displacement and stress computed by a 1.x script changes sign. Other changes for 1.x users: the kernels `2DP0-H`, `S3DP0-H` and `Axi3DP0-H` are now `2DS0-H`, `S3DS0-H` and `Axi3DS0-H` (the former names raise `ValueError`); the elements of `HS-3DT0` use the frame of `3DT0` below, no longer a strike / dip / normal frame; `H_ILU_prec` and `H_jacobi_prec` are deprecated in favour of `bw.solve(H, b, M=...)`. Full list: release notes at the end of `Status.md` of BigWham.
```

## Local frames

Element-to-element blocks are **local–local**: the rows are in the frame of the receiver element, the columns in the frame of the source element. The unknowns and the right-hand side are therefore in local components. Results at points (`compute_displacements`, `compute_stresses`, `compute_displacement_gradients`, and the point kernels `-2DP-*`, `-3DP-*`) are in **global axes**; their input, the solution, stays in local components.

### Segments: 2DS0, 2DS1, S3DS0, Axi3DS0

A segment drawn from node A to node B has

$$
\mathbf{s} = \frac{B - A}{|B - A|}, \qquad \mathbf{n} = \mathbf{e}_3 \times \mathbf{s} = (-s_y,\ s_x),
$$

so the normal is on the left of A → B (the tangent turned by +90°), and the rotation matrix of the element has rows $(\mathbf{s}, \mathbf{n})$. Checked with `get_element_normals` and `get_rotation_matrix`: the segment $(0,0) \to (1,0)$ has $\mathbf{n} = (0, 1)$, the segment $(1,0) \to (1,1)$ has $\mathbf{n} = (-1, 0)$. A crack drawn from left to right along $x$ thus has its $+$ face on top. To reverse a normal, reverse the order of the two nodes (`bw.mesh.flip`).

| Element | Unknowns of one element | Notes |
|---|---|---|
| `2DS0` | $(\Delta u_s, \Delta u_n)$, constant; collocation at the midpoint | |
| `2DS1` | $(\Delta u_s, \Delta u_n)$ at its two nodes (linear DD, not shared with the neighbours): 4 unknowns | two collocation points, at $\pm a/\sqrt{2}$ from the midpoint ($a$ the half length; checked) |
| `S3DS0` | as `2DS0` | blade-like crack of constant height (simplified 3D, {cite}`WuOl15`) |
| `Axi3DS0` | (shear, normal) of a ring, constant | the mesh lies along the first coordinate ($r \geq 0$), the radius of a node being its distance to the origin; a ring drawn with increasing $r$ has $\mathbf{n} = \mathbf{e}_z$ (the second coordinate; checked); the shear is a slip of one direction (unidirectional shear) |

### Triangles and rectangles: 3DT0, 3DR0 (and their half-space versions)

The vertices $v_1, v_2, \dots$ of a flat facet are counterclockwise seen from its $+$ side:

$$
\mathbf{s}_1 = \frac{v_2 - v_1}{|v_2 - v_1|}, \qquad
\mathbf{n} \propto (v_2 - v_1)\times(v_{\text{last}} - v_1), \qquad
\mathbf{s}_2 = \mathbf{n}\times\mathbf{s}_1,
$$

with $v_{\text{last}} = v_3$ for a triangle and $v_4$ for a rectangle (for a convex facet listed counterclockwise, $(v_2 - v_1)\times(v_3 - v_1)$ has the same direction). The rotation matrix has rows $(\mathbf{s}_1, \mathbf{s}_2, \mathbf{n})$; the local origin is $v_1$. The unknowns are $(\Delta u_{s_1}, \Delta u_{s_2}, \Delta u_n)$. Checked on an inclined triangle: `get_rotation_matrix` equals these rows to round-off, and `bw.mesh.element_frames(coor, conn)` returns the same frames without building an operator. A rectangle in the plane $x_2 = 0$ with vertices $(0,0,0), (2,0,0), (2,0,1), (0,0,1)$ has $\mathbf{s}_1 = \mathbf{e}_1$, $\mathbf{s}_2 = \mathbf{e}_3$, $\mathbf{n} = -\mathbf{e}_2$.

Other 3D elements:
- `3DR0-H-mode1`: planar tensile crack, one unknown per rectangle ($\Delta u_n$) and one equation ($t_n$).
- `3DT6-H` (quadratic triangle): the connectivity lists the 3 vertices of each triangle; each element has 6 collocation points and 18 unknowns (checked). This element has not been reworked (it follows the 2.0 sign only) and a possible coordinate-change bug is noted in `Roadmap.md` (item 3.4) of BigWham: check it against a reference before use.

### Half space: HS-3DT0, HS-3DR0

The body is $x_3 \leq 0$ with a traction-free surface $x_3 = 0$ ($\mathbf{e}_3$ points up). The elements are the triangles and rectangles above, with the same frames (checked: same rotation matrices as `3DT0` for a buried triangle). Vertices and edges may lie on the surface (faults reaching it), and so may observation points. A mesh vertex or an observation point above the surface by less than $10^{-9}L$ ($L$ the diagonal of the bounding box of the source mesh) is moved onto it; farther above, `ValueError` (checked). Known limitation: facets parallel and close to the surface lose about $\varepsilon\,(a/d)^2$ of accuracy in the hypersingular operators ($a$ the size of the facet, $d$ its depth, $\varepsilon$ the machine precision; `docs/kernel_conventions.md` §10).

### Layout of the vectors

- **Solution and right-hand side**: element by element (collocation point by collocation point for `2DS1` and `3DT6`), components in the local order (shear(s), normal): $[\Delta u_s^{(0)}, \Delta u_n^{(0)}, \Delta u_s^{(1)}, \dots]$, so `dd.reshape(-1, dim)[:, -1]` is the normal DD. The order is that of the connectivity (the internal permutation of the hierarchical matrix is hidden).
- **Tractions** (`H @ dd`): same layout, $(t_s, t_n)$ or $(t_{s_1}, t_{s_2}, t_n)$.
- **Displacements at points**: $(n_{\text{points}}, \text{dim})$, global axes.
- **Stresses at points**: $(\sigma_{11}, \sigma_{22}, \sigma_{12})$ in 2D, $(\sigma_{11}, \sigma_{22}, \sigma_{33}, \sigma_{12}, \sigma_{13}, \sigma_{23})$ in 3D, global axes.
- **Displacement gradients at points** (3DT0, 3DR0 and their half-space versions): array $(n_{\text{points}}, 3, 3)$, entry $[p, i, l] = \partial u_i/\partial x_l$, global axes.

### Global and local components

`H.convert_to_local(v_global)` rotates a vector of global components, laid out element by element, to the local frames of the source mesh; `H.convert_to_global(v_local)` rotates local components back, with the frames of the receiver mesh (the same mesh for a square matrix). Checked: on the segment $(1,0) \to (1,1)$, the global vector $(1, 0)$ becomes $(\mathbf{s}\cdot\mathbf{v}, \mathbf{n}\cdot\mathbf{v}) = (0, -1)$; on a mesh of two inclined triangles, `convert_to_local` equals $R_e\,\mathbf{v}$ exactly and `convert_to_global` inverts it to $2\times10^{-16}$.

### Boundary of a body

On the boundary of a body (`ElasticSystem`), the normal points **out of the body**: the body lies on the $-$ side (the self-effects of boundary elements are taken from that side). In 2D, the body is on the right of each segment A → B: outer boundaries run clockwise, holes counterclockwise. In 3D, the vertices of each facet are counterclockwise seen from outside the body. Holes and cavities therefore have normals pointing into them. `bw.mesh.orientation(coor, conn)` reports whether each closed component is consistent and whether its normals point out of or into the region it encloses; `bw.mesh.orient(coor, conn, normals="outward" | "inward")` fixes it ("inward" for a cavity). The normal of a crack is chosen by its node order and is never changed by these functions.

## Kernel names and types

A kernel name is `<family>-<type>` for a matrix between elements, and `<family>-<point>-<type>` for a matrix from elements to points (`2DP`, `3DP`).

| Family | Problem | Element | Kernels in 2.0.0 |
|---|---|---|---|
| `2DS0` | 2D plane strain | segment, constant DD | `-H`, `-T`, `-U`, `-Tadj`, `-2DP-T`, `-2DP-U` |
| `2DS1` | 2D plane strain | segment, linear DD | `-H` (stresses at points, no displacements) |
| `S3DS0` | simplified 3D, blade-like crack of constant height | segment | `-H` |
| `Axi3DS0` | axisymmetric, flat crack | ring | `-H` |
| `3DT0` | 3D full space | triangle, constant | `-H`, `-T`, `-U`, `-Tadj`, `-3DP-T`, `-3DP-U` |
| `3DR0` | 3D full space | rectangle, constant | as `3DT0`, and `3DR0-H-mode1` (normal DD only) |
| `HS-3DT0`, `HS-3DR0` | 3D half space $x_3 \leq 0$, traction-free surface | triangle, rectangle | as `3DT0` |
| `3DT6` | 3D full space | triangle, quadratic | `-H` |

| Type | Effect at the receiver | Source | Receiver |
|---|---|---|---|
| `H` | traction $\boldsymbol{\sigma}\cdot\mathbf{n}$ (hypersingular) | DD | element |
| `T` | displacement (double layer) | DD | element |
| `U` | displacement (single layer) | traction | element |
| `Tadj` | traction $\boldsymbol{\sigma}\cdot\mathbf{n}$ (adjoint double layer) | traction | element |
| `-2DP-T`, `-3DP-T` | displacement, global axes | DD | points |
| `-2DP-U`, `-3DP-U` | displacement, global axes | traction | points |

`Tadj` is a kernel of its own, not the transpose of `T` (for collocation the two differ). Stresses and displacement gradients at points are not matrices: they are computed from a solution by `compute_stresses` and `compute_displacement_gradients` of an operator whose kernel provides them. A point kernel is built as a rectangular `BEMatrix` with the points as `coor_rec`; checked: `BEMatrix("2DS0-2DP-T", coor, conn, [E, nu], coor_rec=pts) @ dd` equals `compute_displacements(pts, dd)` of `2DS0-H`. Only the families `2DS0`, `3DT0`, `3DR0`, `HS-3DT0` and `HS-3DR0` follow every rule of `docs/kernel_conventions.md`; `2DS1`, `S3DS0`, `Axi3DS0` and `3DT6` follow its sign but have not been reworked (tracker in `Status.md`). `ElasticSystem` takes the families `2DS0`, `3DT0`, `3DR0`, `HS-3DT0`, `HS-3DR0`.

The table of a build, with the canonical names, their aliases (e.g. `2DS0-2DS0-H` for `2DS0-H`) and what each kernel provides:

```python
import bigwham4py as bw
kernels = bw.list_kernels()          # one dict per kernel
[k["name"] for k in kernels if k["half_space"]]
```

Each dict has the keys (checked):

| Key | Content |
|---|---|
| `name`, `aliases` | canonical name and the other accepted names |
| `properties` | names of the properties, in order, e.g. `['E', 'nu']`, `['E', 'nu', 'height']` |
| `dimension` | 2 or 3 (coordinates of the mesh) |
| `square` | `True` if one mesh gives a square matrix |
| `point_receivers` | `True` for the point kernels (`coor_rec` only) |
| `displacement`, `stress`, `displacement_gradient` | whether `compute_displacements`, `compute_stresses`, `compute_displacement_gradients` are available |
| `source` | `"displacement discontinuity"` or `"traction"`: what the solution vector holds |
| `half_space` | `True` for the half-space kernels |
| `description` | one line |

## Properties and units

The properties are a list: Young's modulus $E$ and Poisson's ratio $\nu$, then the element's own. `S3DS0-H` takes `[E, nu, height]`, the height being the constant extent of the crack normal to the plane of the mesh. They are checked when the operator is built: the number of properties, $E > 0$, $-1 < \nu < 0.5$ and (S3DS0) height $> 0$, else `ValueError` (checked). `Axi3DS0-H` is coded for $\nu = 0$: the kernel uses $2G$ where the opening mode needs $E/(1-\nu^2)$, the two being equal only for $\nu = 0$ (source comment "Poisson's ratio is taken as zero"); pass $\nu = 0$.

BigWham has no unit system: coordinates, moduli, DDs and tractions are in any consistent set of units, and every integral is evaluated in physical units (no reference element). Checked: multiplying the coordinates by $10^3$ and $E$ by $3\times10^{10}$ multiplies $\mathbb{H}$ by $3\times10^{7}$, to $5\times10^{-16}$.

## Geometry errors

- **A receiver on another element, on an edge or at a vertex** is a geometry error. It does not raise (no exception can leave the parallel assembly): the block or the value is NaN, so that the error shows in the results. Checked: a point on a segment or at its end node, a point inside a triangle (in its plane) or on its edge or vertex; two crossing segments, the collocation point of one lying on the other (their coupling blocks are NaN). Test the results with `np.isnan`.
- A receiver on the **line or plane of an element, outside it**, is not an error (checked: finite values).
- NaN appears when the point lies *exactly* on the element. A point placed on an inclined element by floating-point arithmetic may lie a round-off away from its plane and get a finite one-sided value instead (checked: the vertex average of an inclined triangle).
- **Degenerate elements**: triangles and rectangles with coincident or aligned vertices raise `ValueError` when the operator is built (checked). In 2.0.0, a zero-length `2DS0` segment is *not* rejected (its rows and columns are NaN), and `3DR0` does not check that a quadrilateral is a rectangle (a trapezoid is accepted; checked). `bw.mesh.read` and `bw.mesh.from_meshio` check that quadrilaterals are rectangles, and `bw.mesh.mesh_report` reports sizes and aspect ratios.
- **Half space**: points or vertices above the surface raise `ValueError` (above). A receiver on the surface on the trace of a facet that reaches it gets NaN.
- Other input errors (unknown kernel name, wrong array shapes or vector sizes) raise `ValueError`; a method that needs the built H-matrix raises `RuntimeError`.
