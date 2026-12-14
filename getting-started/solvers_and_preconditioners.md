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

# Solving the boundary element system: `bw.solve` and preconditioners

A `BEMatrix` is a hierarchical matrix (H-matrix): its far field is stored as low-rank blocks, and the dense matrix is never formed. What it provides is the product $\mathbb{E}_H \cdot \mathbf{x}$ (it is a SciPy `LinearOperator`). The system $\mathbb{E}_H \cdot \Delta\mathbf{u} = \mathbf{b}$ is therefore solved with an iterative (Krylov) method, which needs only matrix-vector products, and the number of iterations depends on a preconditioner.

In this notebook we:

- describe `bw.solve` and the record it returns (`SolveInfo`);
- describe the three preconditioners that bigwham4py builds from the near field of the H-matrix: Jacobi, block-Jacobi and an incomplete LU (ILU);
- measure iterations, time and accuracy for a 2D Griffith crack (100 to 10'000 elements, uniform and graded meshes) and for a 3D penny-shaped crack (triangles), with GMRES and BiCGStab.

The measurements below are for cracks alone (the hypersingular operator $\mathbb{E}_H$). Systems with a finite boundary (`ElasticSystem`) behave differently; what the BigWham documentation reports for them is summarised at the end.

```{code-cell} ipython3
import time

import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial import Delaunay

import bigwham4py as bw
from bwtutorials.solutions.griffith_crack import width_griffith
from bwtutorials.solutions.penny_shaped_crack_uniform import width as width_penny
```

## `bw.solve` and `SolveInfo`

```python
x, info = bw.solve(A, b, method="gmres", M=None, rtol=1e-8, maxiter=None, x0=None, restart=None)
```

- `A` is any square operator: a `BEMatrix`, the operator returned by `H.with_tip_correction()`, an `ElasticSystem`, or any SciPy `LinearOperator`.
- `method` is `"gmres"` or `"bicgstab"` (the SciPy implementations).
- `M` is the preconditioner: `None`, a `LinearOperator` approximating $A^{-1}$, or one of the strings `"jacobi"`, `"block-jacobi"`, `"ilu"`, in which case `A.preconditioner(M)` is built with its default options.
- `rtol` is the relative tolerance on the residual; `maxiter` the maximum number of iterations (for GMRES, of restart cycles); `restart` the GMRES restart length (SciPy's default, 20, if `None`).

The second output, `SolveInfo`, records what the solve did:

| field | meaning |
|---|---|
| `converged` | `True` if the tolerance was reached |
| `iterations` | Krylov iterations (GMRES: inner iterations, summed over the restart cycles) |
| `n_products` | products by the operator during the solve |
| `residual` | true relative residual $\lVert \mathbf{b} - A\mathbf{x}\rVert / \lVert \mathbf{b} \rVert$, recomputed after the solve |
| `time` | wall time of the solve (the preconditioner is built before, and is not included) |
| `history` | GMRES only: the preconditioned relative residual at each iteration (empty for BiCGStab) |

A BiCGStab iteration costs two products by the operator, a GMRES iteration one: `n_products` (and `time`) are the fair comparison between the two methods, not `iterations`.

## Preconditioners from the near field

The H-matrix keeps the interactions of nearby elements as full-rank blocks: its near field, returned as a sparse matrix by `H.full_blocks()` (computed once, then cached). The preconditioners are built from it, as methods of the operator:

- `H.jacobi_preconditioner()`: the inverse of the diagonal of the near field;
- `H.jacobi_preconditioner(block=True)`: block-Jacobi, the inverse of the $d \times d$ diagonal blocks ($d$ = `H.block_size`, the number of DD components per element), which couples the components of each element;
- `H.ilu_preconditioner(radius="auto", row_drop=None, drop_tol=1e-4, fill_factor=10.0)`: an incomplete LU factorisation (SciPy `spilu`) of the near field, after two optional truncations:
  - `radius`: a distance cut, which keeps the entry between elements $i$ and $j$ only if $|\mathbf{x}_i - \mathbf{x}_j| < \text{radius}\,(h_i+h_j)/2$ ($h$: element length, $\sqrt{\text{area}}$ in 3D). `"auto"` means 4 element sizes in 3D and no cut in 2D;
  - `row_drop`: the entries smaller than `row_drop` times the largest entry of their row are removed (the diagonal is kept). `None` means 0.01 without a distance cut (2D) and 0 with one (3D);
  - `drop_tol`, `fill_factor`: the options of `spilu`.
- `H.preconditioner(kind, **options)` builds any of them by name (`"jacobi"`, `"block-jacobi"`, `"ilu"`).

The reasons for these defaults are in the BigWham documentation (`docs/near_field_preconditioners.md`). In 3D, the near field of an H-matrix ends where its full-rank blocks end, at distances that vary from one pair of clusters to the next. For the single-layer operator this irregular cut makes the near field indefinite and its ILU fails; a cut at a fixed radius keeps it definite. In 2D the $\ln r$ kernel is not definite under such a cut, so the whole near field is kept, with the 1 % magnitude drop.

Passing `M="ilu"` to `bw.solve` builds the preconditioner at each call. When several right-hand sides are solved with the same operator, it is cheaper to build it once, `M = H.preconditioner("ilu")`, and to pass the `LinearOperator`. We do so below, and time the construction separately.

We use one helper that builds each preconditioner once, solves with both methods, and prints one row per solve.

```{code-cell} ipython3
HEADER = (f"{'preconditioner':24s} {'method':9s} {'conv.':6s} {'iter.':>6s} {'products':>8s}"
          f" {'solve(s)':>8s} {'prec.(s)':>8s} {'error':>10s}")


def compare(A, b, cases, error, maxiter=None):
    """For each case (label, kind, options): build the preconditioner (kind None: none),
    solve A x = b with GMRES and BiCGStab (rtol 1e-8), print a row per solve with the
    error(x) on the solution. maxiter: {(kind, method): cap}. Returns {(label, method): info}."""
    maxiter = maxiter or {}
    infos = {}
    print(HEADER)
    for label, kind, options in cases:
        t0 = time.perf_counter()
        M = A.preconditioner(kind, **(options or {})) if kind else None
        t_prec = time.perf_counter() - t0
        for method in ("gmres", "bicgstab"):
            cap = maxiter.get((kind, method), 300 if method == "gmres" else 3000)
            x, info = bw.solve(A, b, method=method, M=M, rtol=1e-8, maxiter=cap)
            infos[label, method] = info
            print(f"{label:24s} {method:9s} {str(info.converged):6s} {info.iterations:6d}"
                  f" {info.n_products:8d} {info.time:8.3f} {t_prec:8.3f} {error(x):10.3e}")
    return infos


CASES = [("none", None, None), ("jacobi", "jacobi", None),
         ("block-jacobi", "block-jacobi", None), ("ilu", "ilu", None)]
```

## 2D: a Griffith crack

A straight crack $|x_1| < a$ in plane strain, loaded by a uniform pressure $p$ on its faces, discretised with piece-wise constant elements (`2DS0-H`). With the sign convention of BigWham 2.0 (DD $= \mathbf{u}^+ - \mathbf{u}^-$, $\mathbb{E}_H \cdot \Delta\mathbf{u} = \boldsymbol{\sigma}\cdot\mathbf{n}$), the system is $\mathbb{E}_H \cdot \Delta\mathbf{u} = -(0, p)$ in the local frame (shear, normal) of each element. The opening is

$$
w(x_1) = \frac{4(1-\nu^2)\,p}{E}\sqrt{a^2 - x_1^2},
$$

(`width_griffith`), against which we measure the relative $L_2$ error at the collocation points.

```{code-cell} ipython3
G, nu = 1.0, 0.25
E = 2 * G * (1 + nu)
a, p = 1.0, 1.0


def straight_crack(x):
    """Segments joining the nodes x (increasing) on the x1 axis."""
    n = len(x) - 1
    return np.c_[x, np.zeros_like(x)], np.c_[np.arange(n), np.arange(1, n + 1)]


def griffith(x):
    """BEMatrix, right-hand side and exact opening at the collocation points."""
    coor, conn = straight_crack(x)
    H = bw.BEMatrix("2DS0-H", coor, conn, [E, nu], max_leaf_size=32, eta=3.0, eps_aca=1e-4,
                    verbose=False)
    b = np.zeros((len(conn), 2))
    b[:, 1] = -p  # local (shear, normal): H . DD = -(0, p)
    xc = H.getCollocationPoints()[:, 0]
    return H, b.ravel(), width_griffith(xc, a, p, G, nu)


def opening_error(dd, w_exact):
    w = dd.reshape(-1, 2)[:, 1]
    return np.linalg.norm(w - w_exact) / np.linalg.norm(w_exact)
```

### Uniform meshes: 100, 1'000 and 10'000 elements

We solve with each preconditioner and each method, to a relative residual of $10^{-8}$.

```{code-cell} ipython3
uniform = {}
for n in (100, 1000, 10000):
    H, b, w_exact = griffith(np.linspace(-a, a, n + 1))
    t0 = time.perf_counter()
    H.full_blocks()  # near field, extracted once (cached)
    print(f"\n{n} elements ({H.shape[0]} unknowns), compression ratio {H.getCompression():.3f},"
          f" near field extracted in {time.perf_counter() - t0:.3f} s")
    uniform[n] = compare(H, b, CASES, lambda dd: opening_error(dd, w_exact))
```

The measured iterations (GMRES / BiCGStab). The GMRES counts are reproducible; the BiCGStab counts vary by a few per cent from one run to the next (the products are summed in parallel, so their round-off changes, and BiCGStab is sensitive to it): where they varied, the table gives the range over four runs. Times depend on the machine.

| elements | none (GMRES / BiCGStab) | Jacobi | block-Jacobi | ILU |
|---|---|---|---|---|
| 100 | 51 / 23 | 51 / 23 | 51 / 23 | 8 / 4 |
| 1'000 | 413 / 74–80 | 413 / 74–76 | 413 / 75–76 | 28 / 18 |
| 10'000 | 3847 / 225–248 | 3847 / 244–249 | 3847 / 218–245 | 259 / 63 |

What they show:

- **The solution does not depend on the solver.** Every solve reaches the tolerance, and the error on the opening is the discretisation error: $1.12\times10^{-2}$, $1.30\times10^{-3}$ and $1.46\times10^{-4}$ for 100, 1'000 and 10'000 elements (first order, as expected for piece-wise constant elements, whose tip elements do not represent the $\sqrt{d}$ opening).
- **Without a preconditioner the iterations grow with the number of elements**, roughly in proportion to it for GMRES. The hypersingular operator is of order +1: the condition number of its matrix grows like $1/h$.
- **On a uniform straight crack, Jacobi and block-Jacobi change nothing for GMRES.** All elements have the same length and orientation, so the diagonal of the near field is a constant (checked in the next cell), and so are its $2\times 2$ blocks. A preconditioner that is a multiple of the identity leaves the Krylov iterates of GMRES unchanged (for BiCGStab, round-off alone makes the small differences).
- **The ILU of the near field divides the GMRES iterations by 6 to 15, and the BiCGStab iterations by 3.5 to 6.** Its iterations grow with refinement too (8, 28, 259 for GMRES).
- **BiCGStab needs fewer products than restarted GMRES here** (about 450 against 4040 without a preconditioner at 10'000 elements; 127 against 272 with the ILU). This is mostly due to the GMRES restart length, examined below.

```{code-cell} ipython3
H, b, w_exact = griffith(np.linspace(-a, a, 1001))
d = H.full_blocks().diagonal()
print(f"uniform mesh, 1000 elements: diagonal of the near field between {d.min():.6f} and {d.max():.6f}")
```

### The GMRES restart length

GMRES builds an orthogonal basis of the Krylov space, one vector per iteration; restarted GMRES($m$) discards it every $m$ iterations to bound memory and cost. SciPy's default is $m = 20$, short for a system that needs hundreds of iterations. On the 10'000-element mesh:

```{code-cell} ipython3
H, b, w_exact = griffith(np.linspace(-a, a, 10001))
M_ilu = H.preconditioner("ilu")
histories = {}
print(f"{'preconditioner':15s} {'restart':>7s} {'iter.':>6s} {'products':>8s} {'solve(s)':>8s}")
for label, M in (("none", None), ("ilu", M_ilu)):
    for restart in (20, 50, 100):
        dd, info = bw.solve(H, b, method="gmres", M=M, rtol=1e-8, restart=restart, maxiter=300)
        assert info.converged
        histories[label, restart] = info.history
        print(f"{label:15s} {restart:7d} {info.iterations:6d} {info.n_products:8d} {info.time:8.3f}")
```

With a restart of 100, GMRES needs 849 iterations without a preconditioner (against 3847) and 84 with the ILU (against 259), fewer products than BiCGStab with the ILU (85 against about 127). The cost is memory: $m$ vectors of the size of the system, negligible here (100 vectors of 20'000 entries) but not for very large 3D systems.

The convergence history (`info.history`, GMRES only) shows the restarts: the residual stagnates at the end of each cycle.

```{code-cell} ipython3
fig, ax = plt.subplots(figsize=(7, 4))
for (label, restart), history in histories.items():
    if restart in (20, 100):
        ax.semilogy(history, "-" if restart == 20 else "--",
                    label=f"{'no preconditioner' if label == 'none' else 'ILU'}, restart {restart}")
ax.set_xlabel("GMRES iteration")
ax.set_ylabel("preconditioned relative residual")
ax.set_title("Griffith crack, 10'000 elements (2DS0)")
ax.legend()
plt.show()
```

### A graded mesh: when Jacobi helps

Meshes refined toward the tips are common (the opening varies fastest there). We use the nodes $x_k = -a\cos(k\pi/n)$, whose elements shrink from about $\pi a / n$ at the centre to about $\pi^2 a / (2n^2)$ at the tips. The diagonal of $\mathbb{E}_H$ scales like $E'/h$, so it now varies by a factor of about $2n/\pi$ along the crack, and the diagonal preconditioners correct this scaling.

```{code-cell} ipython3
graded = {}
# without a preconditioner the solves are capped: they do not converge at 10'000 elements
caps = {(None, "gmres"): 50, (None, "bicgstab"): 1000}
for n in (1000, 10000):
    H, b, w_exact = griffith(-a * np.cos(np.pi * np.arange(n + 1) / n))
    d = H.full_blocks().diagonal()
    print(f"\ngraded mesh, {n} elements: |diagonal| from {abs(d).min():.3g} to {abs(d).max():.3g}")
    graded[n] = compare(H, b, CASES, lambda dd: opening_error(dd, w_exact), caps)
```

On the graded mesh:

- without a preconditioner, neither method converges within the cap of 1000 iterations, at 1'000 or at 10'000 elements (in a separate test, GMRES needed 5444 iterations at 1'000 elements);
- Jacobi and block-Jacobi now matter: 197 GMRES iterations at 1'000 elements and about 1100 at 10'000 (1080 with Jacobi; between 1080 and 1162 with block-Jacobi from run to run), 65 and about 180 with BiCGStab;
- the ILU stays the most effective: 29 and 141 GMRES iterations, 15 and 44 BiCGStab iterations;
- the error on the opening is again independent of the solver ($1.71\times10^{-3}$ and $1.71\times10^{-4}$). It is not smaller than on the uniform mesh: without the tip correction, the tip elements remain too open whatever their size, and the graded mesh puts more collocation points where the relative error is largest (see the notebook on crack tips).

## 3D: a penny-shaped crack

A circular crack of radius $a$ in the plane $x_3 = 0$, under a uniform pressure $p$, discretised with constant triangles (`3DT0-H`). The opening is {cite}`Sned46`

$$
w(r) = \frac{8(1-\nu^2)\,p}{\pi E}\sqrt{a^2 - r^2}.
$$

We triangulate the disk with NumPy and SciPy: the centre and $n$ concentric rings of $6k$ nodes ($k = 1, \dots, n$), joined by a Delaunay triangulation. The vertices of each triangle are ordered counterclockwise seen from $+\mathbf{e}_3$, so that the normals are $+\mathbf{e}_3$: the + face of the crack is its upper face. We check this with `get_element_normals`.

The outer nodes lie on the circle, so the mesh is an inscribed polygon slightly smaller than the disk: we compare with the closed form at the radius of the disk of the same area.

```{code-cell} ipython3
def disk_triangles(n_rings, a=1.0):
    """Triangulated disk of radius a in the plane x3 = 0: the centre and n_rings rings
    of 6k nodes, Delaunay triangles, counterclockwise seen from +e3."""
    pts = [np.zeros(2)]
    for k in range(1, n_rings + 1):
        t = 2 * np.pi * np.arange(6 * k) / (6 * k)
        pts.append(k * a / n_rings * np.c_[np.cos(t), np.sin(t)])
    xy = np.vstack(pts)
    conn = Delaunay(xy).simplices.copy()
    d1, d2 = xy[conn[:, 1]] - xy[conn[:, 0]], xy[conn[:, 2]] - xy[conn[:, 0]]
    clockwise = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0] < 0
    conn[clockwise] = conn[clockwise][:, [0, 2, 1]]
    return np.c_[xy, np.zeros(len(xy))], conn


def penny(n_rings):
    """BEMatrix, right-hand side, exact opening at the collocation points."""
    coor, conn = disk_triangles(n_rings, a)
    H = bw.BEMatrix("3DT0-H", coor, conn, [E, nu], max_leaf_size=32, eta=3.0, eps_aca=1e-4,
                    verbose=False)
    normals = H.get_element_normals().reshape(-1, 3)
    assert np.allclose(normals, [0.0, 0.0, 1.0])  # every normal is +e3
    v = coor[conn]
    area = 0.5 * np.cross(v[:, 1] - v[:, 0], v[:, 2] - v[:, 0])[:, 2].sum()
    a_eq = np.sqrt(area / np.pi)  # radius of the disk of the same area
    # pressure p on the faces: H . DD = -p e3, written in the local frames of the elements
    b = -H.convert_to_local(np.tile([0.0, 0.0, p], len(conn)))
    xc = H.getCollocationPoints()
    return H, b, width_penny(np.hypot(xc[:, 0], xc[:, 1]), a_eq, p, G, nu)


def penny_error(H, dd, w_exact):
    w = H.convert_to_global(dd).reshape(-1, 3)[:, 2]
    return np.linalg.norm(w - w_exact) / np.linalg.norm(w_exact)


coor, conn = disk_triangles(8)
fig, ax = plt.subplots(figsize=(4, 4))
ax.triplot(coor[:, 0], coor[:, 1], conn, lw=0.5)
ax.set_aspect("equal")
ax.set_title("disk mesh, 8 rings (384 triangles)")
plt.show()
```

We compare the preconditioners on 16 rings (1'536 triangles, 4'608 unknowns) and 32 rings (6'144 triangles, 18'432 unknowns). For the ILU we also try two other choices of truncation: the whole near field (`radius=None, row_drop=0`) and the former default, the 1 % magnitude drop without a distance cut (`radius=None, row_drop=0.01`).

```{code-cell} ipython3
CASES_3D = CASES + [
    ("ilu (whole near field)", "ilu", dict(radius=None, row_drop=0.0)),
    ("ilu (1 % drop)", "ilu", dict(radius=None, row_drop=0.01)),
]
penny_runs = {}
for n_rings in (16, 32):
    t0 = time.perf_counter()
    H, b, w_exact = penny(n_rings)
    t_build = time.perf_counter() - t0
    t0 = time.perf_counter()
    S = H.full_blocks()
    print(f"\n{n_rings} rings: {H.shape[0]} unknowns, H-matrix built in {t_build:.2f} s,"
          f" near field ({S.nnz / H.shape[0]:.0f} non-zeros per row) in {time.perf_counter() - t0:.2f} s")
    penny_runs[n_rings] = compare(H, b, CASES_3D, lambda dd: penny_error(H, dd, w_exact),
                                  {(None, "gmres"): 100, (None, "bicgstab"): 1000})
```

Measured (GMRES / BiCGStab iterations):

| preconditioner | 16 rings | 32 rings |
|---|---|---|
| none | 25 / 15 | 49 / 24 |
| Jacobi | 30 / 15 | 53 / 26 |
| block-Jacobi | 30 / 15 | 53 / 26 |
| ILU, cut at 4 element sizes (default, `ilu`) | 9 / 4 | 13 / 7 |
| ILU, whole near field | 7 / 4 | 10 / 6 |
| ILU, 1 % drop | 11 / 7 | 18 / 11 |

- The triangles of this mesh have nearly equal areas, so the diagonal of the near field is nearly constant, and Jacobi and block-Jacobi bring nothing (they even cost a few GMRES iterations).
- The default ILU (cut at 4 element sizes, no magnitude drop) needs 3 to 4 times fewer iterations than no preconditioner, and its iterations grow slowly with refinement (9 to 13 for GMRES when the element size is halved, against 25 to 49 without a preconditioner).
- The ILU of the whole near field takes a few iterations fewer, but its construction is slower and needs more memory (it keeps every near-field entry); the 1 % drop is cheaper to build and takes more iterations. These are the trade-offs reported in `docs/near_field_preconditioners.md` for cracks alone (e.g. 11, 9 and 16 iterations for a 16-ring mesh at a tighter tolerance).
- **On these crack-only 3D meshes, the ILU does not save time.** Its construction (0.3 s at 16 rings, 1.5 s at 32 rings with the default cut, 2.1 s for the whole near field) exceeds the whole unpreconditioned solve (about 0.1 s at 32 rings, 49 products). It pays when the same operator is solved for many right-hand sides (the preconditioner is built once), when the unpreconditioned iterations are many (finer meshes, systems with a boundary), or when each product is expensive.
- The error on the opening, $3.6\times10^{-2}$ at 16 rings and $1.9\times10^{-2}$ at 32 rings, is again independent of the solver: first order, the error of the P0 elements at the front.

The GMRES histories on 32 rings:

```{code-cell} ipython3
fig, ax = plt.subplots(figsize=(7, 4))
for label in ("none", "jacobi", "ilu", "ilu (whole near field)", "ilu (1 % drop)"):
    ax.semilogy(penny_runs[32][label, "gmres"].history, ".-", label=label)
ax.set_xlabel("GMRES iteration")
ax.set_ylabel("preconditioned relative residual")
ax.set_title("penny-shaped crack, 32 rings (3DT0, 18'432 unknowns)")
ax.legend()
plt.show()
```

## What the BigWham documentation says beyond cracks alone

The measurements above concern a crack alone, whose operator $\mathbb{E}_H$ is dominated by its local part. For systems with a finite boundary (`ElasticSystem`, which also involves the single- and double-layer operators), the BigWham documentation (`docs/near_field_preconditioners.md`) reports:

- **In 3D**, without the distance cut, the ILU of the near field stalled for displacement data (e.g. 380 GMRES iterations on a sphere with 1'280 triangles, against 46 for block-Jacobi). With the cut at 4 element sizes it beat block-Jacobi in every benchmark (e.g. 25 → 32 → 40 iterations on a crack in a box, against 98 → 235 → 340).
- **In 2D**, no such cut is possible (the $\ln r$ kernel is not definite under it), and the ILU of the 1 %-dropped near field degrades with refinement: on a disk with displacement data, 6 → 16 → 100 iterations from 64 to 1'024 segments, against 23 → 35 → 40 for block-Jacobi.
- Hence `ElasticSystem.solve` uses `M="auto"`: the ILU in 3D and block-Jacobi in 2D.

For the 2D crack alone, we measured the same trend (ILU: 8 → 28 → 259 GMRES iterations from 100 to 10'000 elements, with a restart of 20), but the ILU remained the fastest of the three preconditioners at every size. We have not tested systems with a boundary here.

## Summary: choosing a solver and a preconditioner

For cracks alone, the options measured here:

- **ILU (`M="ilu"`)**: the fewest iterations in every case, 2D and 3D. Costs: the construction (cheap in 2D, more than the whole solve on the 3D crack meshes above), the memory of the factors, and, in 2D, iterations that grow with refinement. With the defaults (`radius="auto"`), 3D operators use the distance cut.
- **Block-Jacobi (`M="block-jacobi"`)** or **Jacobi**: almost free to build and to apply, and insensitive to the scaling of the unknowns; useful when the element sizes vary (graded meshes), useless on uniform meshes of a single crack, where the diagonal is constant. Block-Jacobi is the 2D default of `ElasticSystem`.
- **No preconditioner**: only for small or well-conditioned problems; the iterations grow like $1/h$ in 2D.
- **GMRES or BiCGStab**: BiCGStab needs no restart parameter and little memory, but provides no residual history in `SolveInfo`; GMRES with a restart longer than SciPy's default of 20 (e.g. `restart=100`) gave the fewest products in 2D. Both reach the same solution, within the tolerance.
