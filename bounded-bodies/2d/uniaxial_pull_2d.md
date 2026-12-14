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

# Uniaxial pull of a rectangle

Plane-strain elasticity, finite body, mixed boundary conditions.

We pull a rectangle $[0, L_1] \times [0, L_2]$ in the direction $\mathbf{e}_1$ by a uniform traction $\sigma$ on its right side, and solve the problem with `ElasticSystem`, the layer of `bigwham4py` for bodies with a boundary. The exact solution is a uniform stress, so every error we measure is a discretisation error.

```{code-cell} ipython3
import time

import matplotlib.pyplot as plt
import numpy as np

import bigwham4py as bw
```

## Problem and exact solution

The body is held by rollers on two sides and pulled on a third one:

- left side $x_1 = 0$: rollers, $u_1 = 0$ and $t_2 = 0$;
- bottom side $x_2 = 0$: rollers, $u_2 = 0$ and $t_1 = 0$;
- right side $x_1 = L_1$: traction $\mathbf{t} = \sigma \mathbf{e}_1$;
- top side $x_2 = L_2$: traction free.

The rollers fix the three rigid-body modes (the translation along $\mathbf{e}_1$ and the rotation by the left side, the translation along $\mathbf{e}_2$ by the bottom side), without restraining the Poisson contraction: the problem is well posed and its solution is the uniform stress $\sigma_{11} = \sigma$, $\sigma_{22} = \sigma_{12} = 0$ (and $\sigma_{33} = \nu\sigma$ in plane strain). Hooke's law in plane strain gives $\varepsilon_{11} = \sigma(1-\nu^2)/E$, $\varepsilon_{22} = -\sigma\nu(1+\nu)/E$, and, with $u_1 = 0$ on $x_1 = 0$ and $u_2 = 0$ on $x_2 = 0$,

$$
u_1 = \frac{\sigma (1-\nu^2)}{E}\, x_1, \qquad u_2 = -\frac{\sigma \nu (1+\nu)}{E}\, x_2 .
$$

On the boundary, the unknowns are the displacement where the traction is prescribed, and the normal traction (the reaction) under the rollers: $t_1 = -\sigma$ on the left side and $t_2 = 0$ on the bottom side.

```{code-cell} ipython3
G = 1.0                 # shear modulus
nu = 0.25               # Poisson's ratio
E = 2 * G * (1 + nu)    # Young's modulus
sigma = 1.0             # applied traction on the right side
L1, L2 = 2.0, 1.0       # rectangle [0, L1] x [0, L2]

SIG = np.array([[sigma, 0.0], [0.0, 0.0]])  # exact in-plane stress (uniform)


def exact_u(x):
    """Exact displacement (plane strain), points (M, 2) -> (M, 2)."""
    x = np.atleast_2d(x)
    return sigma / E * np.c_[(1 - nu**2) * x[:, 0], -nu * (1 + nu) * x[:, 1]]
```

## Boundary mesh and local frames

`ElasticSystem` takes the boundary as one or more closed loops of segments, oriented with the normals out of the body: with the normal of a segment $A \to B$ being $\mathbf{n} = \mathbf{e}_3 \times \mathbf{s}$, $\mathbf{s} = (B-A)/|B-A|$, the outer boundary runs clockwise (the body on the right of each segment). We go up the left side, along the top to the right, down the right side and back along the bottom, with elements of size about $h$, and keep the side of each element.

```{code-cell} ipython3
def rectangle(h):
    """Clockwise boundary of [0, L1] x [0, L2], elements of size about h.
    Returns coor, conn and the side ('left', 'top', 'right', 'bottom') of each element."""
    n1, n2 = round(L1 / h), round(L2 / h)
    x, y = np.linspace(0, L1, n1 + 1), np.linspace(0, L2, n2 + 1)
    coor = np.r_[np.c_[np.zeros(n2), y[:-1]],            # left, upwards
                 np.c_[x[:-1], np.full(n1, L2)],          # top, to the right
                 np.c_[np.full(n2, L1), y[::-1][:-1]],    # right, downwards
                 np.c_[x[::-1][:-1], np.zeros(n1)]]       # bottom, to the left
    n = len(coor)
    conn = np.c_[np.arange(n), (np.arange(n) + 1) % n]
    side = np.repeat(["left", "top", "right", "bottom"], [n2, n1, n2, n1])
    return coor, conn, side


coor, conn, side = rectangle(0.1)
for comp in bw.mesh.orientation(coor, conn):
    print({k: comp[k] for k in ("closed", "consistent", "normals", "measure")})
```

`bw.mesh.orientation` confirms one closed, consistently oriented loop with outward normals, enclosing the area $L_1 L_2 = 2$ (`bw.mesh.orient` would reorder a loop given the other way). The local frame of each element is $(\mathbf{s}, \mathbf{n})$, and the boundary data are given in it, tangential component first: `bw.mesh.element_frames` returns the frames, the midpoints (the collocation points) and the lengths.

```{code-cell} ipython3
f = bw.mesh.element_frames(coor, conn)

fig, ax = plt.subplots(figsize=(7, 3.8))
for e in range(len(conn)):
    ax.plot(*coor[conn[e]].T, "-", color="0.6")
ax.plot(*f.centroids.T, ".k", ms=3)
ax.quiver(*f.centroids[::2].T, *f.normals[::2].T, color="C3", scale=25, width=0.004)
ax.quiver(*f.centroids[::2].T, *f.R[::2, 0, :].T, color="C0", scale=25, width=0.004)
ax.set_aspect("equal")
ax.set_xlabel("$x_1$"); ax.set_ylabel("$x_2$")
ax.set_title("boundary mesh: tangents s (blue), outward normals n (red)")
plt.show()
for s in ["left", "top", "right", "bottom"]:
    k = np.flatnonzero(side == s)[0]
    print(f"{s:6s}  s = {f.R[k, 0]},  n = {f.normals[k]}")
```

In these frames, the boundary conditions read, per element and local component $(s, n)$:

| side | $\mathbf{s}$ | $\mathbf{n}$ | tangential component | normal component |
|------|-------------|-------------|----------------------|------------------|
| left | $\mathbf{e}_2$ | $-\mathbf{e}_1$ | $t_s = 0$ | $u_n = 0$ |
| top | $\mathbf{e}_1$ | $\mathbf{e}_2$ | $t_s = 0$ | $t_n = 0$ |
| right | $-\mathbf{e}_2$ | $\mathbf{e}_1$ | $t_s = 0$ | $t_n = \sigma$ |
| bottom | $-\mathbf{e}_1$ | $-\mathbf{e}_2$ | $t_s = 0$ | $u_n = 0$ |

`BoundaryConditions.mixed` takes the kind of each component (`"U"`: displacement prescribed, `"T"`: traction prescribed) and its value, in the local frames.

```{code-cell} ipython3
def roller_conditions(side):
    rollers = np.isin(side, ["left", "bottom"])
    kind = np.where(rollers[:, None], [["T", "U"]], [["T", "T"]])
    values = np.zeros((len(side), 2))
    values[side == "right", 1] = sigma     # t_n = sigma on the right side
    return bw.BoundaryConditions.mixed(kind, values)


bc = roller_conditions(side)
```

## Solution with `ElasticSystem`

`ElasticSystem` writes the boundary as a displacement-discontinuity layer $-\mathbf{u}$ plus a traction layer $\mathbf{t}$ (Somigliana's identity), collocated at the element midpoints. In the default variant (A), the displacement equation

$$
\mathbf{u} = \mathbb{U}\,\mathbf{t} - \mathbb{T}\,\mathbf{u}
$$

is taken on the whole boundary, $\mathbb{U}$ and $\mathbb{T}$ being the BEM matrices of the kernels `2DS0-U` (displacement due to a traction) and `2DS0-T` (displacement due to a displacement discontinuity, self-effect included); on each element and component, the prescribed one of $u$ and $t$ goes to the right-hand side and the other one is the unknown. The system also handles what is specific to bounded bodies (BigWham, `system.py` and `docs/kernel_conventions.md`):

- the rigid-body modes left free by the prescribed displacements, constrained by Lagrange multipliers (here none: the rollers fix all three);
- in 2D, the logarithmic term of $\mathbb{U}$: since $\mathbb{U}$ acts on unknown tractions, an unknown constant displacement and the equilibrium of the tractions are added;
- the scaling of the unknowns by a length, a stress and a displacement.

The solve is GMRES, with a block-Jacobi preconditioner by default in 2D. The solution holds the boundary displacement `u` and traction `t`, both complete (prescribed values included) and in the local frames.

```{code-cell} ipython3
t0 = time.perf_counter()
system = bw.ElasticSystem("2DS0", [E, nu], (coor, conn), bc)
sol = system.solve(rtol=1e-10)
print(f"{len(conn)} elements, free rigid modes: {system._cons.m}, "
      f"GMRES converged: {sol.info.converged} in {sol.info.iterations} iterations, "
      f"{time.perf_counter() - t0:.2f} s")
```

## Boundary values

We compare the unknown boundary values with the exact solution: the displacements on the traction components, the reactions on the roller components. The errors are relative, in the Euclidean norm over the unknowns.

```{code-cell} ipython3
def boundary_errors(f, bc, sol):
    """Relative errors of the unknown boundary displacements and tractions."""
    u_ex = f.to_local(exact_u(f.centroids))
    t_ex = f.to_local(f.normals @ SIG)
    unknown_u = ~bc.displacement_prescribed
    unknown_t = bc.displacement_prescribed
    err_u = np.linalg.norm((sol.u - u_ex)[unknown_u]) / np.linalg.norm(u_ex[unknown_u])
    # the exact reactions are sigma on the left side and 0 on the bottom: scale by sigma
    err_t = np.linalg.norm((sol.t - t_ex)[unknown_t]) / (sigma * np.sqrt(unknown_t.sum()))
    return err_u, err_t


err_u, err_t = boundary_errors(f, bc, sol)
print(f"relative error, boundary displacements: {err_u:.2e}")
print(f"relative error, boundary reactions:     {err_t:.2e}")
```

The plots show the displacement along the four sides (global components) against the exact one: $u_1$ along the bottom and the top, linear in $x_1$; $u_2$ along the left and right sides, linear in $x_2$ (the Poisson contraction); and the reactions under the rollers.

```{code-cell} ipython3
ug = f.to_global(sol.u)
x = f.centroids
fig, axs = plt.subplots(1, 3, figsize=(13, 3.6))
for s, mk in [("bottom", "o"), ("top", "x")]:
    k = side == s
    axs[0].plot(x[k, 0], ug[k, 0], mk, ms=4, label=s)
xx = np.linspace(0, L1, 50)
axs[0].plot(xx, exact_u(np.c_[xx, 0 * xx])[:, 0], "k-", lw=1, label="exact")
axs[0].set_xlabel("$x_1$"); axs[0].set_ylabel("$u_1$"); axs[0].legend()
for s, mk in [("left", "o"), ("right", "x")]:
    k = side == s
    axs[1].plot(x[k, 1], ug[k, 1], mk, ms=4, label=s)
yy = np.linspace(0, L2, 50)
axs[1].plot(yy, exact_u(np.c_[0 * yy, yy])[:, 1], "k-", lw=1, label="exact")
axs[1].set_xlabel("$x_2$"); axs[1].set_ylabel("$u_2$"); axs[1].legend()
tg = f.to_global(sol.t)
k = side == "left"
axs[2].plot(x[k, 1], tg[k, 0], "o", ms=4, label="left: $t_1$ (exact $-\\sigma$)")
k = side == "bottom"
axs[2].plot(x[k, 0], tg[k, 1], "x", ms=4, label="bottom: $t_2$ (exact 0)")
axs[2].set_xlabel("$x_2$ (left), $x_1$ (bottom)"); axs[2].set_ylabel("reaction")
axs[2].set_ylim(-1.2 * sigma, 0.2 * sigma); axs[2].legend()
fig.suptitle(f"boundary values, h = 0.1 ({len(conn)} elements)")
plt.tight_layout()
plt.show()
```

The largest deviations of the reactions are at the corners, where the boundary is not smooth and the piecewise-constant elements represent the fields least well.

```{code-cell} ipython3
k = side == "left"
dev = np.abs(tg[k, 0] + sigma)
print(f"left side: max |t_1 + sigma| / sigma = {dev.max() / sigma:.2e} at x_2 = {x[k, 1][dev.argmax()]:.3f}")
```

## Interior fields

`system.displacements` and `system.stresses` evaluate the solution at points inside the body (the stresses as a $2\times2$ tensor, global components). They are accurate at points farther than about one element size from the boundary.

```{code-cell} ipython3
pts = np.array([[0.5, 0.5], [1.0, 0.25], [1.5, 0.75], [1.0, 0.5], [0.3, 0.8]])
u_pts = system.displacements(pts, sol)
s_pts = system.stresses(pts, sol)
err_u_int = np.abs(u_pts - exact_u(pts)).max() / np.abs(exact_u(pts)).max()
err_s_int = np.abs(s_pts - SIG).max() / sigma
print(f"interior points: max |u - u_exact| / max |u_exact| = {err_u_int:.2e}")
print(f"interior points: max |sigma_ij - sigma_ij exact| / sigma = {err_s_int:.2e}")
```

Along the mid-line $x_2 = L_2/2$, the stress is uniform to the accuracy above, except within about one element of the left and right sides, where the representation of the field by the boundary layers degrades (a property of the post-processing near the elements, not of the boundary solution).

```{code-cell} ipython3
line = np.c_[np.linspace(0.01, L1 - 0.01, 199), np.full(199, L2 / 2)]
s_line = system.stresses(line, sol)
plt.figure(figsize=(7, 3.2))
plt.plot(line[:, 0], s_line[:, 0, 0] / sigma, label="$\\sigma_{11}/\\sigma$")
plt.plot(line[:, 0], s_line[:, 1, 1] / sigma, label="$\\sigma_{22}/\\sigma$")
plt.plot(line[:, 0], s_line[:, 0, 1] / sigma, label="$\\sigma_{12}/\\sigma$")
plt.axvspan(0, 0.1, color="0.9"); plt.axvspan(L1 - 0.1, L1, color="0.9")
plt.xlabel("$x_1$ (shaded: one element from the sides)"); plt.ylim(-0.2, 1.2); plt.legend()
plt.title("stress along $x_2 = L_2/2$, h = 0.1")
plt.show()
inner = (line[:, 0] > 0.1) & (line[:, 0] < L1 - 0.1)
print(f"max |sigma - sigma_exact| / sigma on the line, beyond one element of the sides: "
      f"{np.abs(s_line[inner] - SIG).max() / sigma:.2e}")
```

## Mesh refinement

The piecewise-constant (P0) elements do not reproduce the linear displacement exactly: the error decreases at order about one in the element size $h$. We halve $h$ three times, with variant (A), and print the relative errors as above, together with the largest and the median error of the reactions (over the roller elements, relative to $\sigma$); and add variant (C) on the finest mesh (displacement equation where $u$ is unknown, traction equation, with the hypersingular kernel, where $t$ is unknown).

```{code-cell} ipython3
def run(h, variant="A"):
    coor, conn, side = rectangle(h)
    f = bw.mesh.element_frames(coor, conn)
    bc = roller_conditions(side)
    t0 = time.perf_counter()
    system = bw.ElasticSystem("2DS0", [E, nu], (coor, conn), bc, variant=variant)
    sol = system.solve(rtol=1e-10)
    cpu = time.perf_counter() - t0
    err_u, err_t = boundary_errors(f, bc, sol)
    err_s = np.abs(system.stresses(pts, sol) - SIG).max() / sigma
    reaction = np.abs((sol.t - f.to_local(f.normals @ SIG))[bc.displacement_prescribed])
    return dict(n=len(conn), it=sol.info.iterations, ok=sol.info.converged,
                u=err_u, t=err_t, s=err_s, t_max=reaction.max() / sigma,
                t_med=np.median(reaction) / sigma, cpu=cpu)


hs = [0.1, 0.05, 0.025, 0.0125]
runs = [run(h) for h in hs]
print(f"{'h':>7s} {'elements':>8s} {'iter':>5s} {'err u':>9s} {'err t':>9s} {'err stress':>10s} "
      f"{'t: max':>9s} {'t: median':>9s} {'time (s)':>8s}")
for h, r in zip(hs, runs):
    print(f"{h:7.4f} {r['n']:8d} {r['it']:5d} {r['u']:9.2e} {r['t']:9.2e} {r['s']:10.2e} "
          f"{r['t_max']:9.2e} {r['t_med']:9.2e} {r['cpu']:8.2f}")
print("ratios of successive errors (u, t, stress):")
for a, b in zip(runs, runs[1:]):
    print(f"  {a['u'] / b['u']:.2f}  {a['t'] / b['t']:.2f}  {a['s'] / b['s']:.2f}")
rC = run(hs[-1], "C")
print(f"variant (C), h = {hs[-1]}: iter {rC['it']}, err u {rC['u']:.2e}, err t {rC['t']:.2e}, "
      f"err stress {rC['s']:.2e}")
```

The displacement and the interior stress converge at order one (ratio 2 per halving of $h$). The reactions converge more slowly in the norm over the boundary (ratio about 1.35, an order of about one half): their median error decreases by a factor of about 12 over the four meshes, but the error of the element next to a corner (left side next to the free top, bottom side next to the loaded right side) stays at 1.5 to 2 % of $\sigma$ on every mesh. At these corners the traction is discontinuous along the boundary, and the P0 elements, collocated at their midpoints, resolve the field next to them only at the scale of one element. On this problem, variant (C) is more accurate than (A) on the finest mesh, for the same number of iterations; on the Kelvin benchmark (B1) of BigWham, a smooth problem on a disk, it is the opposite: the comparison of the two variants depends on the problem.

## Tractions only: the rigid modes

We can also pull the rectangle by $\sigma$ on both its left and right sides, with the top and bottom free, and no prescribed displacement: the tractions are in equilibrium and the displacement is defined up to a rigid motion. `ElasticSystem` detects the three free rigid modes, checks that the prescribed tractions do no work on them (otherwise it raises `EquilibriumError`), and constrains them by Lagrange multipliers. The stress is unique, the displacement is compared with the exact one after removing the rigid motion that fits best their difference.

```{code-cell} ipython3
coor, conn, side = rectangle(0.05)
f = bw.mesh.element_frames(coor, conn)
values = np.zeros((len(side), 2))
values[np.isin(side, ["left", "right"]), 1] = sigma   # t_n = sigma: t = -sigma e1 on the left, +sigma e1 on the right
bc_t = bw.BoundaryConditions.tractions(values)

system_t = bw.ElasticSystem("2DS0", [E, nu], (coor, conn), bc_t)
sol_t = system_t.solve(rtol=1e-10)
print(f"free rigid modes: {system_t._cons.m}, multipliers: {sol_t.mu}, "
      f"GMRES iterations: {sol_t.info.iterations}")

# remove the rigid motion (a1, a2, omega) fitting u - u_exact best (weighted by the element lengths)
x = f.centroids
du = f.to_global(sol_t.u) - exact_u(x)
A = np.zeros((2 * len(x), 3))
A[0::2, 0] = 1.0; A[1::2, 1] = 1.0
A[0::2, 2] = -x[:, 1]; A[1::2, 2] = x[:, 0]
w = np.sqrt(np.repeat(f.sizes, 2))
rigid = np.linalg.lstsq(w[:, None] * A, w * du.ravel(), rcond=None)[0]
u_fit = (f.to_global(sol_t.u).ravel() - A @ rigid).reshape(-1, 2)
err_u_t = np.linalg.norm(u_fit - exact_u(x)) / np.linalg.norm(exact_u(x))
err_s_t = np.abs(system_t.stresses(pts, sol_t) - SIG).max() / sigma
print(f"rigid motion removed: translation ({rigid[0]:.3e}, {rigid[1]:.3e}), rotation {rigid[2]:.3e}")
print(f"relative error, boundary displacements (up to a rigid motion): {err_u_t:.2e}")
print(f"max stress error at the interior points / sigma: {err_s_t:.2e}")
```

The multipliers are zero up to round-off, as they must be for equilibrated data. The rigid modes are constrained to have no weighted component in the boundary displacement: the fitted translation is minus the exact displacement at the centre of the rectangle, $(\sigma(1-\nu^2)/E, -\sigma\nu(1+\nu)/(2E)) = (0.375, -0.0625)$, and the rotation is zero. The errors are of the size of those of the problem with rollers on the same mesh ($h = 0.05$).

## Why not the hypersingular kernel alone

A former version of this notebook solved $\mathbb{H}\,\Delta\mathbf{u} = \mathbf{t}$ on the boundary with the kernel `2DS0-H` alone: this is an indirect formulation (a fictitious displacement-discontinuity layer, {cite}`CrSt83`), whose unknown is the density of the layer and not the displacement of the body, and it compared that density with the displacement (errors of 54 % and 136 %). The displacement of the body is the field of the layer inside the body; `ElasticSystem` uses instead the direct formulation above, whose unknowns are the boundary displacement and traction themselves, and which takes mixed boundary conditions and the rigid modes into account.
