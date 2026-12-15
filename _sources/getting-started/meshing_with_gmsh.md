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

# Meshes: gmsh and `bw.mesh`

BigWham takes a mesh as two NumPy arrays: the coordinates of the nodes `coor` (one row per node) and the connectivity `conn` (one row per element, the node indices of its vertices). Simple geometries (a straight crack, a rectangle) can be meshed by hand; anything else is better meshed with [gmsh](https://gmsh.info), whose Python API (`import gmsh`) builds the geometry, assigns names to its parts (physical groups) and generates the mesh.

The module `bigwham4py.mesh` (here `bw.mesh`) does the rest:

- `bw.mesh.read(file)` reads a mesh file with [meshio](https://github.com/nschloe/meshio) and returns one `(coor, conn)` pair per physical group, each with its own compact node numbering (segments for 2D, triangles or rectangles for 3D);
- `bw.mesh.orientation`, `orient` and `flip` check and fix the direction of the element normals;
- `bw.mesh.mesh_report` and `bw.mesh.distance_ratio` give the numbers to judge a mesh (element sizes, size ratio of neighbours, triangle aspect, free edges, distance between parts).

The orientation matters because the normal of each element fixes the sign of everything else (BigWham 2.0 conventions, `docs/kernel_conventions.md` of BigWham):

- the normal of a segment from node A to node B is $\mathbf{n} = \mathbf{e}_3 \times \mathbf{s}$, with $\mathbf{s} = (B-A)/|B-A|$: it points to the left of A → B;
- the normal of a triangle (or rectangle) $v_1, v_2, v_3$ is along $(\mathbf{v}_2-\mathbf{v}_1)\times(\mathbf{v}_3-\mathbf{v}_1)$: the vertices are counterclockwise seen from the side the normal points to;
- on the boundary of a body, the normal must point out of the body (the outer boundary of a 2D body is clockwise, a hole counterclockwise);
- on a crack, the normal points from the $-$ face to the $+$ face, and the displacement discontinuity is $\Delta\mathbf{u} = \mathbf{u}^+ - \mathbf{u}^-$. Either choice is valid: it is set by the node order of the mesh.

We mesh a 2D plate with a hole, then a 3D penny-shaped crack next to a spherical cavity, check and fix their orientation, and close with a pressurised penny-shaped crack solved on the gmsh mesh and compared with Sneddon's solution. The mesh files are written to a temporary directory.

```{code-cell} ipython3
import os
import tempfile

import gmsh
import matplotlib.pyplot as plt
import numpy as np

import bigwham4py as bw
from bwtutorials.solutions.penny_shaped_crack_uniform import width

tmpdir = tempfile.TemporaryDirectory()  # the .msh files of this notebook go there
```

## A 2D body: a square plate with a circular hole

The plate is the square $[-2,2]^2$ with a hole of radius $0.5$ at its centre. We use the OpenCASCADE kernel of gmsh (`gmsh.model.occ`): a rectangle minus a disk. A 2D BEM needs the boundary curves only, so we generate the 1D mesh (`generate(1)`), with an element size of 0.2 on the outer boundary and 0.05 on the hole. The two physical groups, `outer` and `hole`, become the parts of the mesh read by `bw.mesh`.

A gmsh session starts with `gmsh.initialize()` and ends with `gmsh.finalize()`; the option `General.Terminal = 0` keeps it quiet.

```{code-cell} ipython3
R_hole, L_half = 0.5, 2.0
h_outer, h_hole = 0.2, 0.05

gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)   # no gmsh messages
gmsh.model.add("plate_with_hole")
occ = gmsh.model.occ
square = occ.addRectangle(-L_half, -L_half, 0.0, 2 * L_half, 2 * L_half)
disk = occ.addDisk(0.0, 0.0, 0.0, R_hole, R_hole)
plate, _ = occ.cut([(2, square)], [(2, disk)])   # the square minus the disk
occ.synchronize()

# curves of the boundary: the hole is the one inside the box |x|, |y| < 0.6
box = (-0.6, -0.6, -0.1, 0.6, 0.6, 0.1)
hole_curves = [tag for _, tag in gmsh.model.getEntitiesInBoundingBox(*box, dim=1)]
outer_curves = [tag for _, tag in gmsh.model.getBoundary(plate, oriented=False)
                if tag not in hole_curves]
gmsh.model.addPhysicalGroup(1, outer_curves, name="outer")
gmsh.model.addPhysicalGroup(1, hole_curves, name="hole")

# element sizes prescribed at the geometric points (corners, point of the circle)
gmsh.model.mesh.setSize(gmsh.model.getEntities(0), h_outer)
gmsh.model.mesh.setSize(gmsh.model.getEntitiesInBoundingBox(*box, dim=0), h_hole)
gmsh.model.mesh.generate(1)   # curves only
plate_file = os.path.join(tmpdir.name, "plate_with_hole.msh")
gmsh.write(plate_file)        # only the elements of the physical groups are written
gmsh.finalize()

parts = bw.mesh.read(plate_file)   # {group name: (coor, conn)}
for name, (coor, conn) in parts.items():
    print(f"{name}: coor {coor.shape}, conn {conn.shape}")
```

The segments are 2D: `coor` has two columns (`bw.mesh` checks that the $z$ coordinate of the file is zero).

### What `orientation` reports

`bw.mesh.orientation(coor, conn)` splits a mesh into connected components and tells, for each, whether it is closed (a loop in 2D, a closed surface in 3D), whether its elements are consistently oriented, whether the normals point out of the region the component encloses (`"outward"`) or into it (`"inward"`), and the enclosed area (2D) or volume (3D).

```{code-cell} ipython3
def show_orientation(name, coor, conn):
    for comp in bw.mesh.orientation(coor, conn):
        print(f"{name:7s}: {len(comp['elements'])} elements, closed {comp['closed']}, "
              f"consistent {comp['consistent']}, normals {comp['normals']}, measure {comp['measure']}")

for name, (coor, conn) in parts.items():
    show_orientation(name, coor, conn)
```

gmsh orders the boundary of a surface counterclockwise: both loops have their normals pointing into the region they enclose. For the hole this is what BigWham needs (the normal points out of the plate, into the hole); for the outer boundary it is not: its normals point into the plate. `bw.mesh.orient` makes each closed component consistent and outward or inward, as asked; it keeps the order of the elements.

```{code-cell} ipython3
coor_out, conn_out = parts["outer"]
coor_hole, conn_hole = parts["hole"]
conn_out = bw.mesh.orient(coor_out, conn_out, "outward")    # outer boundary: normals out of the plate
conn_hole = bw.mesh.orient(coor_hole, conn_hole, "inward")  # hole: normals into the hole (out of the plate)
show_orientation("outer", coor_out, conn_out)
show_orientation("hole", coor_hole, conn_hole)
```

We check the result against the geometry. The area enclosed by the outer loop is that of the square, 16. The hole is meshed by a polygon inscribed in the circle: with $n$ equal segments, its area is $\tfrac{n}{2}R^2\sin(2\pi/n)$, slightly less than $\pi R^2$. The normal of each segment of the hole must point to the centre, $\mathbf{n} = -\mathbf{x}_c/|\mathbf{x}_c|$ at its midpoint $\mathbf{x}_c$; the normal of each segment of the outer boundary must point away from the plate. `bw.mesh.element_frames` returns the normals as BigWham computes them.

```{code-cell} ipython3
area_out = bw.mesh.orientation(coor_out, conn_out)[0]["measure"]
area_hole = bw.mesh.orientation(coor_hole, conn_hole)[0]["measure"]
n_seg = len(conn_hole)
polygon = 0.5 * n_seg * R_hole**2 * np.sin(2 * np.pi / n_seg)
print(f"outer loop: area {area_out:.12f} (square: {4 * L_half**2})")
print(f"hole: {n_seg} segments, area {area_hole:.10f}, inscribed regular polygon {polygon:.10f}, "
      f"circle {np.pi * R_hole**2:.10f}")

fr_hole = bw.mesh.element_frames(coor_hole, conn_hole)
to_centre = -fr_hole.centroids / np.linalg.norm(fr_hole.centroids, axis=1)[:, None]
print("hole: min of n . (towards the centre) =", np.einsum("ij,ij->i", fr_hole.normals, to_centre).min())

fr_out = bw.mesh.element_frames(coor_out, conn_out)
side = np.argmax(np.abs(fr_out.centroids), axis=1)            # the side x = ±2 or y = ±2 of each segment
rows = np.arange(len(side))
outward = np.sign(fr_out.centroids[rows, side]) * fr_out.normals[rows, side]
print("outer: min of n . (outward normal of the square) =", outward.min())
```

The enclosed areas are exact to round-off (the gmsh nodes of the circle are equally spaced) and every normal points the right way.

```{code-cell} ipython3
fig, ax = plt.subplots(figsize=(5, 5))
for coor, conn, color in [(coor_out, conn_out, "b"), (coor_hole, conn_hole, "r")]:
    fr = bw.mesh.element_frames(coor, conn)
    for e in conn:
        ax.plot(coor[e, 0], coor[e, 1], color + "-", lw=1)
    ax.quiver(fr.centroids[:, 0], fr.centroids[:, 1], fr.normals[:, 0], fr.normals[:, 1],
              color=color, scale=25, width=0.004)
ax.set_aspect("equal")
ax.set_title("normals after orient: out of the plate")
plt.show()
```

A mesh assembled by hand, or from curves of different orientations, can mix the two directions. `orientation` then reports `consistent False` (and no direction), and `orient` repairs it. Here we reverse every fifth segment of the oriented outer boundary with `bw.mesh.flip` and let `orient` restore it:

```{code-cell} ipython3
mixed = conn_out.copy()
mixed[::5] = bw.mesh.flip(mixed[::5])
show_orientation("mixed", coor_out, mixed)
repaired = bw.mesh.orient(coor_out, mixed, "outward")
print("orient restores the outer boundary:", np.array_equal(repaired, conn_out))
```

`ElasticSystem` (the layer of `bigwham4py` for bodies with a boundary) refuses a boundary that is not made of closed, consistently oriented loops, and decides from the orientation whether the body is bounded (some loop with outward normals) or the infinite region outside cavities: orient the boundary before building it.

## A 3D crack and a closed surface

We now mesh, in one gmsh model, a penny-shaped crack of radius $a=1$ in the plane $z=0$ (physical group `crack`) and a spherical cavity of radius 0.5 centred at $(0, 0, 2)$ (group `cavity`, the surface of a ball). The crack is refined towards its front with two mesh size fields: a `Distance` field (distance to the circle of the front) and a `Threshold` field, the size growing linearly from `h_front` on the front to `h_center` at a distance of $0.5a$ and beyond. The cavity gets the size `h_center`. With a background size field, the sizes of the points and of the curvature are switched off; we use the frontal-Delaunay algorithm (`Mesh.Algorithm = 6`).

```{code-cell} ipython3
a = 1.0
h_front, h_center = 0.03, 0.1

gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
gmsh.model.add("penny_and_cavity")
occ = gmsh.model.occ
crack = occ.addDisk(0.0, 0.0, 0.0, a, a)            # disk in the plane z = 0
ball = occ.addSphere(0.0, 0.0, 2.0, 0.5)
occ.synchronize()
front = [tag for _, tag in gmsh.model.getBoundary([(2, crack)], oriented=False)]
sphere = [tag for _, tag in gmsh.model.getBoundary([(3, ball)], oriented=False)]
gmsh.model.addPhysicalGroup(2, [crack], name="crack")
gmsh.model.addPhysicalGroup(2, sphere, name="cavity")

field = gmsh.model.mesh.field
dist = field.add("Distance")
field.setNumbers(dist, "CurvesList", front)
field.setNumber(dist, "Sampling", 200)
size = field.add("Threshold")
field.setNumber(size, "InField", dist)
field.setNumber(size, "SizeMin", h_front)
field.setNumber(size, "SizeMax", h_center)
field.setNumber(size, "DistMin", 0.0)
field.setNumber(size, "DistMax", 0.5 * a)
field.setAsBackgroundMesh(size)
for option in ("Mesh.MeshSizeExtendFromBoundary", "Mesh.MeshSizeFromPoints", "Mesh.MeshSizeFromCurvature"):
    gmsh.option.setNumber(option, 0)
gmsh.option.setNumber("Mesh.Algorithm", 6)
gmsh.model.mesh.generate(2)   # surfaces
penny_file = os.path.join(tmpdir.name, "penny_and_cavity.msh")
gmsh.write(penny_file)
gmsh.finalize()

parts3d = bw.mesh.read(penny_file)
coor_c, conn_c = parts3d["crack"]
coor_s, conn_s = parts3d["cavity"]
print("crack:", conn_c.shape, " cavity:", conn_s.shape)
```

### `mesh_report`

`bw.mesh.mesh_report` gives the element sizes (the longest edge of each triangle), the largest size ratio of two elements sharing a node, the largest triangle aspect ratio (1 for an equilateral triangle) and the number of free edges (edges used by one triangle only), with the orientation of each component.

```{code-cell} ipython3
for name, (coor, conn) in parts3d.items():
    rep = bw.mesh.mesh_report(coor, conn)
    print(f"{name}: {rep['n_elements']} triangles, {rep['n_nodes']} nodes, "
          f"h in [{rep['h_min']:.3f}, {rep['h_max']:.3f}] (mean {rep['h_mean']:.3f}), "
          f"neighbour size ratio <= {rep['size_ratio_max']:.2f}, aspect <= {rep['aspect_max']:.2f}, "
          f"free edges {rep['free_edges']}")
    show_orientation(name, coor, conn)
```

The free edges of the crack are its front: we check that their nodes lie on the circle $r=a$. The cavity has none: it is a closed surface, consistently oriented, with normals pointing out of the ball. Its enclosed volume is that of a polyhedron inscribed in the sphere, a little smaller than $\tfrac{4}{3}\pi (0.5)^3$.

```{code-cell} ipython3
edges = np.sort(np.concatenate([conn_c[:, [0, 1]], conn_c[:, [1, 2]], conn_c[:, [2, 0]]]), axis=1)
unique_edges, count = np.unique(edges, axis=0, return_counts=True)
front_nodes = np.unique(unique_edges[count == 1])
r_front = np.linalg.norm(coor_c[front_nodes, :2], axis=1)
print(f"crack: {np.sum(count == 1)} free edges, their nodes at r in [{r_front.min():.12f}, {r_front.max():.12f}]")

vol = bw.mesh.orientation(coor_s, conn_s)[0]["measure"]
print(f"cavity: enclosed volume {vol:.5f}, sphere {4 / 3 * np.pi * 0.5**3:.5f} "
      f"(relative difference {vol / (4 / 3 * np.pi * 0.5**3) - 1:.2%})")
```

For a cavity, the normal must point out of the body, i.e. into the ball: `orient(..., "inward")`. We check that every normal now points towards the centre of the sphere (the facets are flat, so $\mathbf{n}$ makes a small angle with the radius).

```{code-cell} ipython3
conn_s = bw.mesh.orient(coor_s, conn_s, "inward")
show_orientation("cavity", coor_s, conn_s)
fr_s = bw.mesh.element_frames(coor_s, conn_s)
towards = np.array([0.0, 0.0, 2.0]) - fr_s.centroids
towards /= np.linalg.norm(towards, axis=1)[:, None]
print("cavity: min of n . (towards the centre) =", np.einsum("ij,ij->i", fr_s.normals, towards).min())
```

`bw.mesh.distance_ratio` estimates the smallest distance between two parts over the size of the elements concerned. Below about 4, the interaction of two parts (a crack and a boundary, two cracks) is not resolved by piece-wise constant elements; below 1 the results are meaningless.

```{code-cell} ipython3
print(f"distance ratio crack - cavity: {bw.mesh.distance_ratio(parts3d['crack'], (coor_s, conn_s)):.1f}")
```

## The orientation of a crack

For an open surface, `orientation` reports `closed False` and no direction: a crack encloses nothing, and both orientations are valid. (It also reports `consistent False`: `bw.mesh` checks the consistency of closed components only.) The normals of a crack are checked directly, from `element_frames` or, once the matrix is built, from `BEMatrix.get_element_normals`. The OpenCASCADE disk of gmsh has its normal along $+\mathbf{e}_3$, and so have all the triangles:

```{code-cell} ipython3
show_orientation("crack", coor_c, conn_c)
n_c = bw.mesh.element_frames(coor_c, conn_c).normals
print("crack: n . e_3 in [", n_c[:, 2].min(), ",", n_c[:, 2].max(), "]")
```

What changes if the normals are $-\mathbf{e}_3$ (as with a gmsh surface built from clockwise curve loops)? We solve the crack under a uniform internal pressure $p$, $\mathbb{E}_H\cdot\Delta\mathbf{u} = -(0, 0, p)$ in the local components $(s_1, s_2, n)$ of each element, on the mesh and on the same mesh with every element reversed by `flip`. We compare the normal displacement discontinuity in local components, its $z$ component in global axes (from `convert_to_global`), and the displacement at two points above and below the crack.

```{code-cell} ipython3
G, nu, p = 1.0, 0.25, 1.0
E = 2 * G * (1 + nu)
obs = np.array([[0.3, 0.2, 0.5], [0.1, 0.0, -0.4]])

for label, conn in [("normals +e3", conn_c), ("normals -e3 (flipped)", bw.mesh.flip(conn_c))]:
    H = bw.BEMatrix("3DT0-H", coor_c, conn, np.array([E, nu]), max_leaf_size=32, eta=3.0,
                    eps_aca=1e-4, verbose=False)
    t = np.zeros(H.shape[0])
    t[2::3] = -p                               # H.DD = -(tau_1, tau_2, p): local components
    dd, info = bw.solve(H, t, M="ilu", rtol=1e-8)
    dd_global = H.convert_to_global(dd)
    print(f"{label}: GMRES {info.iterations} it., local normal DD at the centre "
          f"{dd[2::3][np.argmin(np.linalg.norm(H.getCollocationPoints(), axis=1))]:+.4f}, "
          f"global DD_z: mean {dd_global[2::3].mean():+.4f}")
    print("    u at the two points:", np.round(H.compute_displacements(obs, dd), 6).tolist())
```

The physical solution is the same: the local opening is positive in both cases and the displacements around the crack are identical. What changes is which face is $+$: with the normals along $-\mathbf{e}_3$, $\Delta\mathbf{u} = \mathbf{u}(z=0^-) - \mathbf{u}(z=0^+)$, and the $z$ component of the displacement discontinuity in global axes, the quantity plotted as "width" in several tutorials (`d_global[2::3]`), is negative. The orientation also matters as soon as data are given in global axes: a remote stress $\boldsymbol{\sigma}^\infty$ gives the traction $\boldsymbol{\sigma}^\infty\cdot\mathbf{n}$, a shear load or a prescribed slip must be expressed in the frame $(\mathbf{s}_1, \mathbf{s}_2, \mathbf{n})$ of each element. The fix is `bw.mesh.flip(conn)`, which reverses the normals and keeps the first vertex of each element. (On a body boundary, a wrong orientation is not a matter of convention: it puts the body on the wrong side.)

## A pressurised penny-shaped crack on the gmsh mesh

We compare the opening of the crack under a uniform pressure $p$ with Sneddon's solution {cite}`Sned46`,

$$
w(r) = \frac{8 (1-\nu^2)\, p}{\pi E}\sqrt{a^2-r^2} = \frac{4(1-\nu)\, p}{\pi G}\sqrt{a^2-r^2},
$$

at the collocation points (the area centroids of the triangles). On a graded mesh, a plain $L_2$ norm over the collocation points gives the many small elements of the front a large weight; we measure the error with the norm weighted by the element areas $A_e$, $\|e\| = \big(\sum_e A_e (w_e - w(r_e))^2 / \sum_e A_e\, w(r_e)^2\big)^{1/2}$, and give the error at the centre.

For comparison, we solve the same problem on two uniform meshes of the disk, made with `penny_mesh` of `bwtutorials.meshes` (the gmsh mesher of the 3D tutorials: four quarter disks, element size given at the centre and on the front, normals $+\mathbf{e}_3$): one with about the same number of elements as the graded mesh ($h=0.06$), one with the size of the graded mesh at the centre ($h=0.1$).

```{code-cell} ipython3
from bwtutorials.meshes import penny_mesh

def solve_penny(coor, conn):
    H = bw.BEMatrix("3DT0-H", coor, conn, np.array([E, nu]), max_leaf_size=32, eta=3.0,
                    eps_aca=1e-4, verbose=False)
    t = np.zeros(H.shape[0])
    t[2::3] = -p
    dd, info = bw.solve(H, t, M="ilu", rtol=1e-8)
    r = np.linalg.norm(H.getCollocationPoints()[:, :2], axis=1)
    w_num, w_ref = dd[2::3], width(r, R=a, sig=p, G=G, nu=nu)
    area = bw.mesh.element_frames(coor, conn).sizes
    err = np.sqrt(np.sum(area * (w_num - w_ref)**2) / np.sum(area * w_ref**2))
    k = np.argmin(r)
    return r, w_num, err, w_num[k] / w_ref[k] - 1, info.iterations

meshes = {f"graded (gmsh fields, h = {h_front} to {h_center})": (coor_c, conn_c),
          "uniform (penny_mesh, h = 0.06)": penny_mesh(a, 0.06, 0.06),
          "uniform (penny_mesh, h = 0.1)": penny_mesh(a, 0.1, 0.1)}
results = {}
for label, (coor, conn) in meshes.items():
    results[label] = solve_penny(coor, conn)
    r, w_num, err, err_c, its = results[label]
    print(f"{label}: {len(conn)} triangles, GMRES {its} it., "
          f"relative error (area-weighted L2) {err:.2%}, at the centre {err_c:+.2%}")
```

```{code-cell} ipython3
fig, ax = plt.subplots()
for (label, (r, w_num, *_)), mark in zip(results.items(), [".", "x", "+"]):
    ax.plot(r, w_num, mark, ms=3, label=label)
rr = np.linspace(0, a, 200)
ax.plot(rr, width(rr, R=a, sig=p, G=G, nu=nu), "k-", label="Sneddon")
ax.set_xlabel("$r/a$")
ax.set_ylabel(r"opening $w\, G/p$")
ax.legend()
plt.show()
```

On the gmsh mesh refined towards the front (2393 triangles), the relative error of the opening is 4.0 % (area-weighted $L_2$), the numerical opening being 1.8 % too large at the centre. The uniform mesh with the same number of elements ($h=0.06$, 2404 triangles) does better, 2.7 % and 0.9 %, and the uniform mesh with the size of the graded mesh at its centre ($h=0.1$, 832 triangles) does almost as well as the graded mesh, 4.4 % and 1.5 %, with three times fewer elements. For this problem and these sizes, the error on the opening of the whole crack is set by the largest elements, not by those at the front: with piece-wise constant elements, refining towards the front alone does not pay for the opening. It pays when the quantity of interest is local to the front, such as the stress intensity factor (see the tip correction of `bw.fracture`). All three errors are discretisation errors, consistent with the other penny-shaped crack tutorials (3.2 % with 7652 triangles of sizes 0.1 to 0.02 in the point $L_2$ norm).

```{code-cell} ipython3
tmpdir.cleanup()
```
