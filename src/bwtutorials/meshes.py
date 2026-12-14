"""Meshes of the tutorials, made with the gmsh Python API (``import gmsh``).

penny_mesh: a disk of triangles (a penny-shaped crack) in the plane z = z0,
with the element normals along +e3.
"""

import numpy as np


def penny_mesh(radius=1.0, center_size=0.1, edge_size=0.1, *, center=(0.0, 0.0, 0.0),
               algorithm=2):
    """
    Triangle mesh of a disk of radius `radius` in the plane z = center[2],
    made with gmsh from four quarter disks. The target element size is
    `center_size` at the centre and `edge_size` on the circle (the crack
    front), interpolated in between by gmsh.

    The four curve loops are counterclockwise seen from +z, so that the
    normal of every triangle, (v2 - v1) x (v3 - v1), is +e3: the + face of
    the crack is on the side z > center[2].

    :param radius: radius of the disk
    :param center_size: element size at the centre
    :param edge_size: element size on the circle
    :param center: centre of the disk (x, y, z)
    :param algorithm: gmsh 2D meshing algorithm (option Mesh.Algorithm;
        2: automatic, 5: Delaunay, 6: frontal-Delaunay)
    :return: coor (n_nodes, 3), conn (n_triangles, 3), as BigWham takes them
    """
    import gmsh

    own_session = not gmsh.isInitialized()
    if own_session:
        gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)  # quiet
        gmsh.model.add("penny")
        geo = gmsh.model.geo
        x0, y0, z0 = (float(c) for c in center)
        c = geo.addPoint(x0, y0, z0, center_size)
        rim = [geo.addPoint(x0 + radius * np.cos(t), y0 + radius * np.sin(t), z0, edge_size)
               for t in 0.5 * np.pi * np.arange(4)]  # right, top, left, bottom
        radii = [geo.addLine(c, p) for p in rim]  # centre -> rim, shared by two quarters
        arcs = [geo.addCircleArc(rim[k], c, rim[(k + 1) % 4]) for k in range(4)]
        for k in range(4):  # centre -> rim k -> rim k+1 -> centre: counterclockwise
            loop = geo.addCurveLoop([radii[k], arcs[k], -radii[(k + 1) % 4]])
            geo.addPlaneSurface([loop])
        geo.synchronize()
        gmsh.option.setNumber("Mesh.Algorithm", algorithm)
        gmsh.model.mesh.generate(2)
        gmsh.model.mesh.setOrder(1)
        tags, xyz, _ = gmsh.model.mesh.getNodes()
        _, tri = gmsh.model.mesh.getElementsByType(2)  # 3-node triangles
        gmsh.model.remove()
    finally:
        if own_session:
            gmsh.finalize()
    index = np.zeros(int(tags.max()) + 1, dtype=np.int64)
    index[tags.astype(np.int64)] = np.arange(len(tags))
    conn = index[np.asarray(tri, dtype=np.int64)].reshape(-1, 3)
    used, conn = np.unique(conn, return_inverse=True)
    coor = np.asarray(xyz, dtype=np.float64).reshape(-1, 3)[used]
    return np.ascontiguousarray(coor), np.ascontiguousarray(conn.reshape(-1, 3))
