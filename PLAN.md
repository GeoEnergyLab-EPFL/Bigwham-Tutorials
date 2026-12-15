# Bigwham-Tutorials: plan

Last update: 2026-12-14.

This repository is a Jupyter Book of worked examples of `bigwham4py`, the
Python package of [BigWham](https://github.com/GeoEnergyLab-EPFL/BigWham).
BigWham 2.0 (branch `dev`, release in preparation) changes the sign of the
displacement discontinuity, the kernel table and the Python API, and adds
layers to solve problems (`bw.solve`, `ElasticSystem`, `bw.fracture`,
`bw.mesh`). The tutorials are moved to 2.0 first (step A), then reorganised
around the new layers (step B), then extended (step C).

This file replaces the roadmap of `examples/Examples.md`.

## Decisions

| Topic | Decision |
|---|---|
| Order of work | Step A (port the existing examples to 2.0) before any restructuring or new example |
| Notebook format | MyST Markdown notebooks (`.md`, `{code-cell}` blocks), paired with a local `.ipynb` by jupytext. Only the `.md` is committed; outputs are never committed |
| Sync of the pairs | Git pre-commit hook `.githooks/pre-commit` (`jupytext --sync` on every paired notebook; stops the commit if a `.md` changed). Enabled per clone with `git config core.hooksPath .githooks` |
| Book build | Locally, on a Mac, with execution of the notebooks (cached); published to the `gh-pages` branch |
| Drafts | Local folder `drafts/`, ignored by git: examples under development or kept unpublished. Nothing unpublished is ever pushed (the repository is public) |
| Folder layout | By problem type first, then dimension (below) |

## Repository layout (target)

```
Bigwham-Tutorials/
├── PLAN.md, CLAUDE.md, README.md, CITATION.cff, CONTRIBUTORS.md
├── pyproject.toml            # uv environment: bigwham4py, jupyter-book, jupytext, matplotlib, meshio, pytest
├── _config.yml, _toc.yml     # Jupyter Book configuration and table of contents
├── intro.md                  # (from frontmatter.md)
├── install.md                # installing bigwham4py and this environment
├── conventions.md            # sign of the DD, local frames, kernel names and types
├── getting-started/          # first steps (BEMatrix + bw.solve), fields at points, preconditioners, save / load
├── infinite-medium/
│   ├── 2d/                   # Griffith, arc, Dugdale, finite dislocation, S0 vs S1, simplified 3D
│   ├── 3d/                   # penny-shaped (T0, R0), blade, elliptical, dislocation checks
│   └── axisymmetric/
├── half-space/               # cracks and dislocations near a free surface, Okada
├── bounded-bodies/
│   ├── 2d/                   # ElasticSystem: Kirsch, Lamé, uniaxial pull, mixed conditions
│   └── 3d/
├── bounded-bodies-cracks/
│   ├── 2d/                   # centre-crack specimen, crack from a hole, DENT, three-point bending
│   └── 3d/                   # penny-shaped crack in a cube, crack and borehole
├── performance/              # H-matrix scaling, threads
├── src/bwtutorials/          # analytical solutions (from solutions/), mesh and plotting helpers
├── tests/                    # pytest: the analytical solutions, and every notebook runs
├── references.bib
└── drafts/                   # local only, ignored by git
```

The folders are also the parts of the book (`_toc.yml`).

## Step A: port the existing examples to bigwham4py 2.0

### A0. Environment
- [x] `pyproject.toml`, `uv.lock`, `.python-version` (3.12): `bigwham4py`
      built from the local `~/Codes/BigWham_dev` (uv path source) until 2.0
      is tagged, then from the tag; `jupyter-book<2` (Jupyter Book 2 is a
      different tool, see the open questions); `jupytext`, `ipykernel`,
      `ghp-import`, `matplotlib`, `scipy`, `meshio`; dev group `pytest`,
      `jupyterlab`. Checked: bigwham4py 2.0.0, the README's Griffith example
      (opening 1.3 %, K_I 0.992), Jupyter Book 1.0.4, jupytext 1.19.8.
- [x] `.gitignore`: `.venv/` added; removed the rules that would hide needed
      files: `**/src` (the helper package), `**/include`, `*.json`, `*.msh`
      (gmsh meshes).
- [x] `.gitignore`: `*.ipynb` (A2).

### A1. Tooling
- [x] Pre-commit hook `.githooks/pre-commit` (tested: unpaired notebook,
      edit of the `.ipynb`, edit of the `.md` keeping the outputs, fresh clone,
      `drafts/` skipped).
- [x] `drafts/` ignored by git.
- [x] `CLAUDE.md`: choices and workflows.

### A2. Conversion (no change of content)
- [x] Each file moved to its folder (table below) with `git mv`;
      `examples/Examples.md` (now this plan) and `examples/.gitignore` removed.
- [x] Every notebook paired (`ipynb,md:myst`); the `.md` committed, the
      `.ipynb` untracked (local copies keep the 1.x outputs, for comparison in
      A3) and ignored. Checked: every non-empty cell (type, source, tags)
      identical after the conversion; jupytext drops empty cells and blank
      lines at the start or end of a cell. Fixed on the way: 6 cells of 3
      notebooks had a whole JSON snippet as a tag
      (`'{ "tags": ["scroll-output", ] }'`), replaced by the tag itself;
      kernel display names set to "Python 3" (kernel `python3` unchanged).
- [x] `solutions/` → `src/bwtutorials/solutions/` (installed in editable mode
      by `uv sync`); the notebooks and scripts import from
      `bwtutorials.solutions` (the `sys.path.append(os.getcwd() ...)` lines
      removed). `old_penny_shaped_crack.py` is imported by nothing: delete or
      keep in A3.
- [x] `gmsh` and `pygmsh` added to the environment (meshes of five 3D
      notebooks). Step B: replace pygmsh (no release since 2022) by the gmsh
      API or `bw.mesh`.
- [x] `_toc.yml`: same chapters as before, new paths. Python scripts (`*.py`
      examples) moved unchanged: convert to MyST notebooks or fold into the
      notebook they duplicate in A3.

### A3. Port, notebook by notebook
For each notebook: run it with bigwham4py 2.0, then
- the sign: DD = u⁺ − u⁻ (opening positive), `H·DD = −(τ, p)` for a crack
  with face pressure p and shear τ; every DD, displacement and stress of the
  former results changes sign: remove the sign fixes against the analytical
  solutions;
- `H_ILU_prec` / `H_jacobi_prec` (deprecated) → `bw.solve(H, t, M="ilu")`
  or `H.ilu_preconditioner()`;
- former kernel names: `2DP0-H` → `2DS0-H`, `Axi3DP0-H` → `Axi3DS0-H`;
- the comparison with the analytical solution still holds, with its error
  stated in the text.

| Current file | Target folder | Specific changes |
|---|---|---|
| `2d/bigwham_first_steps_griffith` | `getting-started/` | `H_ILU_prec` |
| `2d/displacements_stresses_griffith_crack_2DS0` | `getting-started/` | sign of fields |
| `2d/bigwham_hmat_computational_scaling_griffith` | `performance/` | |
| `3d/penny_shaped_crack_threading_timing` | `performance/` | `H_ILU_prec` |
| `2d/Arc_crack_isotropic_tension` | `infinite-medium/2d/` | `H_ILU_prec`; file name case (the TOC said `arc_...`) |
| `2d/Dugdale_crack_2DS0`, `_2DS1` | `infinite-medium/2d/` | sign of the cohesive law in the iterations (`matvec`) |
| `2d/Dugdale_crack_force_bc_2DS0`, `_2DS1` | `infinite-medium/2d/` | `2DP0-H` |
| `2d/displacements_stresses_griffith_crack_2DS1` | `infinite-medium/2d/` | 2DS1 stresses at points were wrong for inclined segments before 2.0 |
| `2d/finite_dislocation_2d` | `infinite-medium/2d/` | |
| `2d/griffith_crack_non_uniform_mesh_S0_vs_S1` | `infinite-medium/2d/` | `H_ILU_prec` |
| `2d/griffith_crack_problem_convergence_S0_vs_S1` | `infinite-medium/2d/` | `H_ILU_prec` |
| `2d/griffith_crack_problem_convergence_2DS0.py` | `infinite-medium/2d/` | script; overlaps the S0 vs S1 notebook |
| `2d/griffith_crack_problem_S3DP0.py` | `infinite-medium/2d/` | script; `S3DS0-H` |
| `3d/penny_shaped_crack_tensile_T0`, `_R0` | `infinite-medium/3d/` | `H_ILU_prec` |
| `3d/displacements_stresses_penny_shaped_crack_tensile` | `infinite-medium/3d/` | sign of fields |
| `3d/blade_crack_tensile_T0` | `infinite-medium/3d/` | `H_ILU_prec` |
| `3d/triangular_dislocation_T0_fs_checks` | `infinite-medium/3d/` | sign of fields |
| `Axisymmetry/*` (4 notebooks, 1 script) | `infinite-medium/axisymmetric/` | `Axi3DP0-H`, `H_ILU_prec` |
| `3d/half_space_deep_penny_shaped_crack_tensile_T0` | `half-space/` | frame of `HS-3DT0` elements is now that of `3DT0` (not strike / dip / normal) |
| `2d/uniaxial_pull_2d` | `bounded-bodies/2d/` | `2DP0-H`; compare with `ElasticSystem` in step B |

- [x] All 24 notebooks and the 3 scripts ported (commits 3ca57c3 to
      00a3360, 2026-12-14). Each runs in a fresh kernel without error or
      bigwham4py warning; every result matches its reference without sign
      fix and its 1.x magnitude; the error is printed and stated.
- [x] Defects of the 1.x code found and fixed on the way: RMSE computed as
      sqrt((Σe)²/N) (Griffith convergence notebooks and scripts,
      axisymmetric notebooks; the "RMSE rate ½ of the L2 rate" sentences
      came from it); Dugdale error measures (sign-dependent metric, physical
      vs scaled opening compared, last node commented out); random meshes
      with folded elements (±0.75 h, hidden by `np.abs`); the axisymmetric
      shear notebook compared the normal DD (zero) with the slip;
      `conn=swap_cs` (NameError in a fresh kernel); text and code
      inconsistencies on the mesh size of the blade crack.

#### Found in A3: decisions (2026-12-14)
1. `finite_dislocation_2d`: keep the NaN gap on the segment (the rest of
   the plots agrees with the analytical solution). Done.
2. Scripts: `griffith_crack_problem_convergence_2DS0` kept as its own
   notebook (done, in the TOC); `griffith_crack_problem_S3DP0.py` became the
   notebook `griffith_crack_S3DS0` with a height sweep (done, in the TOC); the strain script moved to
   `drafts/` (done).
3. Point-load axisymmetric notebook redesigned against exact references
   (done, 83d50bb).
4. Non-uniform Griffith notebook: text fixed to describe the mesh as coded
   and when refinement helps (done, f978bde).
5. `uniaxial_pull_2d`: wrong in 1.x and 2.0 (it uses only the traction
   kernel); redo it properly with `ElasticSystem` (step B).
6. Nikkhoo & Walter stresses in `triangular_dislocation_T0_fs_checks`:
   cause found. The copied values come from the first release of their
   MATLAB code (2014-07-30), which computes ν = μ/(2(λ+μ)) instead of
   λ/(2(λ+μ)) (right only for λ = μ; fixed in their update of 2016-10-18):
   strains with ν = 0.15 instead of 0.35. This reproduces every copied value
   to 4 digits (one set, point 2 along e₁, is for a dip slip −e₁). The
   corrected code (cutde) equals BigWham to 1e-14. Done (option B): the
   notebook uses the corrected values (agreement with BigWham 4.7e-5, the
   rounding of the 4 digits) and a note gives the moduli (μ = 1, λ = 7/3)
   and the history of the error.
7. `old_penny_shaped_crack.py` moved to `drafts/` (done).

#### Small defects of the 1.x notebooks: fixed
- Wrong labels and legends (u₂ plot labelled u₁, arc-crack slip legend),
  typo, leftover cell; G and R_w of the text made equal to the code.
- Timing with wall-clock time (`time.perf_counter`) instead of
  `process_time` (CPU time summed over the threads) or a reset timer.
- `width_finite_region`: finite at r = R_w, scaled by R (32ba57e).
- Dugdale 2DS1: tractions compared at the collocation points (were at the
  nodes), opening at |x| = a from its exact limit (was hard-coded
  0.6618431437, exact 0.6619068; error at 1e5 elements 8.5e-3 → 3.7e-3,
  slope 0.42 → 0.50); inverse 2DS1: analytical opening at the nodes (was at
  the collocation points; errors 2–3.5 times smaller, slope 0.88); `c` no
  longer overwritten by `np.polyfit`.
- `Weer96` and `Sned46` added to `references.bib` and cited.
- numpy RuntimeWarnings of the R0 notebook silenced where the NaN outside
  the crack is intended.
- Left: `penny_shaped_crack_threading_timing` does not vary the thread count
  (step B, performance chapter); `\bm{}` in the arc-crack notebook: replaced
  by `\boldsymbol{}` in A4.

### A4. Book
- [x] `_config.yml`: `execute_notebooks: cache` (only notebooks whose code
      changed are re-run), timeout 600 s per cell; `exclude_patterns`
      (`.venv`, `_build`, `drafts`, checkpoints): without it Sphinx read the
      Markdown, reST and even a notebook of the installed packages
      (`only_build_toc_files` does not prevent it); empty `logo` key removed.
- [x] The paired `.ipynb` are not read (`only_build_toc_files`): no
      duplicate documents.
- [x] Warnings fixed: one bibliography for the book, `references.md` (the
      per-page bibliographies repeated every reference, and a key cited in
      several pages cannot be listed in several filtered bibliographies);
      heading levels; `\bm{}` → `\boldsymbol{}` (MathJax 3 has no `\bm`).
- [x] Full build without warnings (Jupyter Book 1.0.4, 54 s from an empty
      cache, 2026-12-14).
- [x] `_toc.yml`: every ported notebook, parts following the folders
      (getting started; infinite medium 2D, 3D, axisymmetric; half space;
      performance; references); `uniaxial_pull_2d` left out until step B.
- [ ] Publish (`ghp-import`), when the user decides.

## Step B: reorganise around the bigwham4py 2.0 layers

- [x] `conventions.md` (signs, right-hand sides, local frames per family,
      layout, `convert_to_local`, body boundaries, kernel names and types,
      `list_kernels()` keys, properties and units, geometry errors) and
      `install.md`; front page updated (version 2.0, parts).
- [x] `getting-started/`: `solvers_and_preconditioners` (bw.solve,
      SolveInfo, Jacobi / block-Jacobi / ILU, GMRES vs BiCGStab, restart,
      2D uniform and graded meshes, 3D penny); `crack_tips_and_sif` (tip
      correction, K_I, K_II, K_III in 2D and 3D, refinement);
      `bematrix_toolbox` (list_kernels, square / rectangular / point
      receivers, frames, fields and displacement gradients at points,
      save / load); `meshing_with_gmsh` (gmsh API, `bw.mesh` read,
      orientation, orient, flip, mesh_report, distance_ratio).
- [x] pygmsh replaced by the gmsh API (`bwtutorials.meshes.penny_mesh`,
      conforming disks; errors unchanged to 3 digits); pygmsh removed from
      the environment.
- [x] `uniaxial_pull_2d` redone with `ElasticSystem` (rollers; first order
      in u and interior stress; tractions only with the rigid modes); back
      in the book.
- [x] `tests/`: `test_solutions.py` (12 checks of the closed forms) and
      `test_notebooks.py` (executes every notebook of the TOC); all 42 pass
      (2.5 min).
- [x] `penny_shaped_crack_threading_timing`: construction and mat-vec timed
      for 1 to 14 threads (construction speed-up about 4-5, mat-vec about 2,
      memory-bandwidth bound).
- [x] `bematrix_toolbox`: save / load shown on the 200-element Griffith
      operator (630 kB file) instead of two ~200 MB penny-crack operators;
      a feature little used, for large operators and reproducibility.
- [x] Mesh helpers defined inline in the solvers and crack-tip notebooks:
      kept (decision), they show another way to build a mesh than gmsh.

#### Found in step B, for BigWham
- `install.md`: 2.0 is only on `dev` of `GeoEnergyLab-EPFL/BigWham_dev`
  (private); the public `GeoEnergyLab-EPFL/BigWham` is 1.0. The page says
  "access on request" and that 2.0 will be released (date open): update the
  page at the release.
- Input checks missing: a zero-length `2DS0` segment is accepted (NaN rows);
  `3DR0` accepts a non-rectangular quadrilateral (the release notes say
  elements of non-positive area are rejected; `bw.mesh.read` checks
  rectangles).
- `bw.mesh.orientation` returns `consistent=False` for every open component
  (a crack), contrary to its docstring.
- `ElasticSystem`: the number of free rigid modes is only readable through
  the private `system._cons.m` (also used by benchmark F6).
- A point on an element gives NaN only when it lies exactly in the element's
  plane (z' == 0): on a tilted element round-off gives a finite one-sided
  value (documented rule, `kernel_conventions.md` §9.4).

#### Found in step C, for BigWham
- Triangle tip correction and mesh grading: on meshes strongly graded towards
  the front (gmsh Threshold field, a/50 on the front to a/7 at 0.5a), K_I is
  9-10 % too large (penny-shaped crack, `3DT0-H` and `HS-3DT0-H`, and the
  half-penny); near-uniform meshes give 1.00-1.02. The calibration
  (gamma_edge, gamma_vertex) assumes neighbours of similar size: worth a
  sentence in the `bigwham4py.fracture` docstring.

## Step C: new examples

Status: TBD to do, TBF exists elsewhere and to be finished, (B…) a BigWham
benchmark (`BigWham_dev/benchmarks/`) to start from.

### infinite-medium/2d
- Star cracks under remote isotropic tension, SIF [TBD, translate Mathematica scripts]
- Crack under a linear tensile stress gradient (Weertman pulse) [TBD]
- Dugdale crack, unstructured mesh, S0 vs S1 [TBD]

### infinite-medium/3d
- Penny-shaped crack, mode II/III, with convergence [TBD] (C2)
- Elliptical crack under remote tension [TBD] (C3)
- Penny-shaped crack T6 vs T0 [TBD]; under torsion, T6 vs T0 [TBD]
- Dugdale-Barenblatt penny-shaped crack [TBD]
- Bowl-shaped crack under remote tension [TBF]
- 3D star cracks, long in one direction, against 2D [TBD]

### half-space
- Okada: displacements and strains at the surface due to a rectangular
  dislocation [TBD] (moved from the BigWham benchmarks, H1)
- Penny-shaped crack parallel to the free surface, depth study [TBD]
- Spherical cavity in a half space against Mogi [TBD] (F5)
- Half-penny-shaped surface crack normal to the free surface, uniform
  tension, `HS-3DT0-H`, K_I along the front against Tada et al. §28.1
  [done: `half-space/half_penny_surface_crack.md`, 2026-12-15].
  K_I / K_Tada 0.96-1.04, median within ~1 % (h = a/10 to a/28). Contours
  of u1, u2, u3 on the free surface; stresses in the plane x1 = 0, zero
  traction on x3 = 0 and on the crack faces. nu is not reported by Tada: nu = 0.3
  adopted, as Frangi et al. (2002, §4.2). References added to
  `references.bib`.

### bounded-bodies/2d
- Circular cavity in an unbounded medium, anisotropic far field and internal
  pressure (Kirsch) [TBF, abhijeet] (B3)
- Rectangle under tension [TBF]
- Hollow cylinder with internal pressure (Lamé) [TBD]
- Kelvin solution on a disk, every type of boundary data [TBD] (B1)
- A geometry with mixed conditions against FEM [TBD]

### bounded-bodies/3d
- Spherical cavity in an unbounded medium [TBD] (F2)
- Block under uniaxial tension with rollers (quarter model) [TBF] (F6)
- Kelvin solution on a sphere [TBD] (F1)

### bounded-bodies-cracks/2d
- Crack in a square with Westergaard data [TBD] (B5)
- Crack from a pressurised hole in an unbounded medium [TBF, abhijeet]
- Centre-crack specimen under uniaxial tension (Tada, part II 2.1) [TBD]
- Double edge notch specimen (Tada, part II 2.6) [TBD]
- Three-point bending [TBD]

### bounded-bodies-cracks/3d
- Penny-shaped crack under internal pressure in a finite cube [TBD] (X1)
- Penny-shaped crack intersecting a borehole [TBD]
- Saw-cut cylindrical sample [TBD]
- Semi-circular surface crack in a plate of finite size under tension,
  nu = 0.3, against Raju & Newman (1979) and Frangi et al. (2002, §4.2:
  H/a = b/a = 5, a/t = 0.4) [TBD]; finite-body counterpart of the half-penny
  crack of `half-space/`

## Open questions

- Jupyter Book 1 or 2. The repository uses Jupyter Book 1 (`_toc.yml`,
  Sphinx). Jupyter Book 2 is a different tool (built on MyST-MD, configured by
  `myst.yml`); both read MyST Markdown notebooks, so the move can be made
  later. Until then `jupyter-book` is pinned below 2.
- How the book's environment gets `bigwham4py` once 2.0 is released: a git
  tag of BigWham, or a wheel.
- `examples/Examples.md`: delete once this plan is agreed.
