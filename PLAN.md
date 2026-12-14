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

#### Found in A3, to decide
1. `finite_dislocation_2d`: 2.0 returns NaN at observation points on the
   segment (100 of 300 points on x₂ = 0; 1.x returned the 0⁻ limit). Keep the
   gap (stated in the text), or evaluate on x₂ = −ε.
2. Scripts: `griffith_crack_problem_convergence_2DS0.py` duplicates the S0
   part of the S0 vs S1 notebook (drop?); `griffith_crack_problem_S3DP0.py`
   is the only use of `S3DS0-H` (convert to a notebook with a height sweep
   against the plane-strain limit: w(0)/w_Griffith = 0.43, 0.96, 1.00 for
   H = 1, 10, ≥ 100?); `Stress_strain_around_circular_cracks.py` never calls
   BigWham (drop, move to `drafts/`, or use its analytical field as a
   reference in the 3D penny-shaped field notebook?).
3. `PtLoad_tensile_penny_shaped_crack_axi`: the convergence study does not
   converge (as in 1.x): singular point-load reference, load spread over
   r < 0.01, no collocation point there on coarse meshes. Redesign (e.g.
   against `width_finite_region`, or the error for r ≫ a_w).
4. `griffith_crack_non_uniform_mesh_S0_vs_S1`: the text describes a
   refinement by factors 2 then 4 towards the tips, the code jumps from 0.4
   to 0.05; "refinement works well with S1" holds only for the coarsest mesh.
5. `uniaxial_pull_2d`: wrong in 1.x and 2.0 alike (the boundary DD compared
   with the displacement of the body: 54 % / 136 % errors; stated in a
   warning). Redo with `ElasticSystem` (step B).
6. `triangular_dislocation_T0_fs_checks`: the Nikkhoo & Walter stresses
   copied in the notebook disagree with BigWham, Pan et al. and Mathematica
   (which agree); their displacements agree. Not identified (as in 1.x).
7. `src/bwtutorials/solutions/old_penny_shaped_crack.py` is imported by
   nothing.

#### Small defects of the 1.x notebooks, left as they were (one fix commit)
- `displacements_stresses_griffith_crack_2DS0`: the timing cell prints ~0 s
  (`zt` reset before use); the u₂ plot is labelled `$u_1$`; a leftover
  `2/Eprime; w.max()/2` cell.
- `finite_dislocation_2d`: the text says G = 15.2, the code uses G = 1.
- `Arc_crack_isotropic_tension`: legend of the slip plot inverted; typo
  "rereferencef".
- `CentralRegionLoaded_unidirectional_shear`: the text says R_w = 0.9, the
  code 0.95; NaN for 10 and 50 elements (stated).
- `width_finite_region`: NaN at r = R_w exactly (0 · K(π/2, 1)); the limit
  is finite.
- `Dugdale_crack_2DS1`: tractions at the collocation points compared with
  the reference at the nodes; opening at x = a hard-coded (0.6618431437,
  exact 0.6619068); `c` overwritten by `np.polyfit`. `Dugdale_crack_force_bc_2DS1`:
  reference evaluated at the collocation points while the 2DS1 unknowns are
  nodal (error overstated 2–3.5 times, rate unchanged). "Weertman (1996)"
  missing from `references.bib`.
- Analytical formulas evaluated outside the crack give numpy RuntimeWarnings
  (`penny_shaped_crack_tensile_R0`, `Dugdale_crack_2DS1`).
- `bigwham_hmat_computational_scaling_griffith`: construction time measured
  with `time.process_time()` (CPU time summed over the threads).
  `penny_shaped_crack_threading_timing`: does not vary the thread count.
- `\bm{}` in `Arc_crack_isotropic_tension` (from 1.x): check that MathJax
  renders it (A4).

### A4. Book
- [ ] `_toc.yml` with the new paths; every notebook listed or deliberately left out.
- [ ] `_config.yml`: `execute_notebooks: cache`, timeout for the 3D examples.
- [ ] Check that Jupyter Book 1 builds only the `.md` of each pair (the paired
      `.ipynb` has the same document name; `only_build_toc_files: true` should
      exclude it).
- [ ] Full build without warnings, then publish.

## Step B: reorganise around the bigwham4py 2.0 layers

- [ ] `conventions.md`: DD sign, local frames, components, kernel names and
      types (from `docs/kernel_conventions.md` of BigWham).
- [ ] `getting-started/`: `BEMatrix` + `bw.solve` + preconditioners;
      tip correction and `stress_intensity_factors`; fields at points
      (`compute_displacements`, `compute_stresses`, displacement gradients);
      `BEMatrix.save` / `load`; `list_kernels()`.
- [ ] `bw.mesh`: reading gmsh meshes, orientation checks (one notebook,
      reused by the bounded-body examples).
- [ ] `tests/`: pytest checks of `bwtutorials.solutions`, and a test that
      executes every notebook (catches API changes of bigwham4py).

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

## Open questions

- Jupyter Book 1 or 2. The repository uses Jupyter Book 1 (`_toc.yml`,
  Sphinx). Jupyter Book 2 is a different tool (built on MyST-MD, configured by
  `myst.yml`); both read MyST Markdown notebooks, so the move can be made
  later. Until then `jupyter-book` is pinned below 2.
- How the book's environment gets `bigwham4py` once 2.0 is released: a git
  tag of BigWham, or a wheel.
- `examples/Examples.md`: delete once this plan is agreed.
