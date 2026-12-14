# CLAUDE.md: Bigwham-Tutorials

A Jupyter Book of worked examples of `bigwham4py`, the Python package of
BigWham (boundary element method for quasi-static elasticity and fracture,
hierarchical matrices). The plan, the decisions and the status of each example
are in `PLAN.md`: read it first and keep it up to date.

## The library

- Source: `~/Codes/BigWham_dev`, branch `dev` (version 2.0.0, not yet
  released). Before using an API, check it there: `README.md`, `Status.md`
  (release notes at the end), `docs/kernel_conventions.md`, the docstrings
  (`interfaces/python/bigwham4py/`), and `benchmarks/` for solved problems.
- Sign convention (2.0): DD = u⁺ − u⁻, the normal pointing from the − face to
  the + face; an opening crack has a positive normal DD. `H·DD` is the
  traction σ·n (tension positive): a crack with face pressure p and shear τ is
  solved with `H·DD = −(τ, p)`. Examples written for 1.x have the opposite sign.
- Use the 2.0 layers: `bw.solve(H, b, M="ilu" | "block-jacobi" | "jacobi")`
  (not the deprecated `H_ILU_prec` / `H_jacobi_prec`), `ElasticSystem` for
  bodies with a boundary, `bw.fracture` (`with_tip_correction`,
  `stress_intensity_factors`), `bw.mesh` for gmsh meshes,
  `BEMatrix.save` / `load`. Kernel names: `bw.list_kernels()`.

## Decisions (details in PLAN.md)

- Notebooks are MyST Markdown files (`.md`), paired with a local `.ipynb` by
  jupytext. Only the `.md` is committed; no outputs in git.
- Folders by problem type, then dimension: `getting-started/`,
  `infinite-medium/{2d,3d,axisymmetric}/`, `half-space/`,
  `bounded-bodies/{2d,3d}/`, `bounded-bodies-cracks/{2d,3d}/`,
  `performance/`; helpers and analytical solutions in `src/bwtutorials/`.
- Unpublished examples live in `drafts/` (ignored by git). The GitHub
  repository is public: never commit or push a draft or anything outside the
  book unless asked. Moving an example out of `drafts/` is the user's call.
- The book is built locally on the Mac, with Jupyter Book 1
  (`jupyter-book<2`).

Status: the notebooks are converted (A2) and ported to 2.0 (A3); the book
build (A4) is next. Findings of A3 still to decide are listed in PLAN.md.
The outputs of BigWham 1.x are no longer in the local `.ipynb` files (the
notebooks were re-run); they are in the git history before commit 8362096.

## Writing an example

- Each example compares with a reference (closed form, published result or a
  converged solution) and states the error; a mesh-convergence study when it
  is cheap.
- Keep the execution time short (the book runs every changed notebook); put
  long studies in `performance/` or behind a parameter.
- No absolute paths, no `os.getcwd()` / `sys.path` tricks: import helpers and
  solutions from `bwtutorials`.
- Cite with `{cite}` and `references.bib`; equations in LaTeX.

## Notebook workflow

- New notebook: create the `.md` (or an `.ipynb`), then pair it:
  `jupytext --set-formats ipynb,md:myst path/to/nb.ipynb` (or `nb.md`).
- Either file can be edited; edit one of the two at a time. JupyterLab with
  jupytext saves both. The VS Code notebook editor saves only the `.ipynb`:
  the pre-commit hook brings the `.md` up to date (or run
  `jupytext --sync path/to/nb.md`).
- When Claude edits a notebook, it edits the `.md` and then runs
  `jupytext --sync` so that the local `.ipynb` follows.

## Commit workflow

- Hook: `.githooks/pre-commit`, enabled once per clone with
  `git config core.hooksPath .githooks`. Before each commit it runs
  `jupytext --sync` on every paired notebook (jupytext from `.venv/bin`, else
  the PATH). If that changes a `.md`, the commit stops: review (`git diff`),
  `git add` the `.md` and commit again. It warns about an `.ipynb` that is not
  paired. It skips `drafts/`, `_build/`, `.venv/`.
- Do not bypass it with `--no-verify`.
- Commit and push only when the user asks.

## Building and publishing the book

Environment: `uv sync` at the root creates `.venv/` (Python 3.12) with
`bigwham4py` built from `~/Codes/BigWham_dev` (path source in
`pyproject.toml`) and the book tools. After a change in BigWham:
`uv sync --reinstall-package bigwham4py`. Run everything through `uv run`
(or `.venv/bin/...`); the system Python has none of these packages.
Interactive editing: `uv run jupyter lab` (saves both files of a pair).
Before running notebooks, check whether `~/Codes/BigWham_dev` changed since the
last build (`git -C ~/Codes/BigWham_dev log -1`, `git status`); if so, rebuild
first and tell the user. The same steps are in README.md, "Working locally".

```bash
uv run jupyter-book build .              # executes changed notebooks (cache), writes _build/html
open _build/html/index.html              # check locally
uv run jupyter-book build . --all        # full rebuild (after a bigwham4py change)
```

- Tests: `uv run pytest -m "not notebooks"` (closed-form solutions, under a
  second), `uv run pytest` (also executes every notebook of the TOC, about
  2.5 min): run them before committing a change to a notebook or to
  `src/bwtutorials`.
- A build must finish without warnings or failed cells; a failing notebook is
  fixed, not left out silently.
- Publishing to GitHub Pages (`gh-pages` branch, public):
  `uv run ghp-import -n -p -f _build/html`. Only when the user asks.
