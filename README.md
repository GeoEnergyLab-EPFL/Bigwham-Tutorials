# BigWham Tutorials
### Brice Lecampion
#### 
[![DOI](https://zenodo.org/badge/758603082.svg)](https://doi.org/10.5281/zenodo.14906710)

```
{{today}}
```

The online book is available at: [BigWham-Tutorials](https://geoenergylab-epfl.github.io/Bigwham-Tutorials/)


The goal of this repository is to provide jupyter notebooks with examples of use of BigWham - a collocation boundary element library element for fracture problems using a hierarchical matrix representation.
The plan of the tutorials and the list of examples (done and to do) are in [PLAN.md](PLAN.md).


- examples/2d/ contains 2D quasi-static examples
- examples/3d/ contains 3D quasi-static examples
- solutions/ contains analytical solution of crack problems in 2D and 3D.

## Working locally

Requirements: [uv](https://docs.astral.sh/uv/) and a checkout of BigWham
(branch `dev`) next to this repository, at `../BigWham_dev`, with its build
requirements (macOS: Xcode command-line tools, `brew install libomp`).

```bash
uv sync                                   # once: creates .venv/ and builds bigwham4py from ../BigWham_dev
git config core.hooksPath .githooks       # once per clone: jupytext pre-commit hook
```

**After every change in BigWham** (new commits pulled, branch switched, local
edits), rebuild the package in this environment:

```bash
uv sync --reinstall-package bigwham4py
uv run python -c "import bigwham4py, importlib.metadata as m; print(m.version('bigwham4py'))"
```

then rebuild the whole book, so every notebook runs with the new library:

```bash
uv run jupyter-book build . --all
```

Other commands:

```bash
uv run jupyter lab                        # edit notebooks (saves both the .md and the .ipynb)
uv run jupyter-book build .               # build the book (re-runs only the changed notebooks)
open _build/html/index.html               # look at it
uv run ghp-import -n -p -f _build/html    # publish to GitHub Pages
```

Notebooks are MyST Markdown files (`.md`) paired with a local `.ipynb` by
jupytext; only the `.md` is committed (from step A2 of PLAN.md on). Details of the workflow: [CLAUDE.md](CLAUDE.md).


