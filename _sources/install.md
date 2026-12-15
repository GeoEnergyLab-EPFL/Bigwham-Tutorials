# Installing bigwham4py and running the tutorials

`bigwham4py`, the Python package of BigWham, is compiled from source when it is installed (there is no wheel and no PyPI package). This page summarises the installation and explains how to run the tutorials locally. The reference for the installation is `docs/python_install.md` of the BigWham repository (Intel MKL, CMake options, faster rebuilds, the plain CMake build).

```{important}
These tutorials need `bigwham4py` **2.0.0**, which is not released yet. Until it is, version 2.0 is on the `dev` branch of BigWham's development repository (`GeoEnergyLab-EPFL/BigWham_dev`, access on request); these instructions will be updated at the release. The `main` branch of the public repository [GeoEnergyLab-EPFL/BigWham](https://github.com/GeoEnergyLab-EPFL/BigWham) is still version 1.0, with the opposite sign of the displacement discontinuity ([Conventions](conventions.md)): the notebooks do not run with it.
```

## Requirements

| Platform | Compiler and libraries | Commands |
|---|---|---|
| macOS (Apple silicon or Intel) | Xcode command-line tools (Apple clang), Homebrew's `libomp`; BLAS/LAPACK from Apple Accelerate | `xcode-select --install` (once), `brew install libomp` |
| Linux (Debian / Ubuntu) | C++17 compiler, OpenBLAS with LAPACKE, zlib | `sudo apt-get install build-essential libopenblas-dev liblapacke-dev zlib1g-dev` |

CMake (≥ 3.20), Ninja, scikit-build-core and pybind11 are fetched by pip into the build environment when the system has none recent enough. On macOS, `libomp` is looked for under `/opt/homebrew` (Apple silicon) or `/usr/local` (Intel); elsewhere, pass its location (`docs/python_install.md`). Linux with Intel MKL: same document.

## Installing bigwham4py

From a clone of BigWham (branch `dev` until the release), in a virtual or conda environment (Python ≥ 3.9):

```bash
python -m venv ~/venvs/bigwham
source ~/venvs/bigwham/bin/activate
cd BigWham_dev                      # the clone, on branch dev
pip install ".[plot,mesh]"          # extras: matplotlib (plotPattern), meshio (bigwham4py.mesh.read)
python -c "import importlib.metadata as m; print(m.version('bigwham4py'))"   # 2.0.0
```

numpy and scipy are installed as dependencies; the extras `plot` and `mesh` are optional for `bigwham4py` but used by the tutorials. The installed package does not depend on the source tree. With [uv](https://docs.astral.sh/uv/), `uv pip install ".[plot,mesh]"` does the same.

The module is compiled with `-march=native`: install it on the machine (or the type of cluster node) where it runs. A package built on one machine may fail with an illegal instruction on a machine with an older processor.

## Running the tutorials locally

The notebooks are MyST Markdown files (`.md`) in the repository [Bigwham-Tutorials](https://github.com/GeoEnergyLab-EPFL/Bigwham-Tutorials); they import small helpers and analytical solutions from the package `bwtutorials` of the repository (`src/bwtutorials/`). Two ways to set up the environment:

| | uv environment of the repository | an existing environment with pip |
|---|---|---|
| Setup | `uv sync` builds `bigwham4py` from `../BigWham_dev` and installs the book tools, at the versions of `uv.lock` | install `bigwham4py` as above, then `pip install -e .` in the tutorials (adds `bwtutorials`, Jupyter Book, jupytext, gmsh, ...) |
| For | editing the notebooks, building the book | running the notebooks in an environment one already uses |
| Limits | needs the BigWham clone at `../BigWham_dev` (path in `pyproject.toml`) | versions not locked; `bigwham4py` must be installed first (pip does not find it on PyPI) |

### With uv

Clone the two repositories side by side, BigWham at `BigWham_dev` on branch `dev`, then, in `Bigwham-Tutorials`:

```bash
uv sync                                   # once: creates .venv/ (Python 3.12) and builds bigwham4py
git config core.hooksPath .githooks       # once per clone, to commit: jupytext pre-commit hook
uv run jupyter lab                        # open and run the notebooks
```

After every change in BigWham (pull, branch switch, local edit), rebuild the package, check its version, and rebuild the whole book so that every notebook runs with the new library:

```bash
uv sync --reinstall-package bigwham4py
uv run python -c "import bigwham4py, importlib.metadata as m; print(m.version('bigwham4py'))"
uv run jupyter-book build . --all
```

### Notebooks: MyST Markdown paired with .ipynb

Only the `.md` files are in git. Each one is paired by [jupytext](https://jupytext.readthedocs.io) with a local `.ipynb` (ignored by git) that keeps the outputs. In JupyterLab (`uv run jupyter lab`), open a `.md` as a notebook (right click, *Open With*, *Jupytext Notebook*); saving it writes both files. A new notebook is paired with `uv run jupytext --set-formats ipynb,md:myst path/to/nb.md`; an editor that saves only the `.ipynb` (e.g. the VS Code notebook editor) is followed by `uv run jupytext --sync path/to/nb.md`, which the pre-commit hook also runs. Details: `CLAUDE.md` of the repository.

### Building the book

The book is built with Jupyter Book 1 (`jupyter-book<2`), which executes the notebooks listed in `_toc.yml`:

```bash
uv run jupyter-book build .               # re-runs only the notebooks whose code changed (cache)
open _build/html/index.html               # macOS; xdg-open on Linux
uv run jupyter-book build . --all         # full rebuild, e.g. after a change of bigwham4py
```

A build is expected to finish without warnings or failed cells. Publishing to GitHub Pages (`uv run ghp-import -n -p -f _build/html`) is for the maintainers.
