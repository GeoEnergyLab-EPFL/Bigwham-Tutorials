"""Execute every notebook of the book (the MyST Markdown files listed in _toc.yml):
catches API changes of bigwham4py and errors in the tutorials.

Run with `uv run pytest -m notebooks` (about two minutes); the quick checks of the
analytical solutions run with `uv run pytest -m "not notebooks"`."""
from pathlib import Path
import warnings

import jupytext
import pytest
import yaml
from nbclient import NotebookClient

ROOT = Path(__file__).resolve().parents[1]


def toc_notebooks():
    toc = yaml.safe_load((ROOT / "_toc.yml").read_text())
    files = [ch["file"] for part in toc.get("parts", []) for ch in part.get("chapters", [])]
    notebooks = []
    for f in files:
        path = ROOT / f
        if path.suffix == ".md" and "jupytext:" in path.read_text()[:500]:
            notebooks.append(path)
    return notebooks


@pytest.mark.notebooks
@pytest.mark.parametrize("path", toc_notebooks(), ids=lambda p: str(p.relative_to(ROOT)))
def test_notebook_runs(path):
    nb = jupytext.read(path)
    client = NotebookClient(nb, timeout=600, kernel_name="python3",
                            resources={"metadata": {"path": str(path.parent)}})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")   # kernel transport warnings of jupyter_client
        client.execute()                  # raises CellExecutionError on the first failing cell
    deprecations = [o.get("text", "") for c in nb.cells if c.cell_type == "code"
                    for o in c.get("outputs", []) if o.get("name") == "stderr"
                    and "DeprecationWarning" in o.get("text", "") and "bigwham4py" in o.get("text", "")]
    assert not deprecations, deprecations
