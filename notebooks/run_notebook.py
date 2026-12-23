#!/usr/bin/env python3
"""Execute notebooks/quickstart.ipynb and store it with its outputs.

    pip install nbclient ipykernel
    python3 notebooks/run_notebook.py            write the outputs into the notebook
    python3 notebooks/run_notebook.py --check    only make sure that every cell runs
"""

import shutil
import sys
from pathlib import Path

import nbformat
from nbclient import NotebookClient

path = Path(__file__).with_name("quickstart.ipynb")
nb = nbformat.read(path, as_version=4)
NotebookClient(nb, timeout=300, kernel_name="python3", resources={"metadata": {"path": str(path.parent)}}).execute()
for d in path.parent.glob("vectors_*"):
    shutil.rmtree(d)
if "--check" not in sys.argv:
    for c in nb.cells:
        c.get("metadata", {}).pop("execution", None)          # no time stamps, stable diffs
    nbformat.write(nb, path)
print("PASS", sum(c.cell_type == "code" for c in nb.cells), "code cells")
