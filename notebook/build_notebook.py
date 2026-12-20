"""Build the Colab notebook: one introduction cell + src/uvvis_optical/core.py verbatim.

    python notebook/build_notebook.py
"""
import json
import os

here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "..", "src", "uvvis_optical", "core.py"), encoding="utf-8") as fh:
    code = fh.read()
with open(os.path.join(here, "intro.md"), encoding="utf-8") as fh:
    intro = fh.read().rstrip("\n")
nb = {"nbformat": 4, "nbformat_minor": 5,
      "metadata": {"colab": {"name": "UVVis_Optical_Analyzer.ipynb", "provenance": []},
                   "kernelspec": {"name": "python3", "display_name": "Python 3"},
                   "language_info": {"name": "python"}},
      "cells": [{"cell_type": "markdown", "metadata": {}, "source": intro.splitlines(True), "id": "intro"},
                {"cell_type": "code", "metadata": {}, "execution_count": None, "outputs": [],
                 "source": ["#@title UV-Vis Optical Analyzer\n"] + code.splitlines(True), "id": "tool"}]}
out = os.path.join(here, "UVVis_Optical_Analyzer.ipynb")
with open(out, "w", encoding="utf-8", newline="\n") as fh:
    json.dump(nb, fh, ensure_ascii=False, indent=1)
    fh.write("\n")
print(out)
