import json
import os
import sys

import matplotlib
import pytest

matplotlib.use("Agg")
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(HERE, "data")
SRC = os.path.join(ROOT, "src")
sys.path.insert(0, SRC)          # run the tests without installing the package


def raw(name):
    with open(os.path.join(DATA, name), "rb") as fh:
        return fh.read()


def truth():
    with open(os.path.join(DATA, "truth.json"), encoding="utf-8") as fh:
        return json.load(fh)


def pdf_text(path):
    """Text and links of a PDF."""
    pymupdf = pytest.importorskip("pymupdf")
    with pymupdf.open(str(path)) as doc:
        return "".join(p.get_text() for p in doc), [k.get("uri") for p in doc for k in p.get_links()]


def has_arabic(text):
    return any("\u0600" <= c <= "\u06ff" or "\ufb50" <= c <= "\ufefc" for c in text)


def cli(module, args, cwd):
    import subprocess
    env = dict(os.environ, PYTHONPATH=SRC, PYTHONIOENCODING="utf-8", MPLBACKEND="Agg")
    out = subprocess.run([sys.executable, "-m", module, *map(str, args)], cwd=cwd, env=env, capture_output=True,
                         text=True, encoding="utf-8", timeout=600)
    assert out.returncode == 0, out.stdout[-2000:] + out.stderr[-2000:]
    return out.stdout


class _Widget:
    made = []

    def __init__(self, *a, **k):
        self.value, self.description = k.get("value"), k.get("description")
        if self.value is None and k.get("options"):
            o = k["options"][0]
            self.value = o[1] if isinstance(o, tuple) else o
        _Widget.made.append(self)

    def observe(self, *a, **k): pass
    def on_click(self, f): self.click = lambda: f(None)
    def __enter__(self): return self
    def __exit__(self, *a): return False


@pytest.fixture
def colab(monkeypatch, tmp_path):
    """Runs the notebook as Colab does, with upload, download and widgets replaced by stubs."""
    import types

    def start(notebook, files):
        _Widget.made = []
        downloads = []
        mods = {n: types.ModuleType(n) for n in ("google", "google.colab", "ipywidgets", "IPython", "IPython.display")}
        mods["google.colab"].files = types.SimpleNamespace(upload=lambda: {f: raw(f) for f in files},
                                                           download=downloads.append)
        mods["google"].colab = mods["google.colab"]
        for n in ("Dropdown", "Checkbox", "FloatText", "IntText", "FloatSlider", "FloatRangeSlider", "Text", "HTML",
                  "Output", "VBox", "HBox", "Button"):
            setattr(mods["ipywidgets"], n, type(n, (_Widget,), {}))
        mods["IPython"].get_ipython = lambda: None
        mods["IPython"].version_info = (9, 0, 0)
        mods["IPython"].display = mods["IPython.display"]
        mods["IPython.display"].display = mods["IPython.display"].clear_output = lambda *a, **k: None
        for n, m in mods.items():
            monkeypatch.setitem(sys.modules, n, m)
        monkeypatch.chdir(tmp_path)
        with open(os.path.join(ROOT, "notebook", notebook), encoding="utf-8") as fh:
            nb = json.load(fh)
        ns = {"__name__": "__main__"}
        for c in nb["cells"]:
            if c["cell_type"] == "code":
                exec(compile("".join(c["source"]), "cell", "exec"), ns)
        buttons = {x.description: x.click for x in _Widget.made if type(x).__name__ == "Button"}
        return buttons, downloads, lambda kind: [x for x in _Widget.made if type(x).__name__ == kind]

    yield start
    import matplotlib.pyplot as plt
    plt.close("all")
