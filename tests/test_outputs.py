"""Reports, command line and notebook."""
import json
import os

import uvvis_optical as uv
from conftest import DATA, ROOT, SRC, cli, has_arabic, pdf_text, raw

FILES = ["S1_direct_Eg4.30_Eu120_d300nm.csv", "S2_indirect_Eg3.20_Eu60_Tonly.txt"]


def test_reports_in_both_languages(tmp_path):
    res = [uv.analyze(uv.read_spectrum(f, raw(f)), thickness_nm=300) for f in FILES]
    for lang in ("en", "ar"):
        out = tmp_path / f"{lang}.pdf"
        uv.build_pdf_report(str(out), res, lang)
        text, links = pdf_text(out)
        assert has_arabic(text) == (lang == "ar")
        assert all(u.startswith("https://phy-lab.com") for u in links if u)


def test_command_line(tmp_path):
    cli("uvvis_optical", [os.path.join(DATA, FILES[0]), "--thickness", 300, "--csv", "r.csv", "--xlsx", "r.xlsx",
                          "--pdf", "r.pdf"], tmp_path)
    assert all((tmp_path / f).stat().st_size > 500 for f in ("r.csv", "r.xlsx", "r.pdf"))


def test_notebook(colab):
    buttons, downloads, _ = colab("UVVis_Optical_Analyzer.ipynb", FILES)
    for b in buttons.values():
        b()
    assert {os.path.splitext(d)[1] for d in downloads} == {".pdf", ".png", ".csv", ".xlsx"}


def test_notebook_holds_the_current_core():
    with open(os.path.join(ROOT, "notebook", "UVVis_Optical_Analyzer.ipynb"), encoding="utf-8") as fh:
        cell = "".join(json.load(fh)["cells"][1]["source"])
    with open(os.path.join(SRC, "uvvis_optical", "core.py"), encoding="utf-8") as fh:
        assert cell.split("\n", 1)[1] == fh.read()
