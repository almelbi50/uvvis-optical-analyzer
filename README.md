# UV-Vis Optical Analyzer

[![CI](https://github.com/almelbi50/uvvis-optical-analyzer/actions/workflows/ci.yml/badge.svg)](https://github.com/almelbi50/uvvis-optical-analyzer/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

<div dir="rtl">

**محلل الأطياف البصرية UV-Vis** يستخرج فجوة الطاقة البصرية بطريقة تاوك، وطاقة أورباخ، والثوابت البصرية للأغشية الرقيقة من
طيف النفاذية والانعكاسية، مع الخطأ المعياري لكل قيمة. ويستبعد النقاط التي تشبّع عندها الكاشف وينبّه إليها. ويكتب تقرير PDF
بالعربية أو الإنجليزية. التفاصيل بالإنجليزية أدناه.

</div>

Extracts the optical band gap and related quantities of thin films from UV-Vis transmittance, with reflectance if you have it.

- **Reader:** `.txt .csv .dat` with any common separator; percent, fraction or absorbance; nm, µm or cm⁻¹.
- **Detector saturation** is found and left out before any fit, and the report warns when it reaches the absorption edge.
- **Absorption** corrected for reflection when R is measured, with an optional zero in the transparent region.
- **Tauc band gap** (direct, indirect, and the forbidden cases) with an automatic or manual fit window and an uncertainty.
- **Urbach energy** from the tail just below the edge, with checks that the window really is an exponential tail.
- **n, k, ε₁, ε₂, σ** when R and the film thickness are given. n uses a film-on-substrate model by default.
- **Output:** CSV, Excel, figures, and an A4 PDF report in English or Arabic.

## Installation

```bash
pip install .            # from a clone of this repository, Python 3.10 or later
```

## Usage

```bash
uvvis-optical-analyzer film.csv --thickness 300 --transition direct --substrate quartz --pdf report.pdf
uvvis-optical-analyzer film.txt --transition indirect --tauc-window 3.4 3.8 --lang ar --pdf report_ar.pdf
```

```python
import uvvis_optical as uv

s = uv.read_spectrum("film.csv", open("film.csv", "rb").read())
res = uv.analyze(s, transition="direct", thickness_nm=300)
print(res["tauc"]["Eg"], "eV;", res["urbach"]["Eu"] * 1000, "meV")
print(res["warnings"])
```

`uvvis-optical-analyzer-gui` opens the desktop interface (Arabic; made for Windows), and
`notebook/UVVis_Optical_Analyzer.ipynb` runs in Google Colab. All three use the same `core.py`.

## Limits

- α, k and σ need the thickness of the film itself, not of film plus substrate.
- A band gap read from a saturated edge is approximate. The report flags it; a thinner film solves it.
- n from a single reflectance spectrum is an estimate for the transparent region only.

## Tests and validation

```bash
pip install ".[test]"
pytest
```

The four spectra in `tests/data` are computed (incoherent film-on-substrate model with a known gap and Urbach tail,
generator `tests/make_samples.py`, answer key `truth.json`). The tests require Eg within 0.03 eV (0.2 eV and a warning for
the deliberately saturated sample) and the Urbach energy within 15 %, and run the reports, command line and notebook.
No measured spectra are included.

## How this software was written (AI disclosure)

All source code in this repository, in every version, was written by generative AI, not by hand. The current version
was written with Claude models (Anthropic) through Claude Code, which also wrote the tests and the documentation. The
maintainer of [phy-lab.com](https://phy-lab.com) directed the work, set the method of analysis, supplied the
scientific references and reviewed the results. The checks listed above are there so that you can verify the tool
yourself; please report anything that looks wrong.

## Contributing and support

Please open an issue for questions and problems, in English or Arabic. See [CONTRIBUTING.md](CONTRIBUTING.md).

## Citation

See [CITATION.cff](CITATION.cff) (GitHub shows a "Cite this repository" button).

## Licence

Code and synthetic samples: [MIT](LICENSE). The phy-lab.com name and logo in `src/uvvis_optical/assets` identify the project and
are not licensed for use as a mark by others. The Tosh A typeface used in the reports on phy-lab.com is not distributed
here; without it the report uses DejaVu Sans and omits the logo.
