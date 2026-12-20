# Changelog

## 2.0.0 (2026-11-22)

- Rewrite of the original notebook: saturation masking, reflection-corrected absorption, automatic Tauc and Urbach windows
  with uncertainties and warnings, film-on-substrate refractive index, English/Arabic PDF report, CSV and Excel export,
  command line, Colab interface and Windows desktop interface.
- Fixed: the Urbach energy was fitted in the transparent region, which gave values of several eV; the optical
  conductivity carried the wrong unit; the wavelength column could be mistaken for transmittance.
- Packaged as a Python package with a pytest suite.
