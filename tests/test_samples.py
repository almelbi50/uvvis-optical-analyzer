"""Computed spectra with a known gap and Urbach tail."""
import pytest

import uvvis_optical as uv
from conftest import raw, truth

FILES = {"S1": "S1_direct_Eg4.30_Eu120_d300nm.csv", "S2": "S2_indirect_Eg3.20_Eu60_Tonly.txt",
         "S3": "S3_saturated_Eg4.30_Eu120_d3000nm.dat", "S4": "S4_absorbance_um_Eg2.40_Eu40.csv"}


@pytest.mark.parametrize("key", FILES)
def test_gap_and_urbach_energy(key):
    t = truth()[key]
    r = uv.analyze(uv.read_spectrum(FILES[key], raw(FILES[key])), transition=t["transition"], thickness_nm=t["d"])
    saturated = key == "S3"
    assert abs(r["tauc"]["Eg"] - t["Eg"]) <= (0.2 if saturated else 0.03)
    assert abs(r["urbach"]["Eu"] * 1000 / t["Eu"] - 1) <= 0.15
    if saturated:
        assert any("saturated" in w for w in r["warnings"])


def test_columns_and_units():
    s1 = uv.read_spectrum(FILES["S1"], raw(FILES["S1"]))
    assert s1.R is not None and 199 < s1.wl.min() < 201 and 0 < s1.T.max() <= 1
    s4 = uv.read_spectrum(FILES["S4"], raw(FILES["S4"]))          # micrometres, absorbance
    assert 199 < s4.wl.min() < 201 and 0 < s4.T.max() <= 1


def test_no_thickness_means_no_absorption_coefficient():
    r = uv.analyze(uv.read_spectrum(FILES["S1"], raw(FILES["S1"])), transition="direct")
    assert abs(r["tauc"]["Eg"] - 4.30) <= 0.03          # the gap does not need the thickness
    assert any("no film thickness" in w for w in r["warnings"])
