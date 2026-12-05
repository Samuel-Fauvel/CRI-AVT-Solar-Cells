"""Tests for cri_avt.py.  Run with:  python -m pytest tests

1. Regression: results on the example spectrum must match the values produced
   by the original (thesis) version of the script, v1, within small tolerances.
2. Robustness: the same spectrum written in other common file layouts must
   give the same results.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import cri_avt  # noqa: E402

EXAMPLE = ROOT / "example" / "example_spectrum.csv"

# Values written by the original script (v1) for the example spectrum.
V1 = {"AVT": 0.290036999754, "CRI": 88.2813925006,
      "x": 0.362469834337, "y": 0.363351865104}


@pytest.fixture(scope="module")
def reference():
    return cri_avt.analyse(EXAMPLE)


def test_matches_original_script(reference):
    r = reference
    assert r["name"] == "Example-sample"
    assert r["AVT"] == pytest.approx(V1["AVT"], abs=1e-5)
    # v1 ignored data below 400 nm and above 799 nm and used a spline; the
    # difference is ~0.002 CRI points.
    assert r["CRI"]["Ra"] == pytest.approx(V1["CRI"], abs=0.02)
    assert r["light"]["xy"][0] == pytest.approx(V1["x"], abs=1e-4)
    assert r["light"]["xy"][1] == pytest.approx(V1["y"], abs=1e-4)


def test_bare_sunlight_baseline(reference):
    # AM1.5G is not a perfect daylight reference: its CRI is below 100.
    assert 98 < reference["CRI_AM15G"]["Ra"] < 99.5


def test_colours_are_displayable(reference):
    for rgb in (reference["light"]["sRGB"], reference["cell"]["sRGB"]):
        assert np.all((rgb >= 0) & (rgb <= 1))
    # v1 bug: XYZ on a 0-100 scale gave sRGB > 1 and a white swatch.
    assert reference["cell"]["sRGB"].max() < 0.9


def _rows():
    wl, a, _ = cri_avt.read_spectrum(EXAMPLE)
    return wl, a


def _write(tmp_path, name, text):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return path


LAYOUTS = {
    # increasing order, plain header        (v1: collapsed to a single point)
    "increasing.csv": lambda wl, a: "wavelength,abs\n"
    + "".join(f"{w},{v}\n" for w, v in zip(wl, a)),
    # no header at all                      (v1: UnboundLocalError)
    "noheader.csv": lambda wl, a: "".join(f"{w},{v}\n" for w, v in zip(wl, a)),
    # several header lines                  (v1: IndexError)
    "longheader.csv": lambda wl, a: "Instrument X\nDate: 2020-01-01\nwl (nm),A\n"
    + "".join(f"{w},{v}\n" for w, v in zip(wl[::-1], a[::-1])),
    # semicolon + decimal comma (French Excel export)
    "semicolon.csv": lambda wl, a: "Longueur d'onde;Absorbance\n"
    + "".join(f"{w:.4f};{v:.8f}\n".replace(".", ",") for w, v in zip(wl, a)),
    # tab separated with a footer
    "tabs.txt": lambda wl, a: "nm\tA\n"
    + "".join(f"{w}\t{v}\n" for w, v in zip(wl, a)) + "End of data\n",
}


@pytest.mark.parametrize("filename", LAYOUTS)
def test_file_layouts(tmp_path, reference, filename):
    wl, a = _rows()
    path = _write(tmp_path, filename, LAYOUTS[filename](wl, a))
    r = cri_avt.analyse(path, name="test")
    assert r["AVT"] == pytest.approx(reference["AVT"], abs=1e-6)
    assert r["CRI"]["Ra"] == pytest.approx(reference["CRI"]["Ra"], abs=1e-3)


def test_transmittance_percent_input(tmp_path, reference):
    wl, a = _rows()
    text = "".join(f"{w},{100 * 10 ** -v}\n" for w, v in zip(wl, a))
    path = _write(tmp_path, "percent.csv", text)
    r = cri_avt.analyse(path, input_type="transmittance-percent")
    assert r["AVT"] == pytest.approx(reference["AVT"], abs=1e-6)
    with pytest.raises(ValueError, match="percentages"):
        cri_avt.analyse(path, input_type="transmittance")


def test_avt_options(reference):
    wide = cri_avt.analyse(EXAMPLE, avt_range=(380, 780))
    photon = cri_avt.analyse(EXAMPLE, avt_weighting="photon")
    assert wide["AVT"] == pytest.approx(reference["AVT"], abs=1e-3)
    assert photon["AVT"] == pytest.approx(0.2917, abs=5e-4)


def test_too_short_range(tmp_path):
    wl = np.arange(450, 700)
    path = _write(tmp_path, "short.csv", "".join(f"{w},0.3\n" for w in wl))
    with pytest.raises(ValueError, match="needs 400-750"):
        cri_avt.analyse(path)


def test_outputs_written(tmp_path, reference):
    cri_avt.write_outputs(reference, tmp_path)
    names = {p.name for p in tmp_path.iterdir()}
    for suffix in ("summary.txt", "summary.csv", "spectra.csv", "absorbance.png",
                   "transmittance.png", "transmitted_sunlight.png",
                   "chromaticity.png", "colour_swatches.png", "CRI.png"):
        assert f"Example-sample_{suffix}" in names
