# CRI-AVT-Solar-Cells

Compute the **average visible transmittance (AVT)**, the **colour rendering index
(CRI)** and the **colour** of a semi-transparent solar cell from a single UV-visible
spectrum.

The cell is treated as a filter in front of the sun: the light source is
*AM1.5G sunlight transmitted through the cell*. The script reports how much
visible light gets through (AVT), how faithfully that light renders colours
(CRI), what tint it has, and what the cell itself looks like.

Calculations rely on [colour-science](https://www.colour-science.org).

## Installation

Python 3.9 or newer.

```bash
pip install -r requirements.txt
```

## Usage

```bash
python cri_avt.py my_spectrum.csv
```

Results are written to a folder `<sample>_results` next to the input file and a
summary is printed in the terminal. Try it on the example:

```bash
python cri_avt.py example/example_spectrum.csv
```

### Options

| Option | Meaning | Default |
|---|---|---|
| `--input-type` | `absorbance`, `transmittance` (0-1) or `transmittance-percent` (0-100) | `absorbance` |
| `--name` | Sample name used in titles and file names | read from the file, else the file name |
| `--outdir` | Output folder | `<sample>_results` next to the input |
| `--avt-range MIN MAX` | AVT integration range in nm | `400 750` |
| `--avt-weighting` | Weight AM1.5G as `irradiance` or `photon` flux | `irradiance` |
| `--no-plots` | Only write the text and CSV results | off |

`python cri_avt.py --help` lists them all.

## Input file

Any text or CSV file with **two numeric columns: wavelength (nm), then absorbance
or transmittance**.

* Rows can be in increasing or decreasing wavelength order.
* Header lines, notes and footers are ignored (any line that does not start
  with two numbers).
* Separators: comma, semicolon, tab or spaces. With semicolons or tabs, a comma
  inside a number is read as a decimal comma (French Excel exports).
* If the first line holds a single piece of text, it is used as the sample
  name (this is what our UV-vis spectrometer exports, e.g. `Example-sample,,`).
* For reliable colour results, measure at least 380-780 nm. The AVT range
  (400-750 nm by default) must be covered.

## Outputs

All files start with the sample name.

| File | Contents |
|---|---|
| `_summary.txt` | Human-readable report of every result |
| `_summary.csv` | The same results on one line, so several samples can be pasted into one table |
| `_spectra.csv` | 1 nm grid over the measured range: absorbance, normalised absorbance, transmittance, AM1.5G irradiance, transmitted irradiance |
| `_absorbance.png` | Absorbance spectrum |
| `_transmittance.png` | Transmittance spectrum |
| `_transmitted_sunlight.png` | Sunlight after the cell, with bare AM1.5G for comparison |
| `_CRI.png` | Ra and R1-R14, for the cell and for bare AM1.5G |
| `_chromaticity.png` | CIE 1931 diagram, full and zoomed, with the Planckian locus |
| `_colour_swatches.png` | Tint of bare sunlight, tint of sunlight through the cell, and the cell itself seen against daylight |

## Method

**Transmittance.** From absorbance A: T = 10^(-A). The spectrum is linearly
interpolated to a 1 nm grid. Outside the measured range, the first and last
measured values are held constant.

**AVT.**

    AVT = Σ T(λ) · V(λ) · S(λ)  /  Σ V(λ) · S(λ)      (1 nm steps)

V(λ) is the CIE 1924 photopic luminous efficiency and S(λ) the ASTM G173-03
AM1.5G spectrum (spectral irradiance by default; photon flux, ∝ irradiance × λ,
with `--avt-weighting photon`). Both conventions appear in the literature. Say
which one you use when comparing with other work. For typical cells, the
choice of range (400-750 vs 380-780 nm) changes AVT by less than 0.001.

**CRI.** CIE 13.3 general index Ra and special indices R1-R14 of the light source
AM1.5G × T, computed with `colour.colour_rendering_index`. As in the standard,
the reference is a black body below 5000 K and a CIE daylight above.

Bare AM1.5G does **not** score 100: its absorption lines make it differ from
the ideal reference at the same colour temperature (Ra ≈ 98.7). The script
reports both values so the effect of the cell is clear.

**Colour of the transmitted sunlight.** CIE 1931 xy of AM1.5G × T, correlated
colour temperature and Duv (Ohno 2013). The swatch shows the tint at full
brightness. The absolute XYZ of a light depends on its units, so only
chromaticity is reported.

**Colour of the cell.** The cell seen against a daylight backdrop: XYZ of T under
CIE D65 (white = 1), giving xy, CIELAB (D65 white) and the sRGB swatch. Its Y
value is the luminous transmittance under D65.

Data: AM1.5G from ASTM G173-03
([NREL](https://www.nrel.gov/grid/solar-resource/spectra-am1.5.html)), stored
in `data/`. Photopic curve and colour-matching functions from colour-science.

## Tests

```bash
pip install pytest
python -m pytest tests
```

The tests check that the example spectrum gives the same results as the
original thesis version of the script (AVT within 1e-5, CRI within 0.02),
and that the same spectrum written in other file layouts gives identical
results.

## Changes from version 1 (thesis version)

The original script is kept unchanged in `legacy/CRI-AVT-analysis.py` for
reference. It was written for one specific spectrometer file format; use the
new `cri_avt.py` for anything else.

Version 1 values for AVT and CRI remain valid; differences are below 0.002 CRI
points and 1e-6 in AVT on the example.

* Fixed: sRGB values were computed from XYZ on a 0-100 scale instead of 0-1,
  which made the colour swatch white. The two meanings of "colour" (the light
  vs. the cell) are now separate outputs.
* Fixed: files in increasing wavelength order, without header, or with more
  than two header lines were read incorrectly or crashed.
* Fixed: the first data row of the file was dropped.
* New: bare AM1.5G CRI baseline, R1-R14 table, CCT/Duv, CIELAB of the cell,
  one-line CSV summary, command-line options, tests.
* AM1.5G now covers 280-4000 nm (ASTM G173-03) instead of 400-800 nm, so colour
  calculations no longer extrapolate the solar spectrum.

## Licence

MIT licence, see [LICENSE](LICENSE): anyone may use, modify and redistribute
the code, provided the copyright notice is kept. Copyright CEA, author
Samuel Fauvel.

The AM1.5G reference spectrum in `data/` is the ASTM G173-03 data published by
NREL and is not covered by this licence.
