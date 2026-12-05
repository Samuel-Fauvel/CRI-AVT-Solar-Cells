"""
CRI-AVT analysis of semi-transparent solar cells
================================================

From one UV-visible spectrum (absorbance or transmittance), this script computes
how a semi-transparent solar cell looks and how it changes the light that passes
through it:

* AVT  - average visible transmittance (eye sensitivity x sunlight weighted).
* CRI  - colour rendering index of the light source "sunlight through the cell"
         (AM1.5G x transmittance), with the 14 special indices R1-R14, and the
         same values for bare AM1.5G as a baseline.
* Colour of the transmitted sunlight - CIE xy, correlated colour temperature.
* Colour of the cell itself, seen against daylight (CIE D65) - CIE xy, CIELAB.

Usage
-----
    python cri_avt.py my_spectrum.csv
    python cri_avt.py my_spectrum.csv --input-type transmittance-percent
    python cri_avt.py --help            (all options)

The input file only needs two numeric columns: wavelength (nm) and the measured
value. See README.md for details.

Author: Samuel Fauvel (CEA). MIT licence, see LICENSE.
Calculations rely on colour-science
(https://www.colour-science.org).
"""

import argparse
import re
import sys
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # write figures to files, never open windows

import colour  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

# colour-science prints many internal notices; keep our own warnings visible.
warnings.filterwarnings("ignore", category=colour.utilities.ColourWarning)

# --------------------------------------------------------------------------
# Constants and reference data
# --------------------------------------------------------------------------

__version__ = "2.0"

HERE = Path(__file__).resolve().parent
AM15G_FILE = HERE / "data" / "AM1.5G_ASTM-G173-03.csv"

# Wavelength grid used for every colour calculation: the full range of the
# CIE 1931 colour-matching functions, in 1 nm steps.
COLOUR_GRID = colour.SpectralShape(360, 830, 1)

# Default AVT integration range (nm). Kept at 400-750 nm, the range used in the
# original thesis version of this script. For this kind of spectrum, the
# choice of range changes AVT by less than 0.001 because the photopic curve
# is nearly zero at the edges.
AVT_RANGE_DEFAULT = (400, 750)

INPUT_TYPES = ("absorbance", "transmittance", "transmittance-percent")

# Plot colours (cell = blue, bare sunlight = orange).
COLOUR_CELL = "#257de0"
COLOUR_SUN = "#f47230"


def load_am15g():
    """AM1.5G solar spectrum (ASTM G173-03), in W m-2 nm-1, 280-4000 nm."""
    data = np.loadtxt(AM15G_FILE, delimiter=",", comments="#", skiprows=4)
    return colour.SpectralDistribution(data[:, 1], data[:, 0], name="AM1.5G")


def load_photopic():
    """CIE 1924 photopic luminous efficiency V(lambda), 360-830 nm."""
    return colour.colorimetry.SDS_LEFS_PHOTOPIC[
        "CIE 1924 Photopic Standard Observer"
    ].copy()


# --------------------------------------------------------------------------
# Reading the input file
# --------------------------------------------------------------------------


def _split_fields(line):
    """Split one text line into fields, guessing the separator.

    ';' or tab separated  -> a comma inside a number is a decimal comma.
    ',' separated         -> standard CSV.
    otherwise             -> spaces.
    """
    if ";" in line:
        parts, decimal_comma = line.split(";"), True
    elif "\t" in line:
        parts, decimal_comma = line.split("\t"), True
    elif "," in line:
        parts, decimal_comma = line.split(","), False
    else:
        parts, decimal_comma = line.split(), False
    parts = [p.strip().strip('"').strip("'") for p in parts]
    if decimal_comma:
        parts = [p.replace(",", ".") for p in parts]
    return [p for p in parts if p != ""]


def _two_numbers(fields):
    """Return (wavelength, value) if the first two fields are numbers, else None."""
    if len(fields) < 2:
        return None
    try:
        wavelength, value = float(fields[0]), float(fields[1])
    except ValueError:
        return None
    if not (np.isfinite(wavelength) and np.isfinite(value)):
        return None
    return wavelength, value


def read_spectrum(path):
    """Read a two-column spectrum file.

    Any line whose first two fields are numbers is data; every other line
    (headers, notes, footers) is ignored. Rows may be in any wavelength order.
    If the first non-empty line holds a single piece of text (as in our
    UV-vis exports, e.g. "Example-sample,,"), it is used as the sample name.

    Returns
    -------
    wavelengths, values : numpy arrays sorted by increasing wavelength
    name : str or None
    """
    path = Path(path)
    raw = path.read_bytes()
    for encoding in ("utf-8-sig", "latin-1"):
        try:
            text = raw.decode(encoding)
            break
        except UnicodeDecodeError:
            continue

    rows, name, seen_first_line = [], None, False
    for line in text.splitlines():
        if not line.strip():
            continue
        fields = _split_fields(line.strip())
        pair = _two_numbers(fields)
        if pair is not None:
            rows.append(pair)
        elif not seen_first_line and len(fields) == 1:
            name = fields[0]
        seen_first_line = True

    if len(rows) < 10:
        raise ValueError(
            f"{path.name}: found only {len(rows)} data rows. The file needs two "
            "numeric columns: wavelength (nm) and absorbance or transmittance."
        )

    data = np.array(rows)
    # Sort by wavelength and average any repeated wavelength.
    wavelengths, inverse = np.unique(data[:, 0], return_inverse=True)
    values = np.bincount(inverse, weights=data[:, 1]) / np.bincount(inverse)
    return wavelengths, values, name


def to_transmittance(values, input_type):
    """Convert the measured values into transmittance (0-1)."""
    if input_type == "absorbance":
        if values.max() > 10:
            warnings.warn(
                "Absorbance values above 10: is this really absorbance? "
                "Use --input-type transmittance-percent for %T data."
            )
        return 10.0 ** (-values)
    if input_type == "transmittance":
        if values.max() > 1.5:
            raise ValueError(
                "Transmittance values above 1.5: the data look like percentages. "
                "Use --input-type transmittance-percent."
            )
        return values.copy()
    if input_type == "transmittance-percent":
        return values / 100.0
    raise ValueError(f"Unknown input type {input_type!r}; choose from {INPUT_TYPES}.")


def resample(wavelengths, values, shape, name=None):
    """Put a spectrum on a regular grid (a colour.SpectralShape, 1 nm steps).

    Inside the measured range the data are linearly interpolated (with ~1 nm
    spectrometer data this is indistinguishable from a spline, and it never
    overshoots on noisy data). Outside it, the first / last measured value is
    held constant.
    """
    grid = np.asarray(shape.wavelengths, dtype=float)
    return colour.SpectralDistribution(np.interp(grid, wavelengths, values), grid,
                                       name=name)


def check_coverage(wavelengths, low, high, what):
    """Stop if the measurement does not cover [low, high] nm (1 nm tolerance)."""
    if wavelengths.min() > low + 1 or wavelengths.max() < high - 1:
        raise ValueError(
            f"The spectrum covers {wavelengths.min():.1f}-{wavelengths.max():.1f} nm, "
            f"but {what} needs {low}-{high} nm."
        )


# --------------------------------------------------------------------------
# Calculations
# --------------------------------------------------------------------------


def average_visible_transmittance(transmittance, sun, photopic, low, high,
                                  weighting="irradiance"):
    """AVT = sum(T * S * V) / sum(S * V) on a 1 nm grid from low to high nm.

    T: transmittance, V: photopic response, S: AM1.5G spectrum, either as
    spectral irradiance (weighting="irradiance", default) or as photon flux
    (weighting="photon"; photon flux is proportional to irradiance x wavelength).
    """
    shape = colour.SpectralShape(low, high, 1)
    wl = np.asarray(shape.wavelengths, dtype=float)
    T, S, V = (resample(sd.wavelengths, sd.values, shape).values
               for sd in (transmittance, sun, photopic))
    if weighting == "photon":
        S = S * wl
    elif weighting != "irradiance":
        raise ValueError("weighting must be 'irradiance' or 'photon'")
    return float(np.sum(T * S * V) / np.sum(S * V))


def light_source_colour(sd):
    """Colour of a light source: CIE 1931 xy, CCT (K) and Duv (Ohno 2013)."""
    XYZ = colour.sd_to_XYZ(sd)  # relative values; only the ratios matter here
    xy = colour.XYZ_to_xy(XYZ)
    CCT, Duv = colour.temperature.uv_to_CCT(colour.xy_to_UCS_uv(xy), method="Ohno 2013")
    return {"xy": xy, "CCT": float(CCT), "Duv": float(Duv)}


def colour_rendering(sd):
    """CRI (Ra) and the 14 special indices R1-R14 of a light source (CIE 13.3)."""
    spec = colour.colour_rendering_index(sd, additional_data=True)
    return {"Ra": float(spec.Q_a),
            "R": {i: float(tcs.Q_a) for i, tcs in spec.Q_as.items()}}


def object_colour_in_transmission(transmittance_sd):
    """Colour of the cell itself, looked at against a D65 (daylight) backdrop.

    Returns XYZ (white = 1), xy, CIELAB (D65 white) and display sRGB (0-1).
    The swatch is darker than white because the cell lets through only part
    of the light.
    """
    d65_sd = colour.SDS_ILLUMINANTS["D65"]
    d65_xy = colour.CCS_ILLUMINANTS["CIE 1931 2 Degree Standard Observer"]["D65"]
    XYZ = colour.sd_to_XYZ(transmittance_sd, illuminant=d65_sd) / 100
    rgb = colour.XYZ_to_sRGB(XYZ, illuminant=d65_xy)
    out_of_gamut = bool(np.any(rgb < 0) or np.any(rgb > 1))
    return {
        "XYZ": XYZ,
        "xy": colour.XYZ_to_xy(XYZ),
        "Lab": colour.XYZ_to_Lab(XYZ, illuminant=d65_xy),
        "sRGB": np.clip(rgb, 0, 1),
        "out_of_gamut": out_of_gamut,
    }


def light_swatch_rgb(xy):
    """Display colour of a light with chromaticity xy, at full brightness.

    The brightest sRGB channel is set to 1, so the swatch shows the tint of the
    light, not its intensity. No white balance is applied: the colour is shown
    as it would look next to a D65-white screen.
    """
    linear = colour.XYZ_to_sRGB(colour.xy_to_XYZ(xy), apply_cctf_encoding=False,
                                chromatic_adaptation_transform=None)
    linear = np.clip(linear, 0, None)
    linear = linear / linear.max()
    return np.clip(colour.cctf_encoding(linear, function="sRGB"), 0, 1)


def analyse(path, input_type="absorbance", name=None,
            avt_range=AVT_RANGE_DEFAULT, avt_weighting="irradiance"):
    """Run every calculation on one spectrum file and return a results dict."""
    wavelengths, values, file_name = read_spectrum(path)
    name = name or file_name or Path(path).stem
    low, high = avt_range
    check_coverage(wavelengths, low, high, "the AVT calculation")
    if wavelengths.min() > 381 or wavelengths.max() < 779:
        warnings.warn(
            f"The spectrum covers {wavelengths.min():.0f}-{wavelengths.max():.0f} nm; "
            "380-780 nm is recommended for colour results. Values outside the "
            "measured range are held constant."
        )

    sun = load_am15g()
    photopic = load_photopic()
    transmittance = to_transmittance(values, input_type)
    if transmittance.max() > 1.05:
        warnings.warn("Some transmittance values exceed 1 (negative absorbance?). "
                      "Check the baseline correction of the measurement.")

    # Spectra on regular 1 nm grids.
    measured = colour.SpectralShape(np.ceil(wavelengths.min()),
                                    np.floor(wavelengths.max()), 1)
    T = resample(wavelengths, transmittance, COLOUR_GRID, "Transmittance")
    sun_grid = resample(sun.wavelengths, sun.values, COLOUR_GRID, "AM1.5G")
    light = colour.SpectralDistribution(sun_grid.values * T.values, sun_grid.wavelengths,
                                        name=f"{name} + AM1.5G")
    absorbance = -np.log10(np.clip(transmittance, 1e-12, None))

    results = {
        "name": name,
        "input_file": str(path),
        "input_type": input_type,
        "measured_range": (float(wavelengths.min()), float(wavelengths.max())),
        "avt_range": (low, high),
        "avt_weighting": avt_weighting,
        "AVT": average_visible_transmittance(T, sun, photopic, low, high, avt_weighting),
        "CRI": colour_rendering(light),
        "CRI_AM15G": colour_rendering(sun_grid),
        "light": light_source_colour(light),
        "light_AM15G": light_source_colour(sun_grid),
        "cell": object_colour_in_transmission(T),
    }
    results["light"]["sRGB"] = light_swatch_rgb(results["light"]["xy"])
    results["light_AM15G"]["sRGB"] = light_swatch_rgb(results["light_AM15G"]["xy"])

    # Spectra kept for output files and figures (measured range only).
    results["spectra"] = {
        "wavelength": np.asarray(measured.wavelengths),
        "absorbance": resample(wavelengths, absorbance, measured).values,
        "transmittance": resample(wavelengths, transmittance, measured).values,
        "am15g": resample(sun.wavelengths, sun.values, measured).values,
    }
    results["spectra"]["transmitted"] = (results["spectra"]["am15g"]
                                         * results["spectra"]["transmittance"])
    return results


# --------------------------------------------------------------------------
# Output files
# --------------------------------------------------------------------------


def hex_colour(rgb):
    return colour.notation.RGB_to_HEX(np.clip(rgb, 0, 1))


def summary_text(r):
    c, b, light, sun, cell = r["CRI"], r["CRI_AM15G"], r["light"], r["light_AM15G"], r["cell"]
    lo, hi = r["avt_range"]
    lines = [
        f"CRI-AVT analysis - {r['name']}",
        "=" * 60,
        f"Input file      : {r['input_file']} ({r['input_type']})",
        f"Measured range  : {r['measured_range'][0]:.1f}-{r['measured_range'][1]:.1f} nm",
        "",
        "AVERAGE VISIBLE TRANSMITTANCE",
        f"  AVT = {r['AVT']:.4f}  ({100 * r['AVT']:.2f} %)",
        f"  {lo}-{hi} nm, photopic response x AM1.5G {r['avt_weighting']}",
        "",
        "COLOUR RENDERING (light source = AM1.5G sunlight through the cell)",
        f"  CRI Ra = {c['Ra']:.2f}    (bare AM1.5G sunlight: Ra = {b['Ra']:.2f})",
        "  Special indices   cell   bare AM1.5G",
    ]
    lines += [f"    R{i:<2}            {c['R'][i]:6.1f}   {b['R'][i]:6.1f}" for i in range(1, 15)]
    lines += [
        "",
        "COLOUR OF THE TRANSMITTED SUNLIGHT (CIE 1931 2 deg)",
        f"  x = {light['xy'][0]:.4f}   y = {light['xy'][1]:.4f}",
        f"  CCT = {light['CCT']:.0f} K   Duv = {light['Duv']:+.4f}",
        f"  (bare AM1.5G: x = {sun['xy'][0]:.4f}, y = {sun['xy'][1]:.4f}, "
        f"CCT = {sun['CCT']:.0f} K)",
        f"  Display colour (tint only, full brightness): {hex_colour(light['sRGB'])}",
        "",
        "COLOUR OF THE CELL, SEEN AGAINST DAYLIGHT (CIE D65, 2 deg)",
        f"  x = {cell['xy'][0]:.4f}   y = {cell['xy'][1]:.4f}   "
        f"Y = {100 * cell['XYZ'][1]:.2f} (luminous transmittance under D65, %)",
        f"  CIELAB: L* = {cell['Lab'][0]:.2f}   a* = {cell['Lab'][1]:+.2f}   "
        f"b* = {cell['Lab'][2]:+.2f}",
        f"  Display colour: {hex_colour(cell['sRGB'])}"
        + ("  (outside sRGB gamut, clipped)" if cell["out_of_gamut"] else ""),
        "",
        f"cri_avt.py v{__version__}, colour-science {colour.__version__}",
    ]
    return "\n".join(lines) + "\n"


def summary_row(r):
    """One-line table (header, values) - handy to collect many samples in Excel."""
    row = {
        "sample": r["name"],
        "AVT": f"{r['AVT']:.5f}",
        "CRI_Ra": f"{r['CRI']['Ra']:.3f}",
        **{f"R{i}": f"{r['CRI']['R'][i]:.2f}" for i in range(1, 15)},
        "CRI_Ra_bare_AM1.5G": f"{r['CRI_AM15G']['Ra']:.3f}",
        "light_x": f"{r['light']['xy'][0]:.5f}",
        "light_y": f"{r['light']['xy'][1]:.5f}",
        "light_CCT_K": f"{r['light']['CCT']:.0f}",
        "light_Duv": f"{r['light']['Duv']:.5f}",
        "cell_x_D65": f"{r['cell']['xy'][0]:.5f}",
        "cell_y_D65": f"{r['cell']['xy'][1]:.5f}",
        "cell_L*": f"{r['cell']['Lab'][0]:.3f}",
        "cell_a*": f"{r['cell']['Lab'][1]:.3f}",
        "cell_b*": f"{r['cell']['Lab'][2]:.3f}",
        "light_hex": hex_colour(r["light"]["sRGB"]),
        "cell_hex": hex_colour(r["cell"]["sRGB"]),
        "AVT_range_nm": f"{r['avt_range'][0]}-{r['avt_range'][1]}",
        "AVT_weighting": r["avt_weighting"],
    }
    return ",".join(row.keys()) + "\n" + ",".join(row.values()) + "\n"


def write_spectra_csv(r, path):
    s = r["spectra"]
    a = s["absorbance"]
    table = np.column_stack([s["wavelength"], a, a / a.max(), s["transmittance"],
                             s["am15g"], s["transmitted"]])
    header = ("wavelength_nm,absorbance,absorbance_normalised,transmittance,"
              "AM1.5G_irradiance_W_m2_nm,transmitted_irradiance_W_m2_nm")
    np.savetxt(path, table, delimiter=",", header=header, comments="", fmt="%.6g")


# --------------------------------------------------------------------------
# Figures
# --------------------------------------------------------------------------


def _spectrum_figure(wl, values, title, ylabel, path, ylim=None, overlay=None):
    """Spectrum filled with the colour of each wavelength."""
    sd = colour.SpectralDistribution(values, wl)
    fig, ax = colour.plotting.plot_single_sd(sd, show=False)
    if overlay is not None:
        ax.plot(wl, overlay, color="0.25", lw=1, ls="--", label="AM1.5G (no cell)")
        ax.legend(loc="upper right", frameon=False)
    ax.set_xlim(wl[0], wl[-1])
    top = max(np.max(values), np.max(overlay) if overlay is not None else 0) * 1.05
    ax.set_ylim(ylim if ylim else (min(0, np.min(values)), top))
    ax.set_xlabel("Wavelength (nm)")
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def _plot_planckian_locus(ax):
    """Black-body (Planckian) locus in xy, with a few labelled temperatures."""
    def xy_of(cct):
        uv = colour.temperature.CCT_to_uv(np.array([cct, 0.0]), method="Ohno 2013")
        return colour.UCS_uv_to_xy(uv)

    locus = np.array([xy_of(t) for t in np.linspace(2500, 12000, 200)])
    ax.plot(locus[:, 0], locus[:, 1], color="0.3", lw=1, label="Planckian locus")
    for t in (3000, 4000, 5000, 6500, 10000):
        x, y = xy_of(t)
        ax.plot(x, y, marker="|", color="0.3", ms=8)
        ax.annotate(f"{t} K", (x, y), xytext=(0, -14), textcoords="offset points",
                    ha="center", fontsize=8, color="0.3")


def plot_chromaticity(r, path):
    """CIE 1931 diagram (full + zoom) with the three colours of the analysis."""
    points = [
        ("Bare sunlight (AM1.5G)", r["light_AM15G"]["xy"], "o", COLOUR_SUN),
        ("Sunlight through the cell", r["light"]["xy"], "s", COLOUR_CELL),
        ("Cell seen against D65", r["cell"]["xy"], "^", "0.15"),
    ]
    fig, axes = plt.subplots(1, 2, figsize=(12, 6))
    for ax, zoom in zip(axes, (False, True)):
        colour.plotting.plot_chromaticity_diagram_CIE1931(axes=ax, show=False,
                                                          title=None)
        if zoom:
            _plot_planckian_locus(ax)
        for label, xy, marker, col in points:
            ax.plot(*xy, marker=marker, ms=9, mfc=col, mec="white", mew=1.5,
                    ls="none", label=label)
        if zoom:
            xs = [p[1][0] for p in points]
            ys = [p[1][1] for p in points]
            pad = 0.04
            ax.set_xlim(min(xs) - pad, max(xs) + pad)
            ax.set_ylim(min(ys) - pad, max(ys) + pad)
            ax.set_title("Zoom")
            ax.legend(loc="upper left", frameon=True)
        else:
            ax.set_xlim(-0.1, 0.9)
            ax.set_ylim(-0.1, 0.9)
            ax.set_title(f"{r['name']} - CIE 1931 chromaticity")
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_swatches(r, path):
    swatches = [
        ("Bare sunlight (AM1.5G)", "tint of the light", r["light_AM15G"]["sRGB"],
         r["light_AM15G"]["xy"]),
        ("Sunlight through the cell", "tint of the light", r["light"]["sRGB"],
         r["light"]["xy"]),
        ("The cell itself", "seen against daylight, D65", r["cell"]["sRGB"],
         r["cell"]["xy"]),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(10, 4))
    for ax, (title, subtitle, rgb, xy) in zip(axes, swatches):
        ax.add_patch(plt.Rectangle((0, 0), 1, 1, color=rgb))
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(f"{title}\n({subtitle})", fontsize=10)
        ax.set_xlabel(f"{hex_colour(rgb)}   x={xy[0]:.3f}  y={xy[1]:.3f}", fontsize=9)
    fig.suptitle(f"{r['name']} - colours", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_cri(r, path):
    labels = ["Ra"] + [f"R{i}" for i in range(1, 15)]
    cell = [r["CRI"]["Ra"]] + [r["CRI"]["R"][i] for i in range(1, 15)]
    sun = [r["CRI_AM15G"]["Ra"]] + [r["CRI_AM15G"]["R"][i] for i in range(1, 15)]
    x = np.arange(len(labels))
    w = 0.38
    fig, ax = plt.subplots(figsize=(10, 4.5))
    ax.bar(x - w / 2 - 0.01, sun, w, color=COLOUR_SUN, label="Bare sunlight (AM1.5G)")
    bars = ax.bar(x + w / 2 + 0.01, cell, w, color=COLOUR_CELL,
                  label="Sunlight through the cell")
    ax.bar_label(bars, fmt="%.0f", fontsize=8, padding=2)
    ax.axhline(100, color="0.6", lw=0.8, ls="--")
    ax.set_xticks(x, labels)
    ax.set_ylim(min(0, min(cell + sun) - 5), 110)
    ax.set_ylabel("Colour rendering index")
    ax.set_title(f"{r['name']} - CRI (Ra = {r['CRI']['Ra']:.1f}; "
                 f"bare AM1.5G Ra = {r['CRI_AM15G']['Ra']:.1f})")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.08), frameon=False, ncol=2)
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def write_outputs(r, outdir, plots=True):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    stem = re.sub(r"[^\w.\-]+", "_", r["name"]).strip("_") or "sample"
    p = lambda suffix: outdir / f"{stem}_{suffix}"  # noqa: E731

    p("summary.txt").write_text(summary_text(r), encoding="utf-8")
    p("summary.csv").write_text(summary_row(r), encoding="utf-8")
    write_spectra_csv(r, p("spectra.csv"))

    if plots:
        s = r["spectra"]
        _spectrum_figure(s["wavelength"], s["absorbance"], f"{r['name']} - absorbance",
                         "Absorbance", p("absorbance.png"))
        _spectrum_figure(s["wavelength"], s["transmittance"],
                         f"{r['name']} - transmittance", "Transmittance",
                         p("transmittance.png"), ylim=(0, 1))
        _spectrum_figure(s["wavelength"], s["transmitted"],
                         f"{r['name']} - sunlight transmitted through the cell",
                         "Spectral irradiance (W m$^{-2}$ nm$^{-1}$)",
                         p("transmitted_sunlight.png"), overlay=s["am15g"])
        plot_chromaticity(r, p("chromaticity.png"))
        plot_swatches(r, p("colour_swatches.png"))
        plot_cri(r, p("CRI.png"))
    return outdir


# --------------------------------------------------------------------------
# Command line
# --------------------------------------------------------------------------


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="AVT, CRI and colour of a semi-transparent solar cell "
                    "from a two-column UV-vis spectrum.")
    parser.add_argument("spectrum", help="CSV / text file: wavelength (nm), value")
    parser.add_argument("--input-type", choices=INPUT_TYPES, default="absorbance",
                        help="what the second column contains (default: absorbance)")
    parser.add_argument("--name", help="sample name (default: from the file)")
    parser.add_argument("--outdir", help="output folder "
                        "(default: '<sample>_results' next to the input file)")
    parser.add_argument("--avt-range", nargs=2, type=int, metavar=("MIN", "MAX"),
                        default=AVT_RANGE_DEFAULT,
                        help="AVT wavelength range in nm (default: 400 750)")
    parser.add_argument("--avt-weighting", choices=("irradiance", "photon"),
                        default="irradiance",
                        help="weight AM1.5G as irradiance (default) or photon flux")
    parser.add_argument("--no-plots", action="store_true", help="skip the figures")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    args = parser.parse_args(argv)

    if not (360 <= args.avt_range[0] < args.avt_range[1] <= 830):
        parser.error("--avt-range must lie within 360-830 nm, MIN < MAX")

    try:
        r = analyse(args.spectrum, args.input_type, args.name,
                    tuple(args.avt_range), args.avt_weighting)
    except (OSError, ValueError) as error:
        sys.exit(f"Error: {error}")

    stem = re.sub(r"[^\w.\-]+", "_", r["name"]).strip("_") or "sample"
    outdir = args.outdir or Path(args.spectrum).resolve().parent / f"{stem}_results"
    write_outputs(r, outdir, plots=not args.no_plots)
    print(summary_text(r))
    print(f"Results written to: {outdir}")


if __name__ == "__main__":
    main()
