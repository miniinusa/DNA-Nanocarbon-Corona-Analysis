"""Fit mean PL spectra and calculate responses relative to sensor + DI water."""
import argparse
from pathlib import Path
import re
import warnings

import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

WINDOWS = {"SWCNT": (1100., 1150.), "CQD": (300., 600.), "GQD": (500., 800.)}


def read_spectrum(path):
    """First two numeric columns: wavelength (nm), intensity (a.u.)."""
    table = pd.read_csv(path, sep=None, engine="python", header=None,
                        encoding="utf-8-sig")
    a = table.iloc[:, :2].apply(pd.to_numeric, errors="coerce").dropna().to_numpy(float)
    if a.shape[1] != 2 or len(a) < 5 or not np.isfinite(a).all():
        raise ValueError(f"Invalid spectrum: {path.name}")
    a = a[np.argsort(a[:, 0])]
    if len(np.unique(a[:, 0])) != len(a):
        raise ValueError(f"Duplicate wavelengths: {path.name}")
    return a[:, 0], a[:, 1]


def mean_spectra(folder):
    """Average three replicate spectra per condition on an identical grid."""
    groups, reference = {}, None
    for path in sorted(Path(folder).glob("*.csv")):
        match = re.fullmatch(r"(.+?)[_-]([123])", path.stem)
        if not match:
            raise ValueError(f"Use condition_1.csv, condition_2.csv, condition_3.csv: {path.name}")
        label, replicate = match[1], int(match[2])
        label = "DI" if label.upper() == "DI" else label
        x, y = read_spectrum(path)
        if reference is None:
            reference = x
        if len(reference) != len(x) or not np.allclose(reference, x, rtol=0, atol=1e-6):
            raise ValueError("Replicate wavelength grids must match; no interpolation is applied")
        if replicate in groups.setdefault(label, {}):
            raise ValueError(f"Duplicate replicate: {label}_{replicate}")
        groups[label][replicate] = y
    if "DI" not in groups or len(groups) < 2:
        raise ValueError("Provide sensor + DI baseline and at least one analyte condition")
    means = {}
    for label, reps in groups.items():
        if set(reps) != {1, 2, 3}:
            raise ValueError(f"{label}: exactly three replicates required")
        means[label] = np.mean([reps[i] for i in (1, 2, 3)], axis=0)
    return reference, means


def gaussian(x, amplitude, center, sigma, offset):
    return amplitude * np.exp(-0.5 * ((x - center) / sigma) ** 2) + offset


def fit_peak(x, y, window, material, reference_center=None, sigma_initial=None, sigma_max=None):
    """Single Gaussian with constant offset; extract maximum on a 1000-point grid."""
    lower, upper = window
    mask = (x >= lower) & (x <= upper)
    x, y = x[mask], y[mask]
    if len(x) < 5 or np.allclose(y, y[0]):
        raise ValueError("Insufficient spectral variation in the fitting interval")
    if x[0] > lower + np.max(np.diff(x)) or x[-1] < upper - np.max(np.diff(x)):
        raise ValueError("Spectrum does not cover the selected fitting interval")
    # SWCNT width settings follow the supplied fitting code. Other materials use
    # generic numerical starting values unless verified settings are supplied.
    width = upper - lower
    s0 = sigma_initial if sigma_initial is not None else (2.0 if material == "SWCNT" else width / 6)
    smax = sigma_max if sigma_max is not None else (20.0 if material == "SWCNT" else width)
    if not np.isfinite(s0) or not np.isfinite(smax) or not 0.1 <= s0 <= smax or smax <= 0.1:
        raise ValueError("Invalid Gaussian width settings")
    center = x[np.argmax(y)] if reference_center is None else reference_center
    initial = [max(float(np.ptp(y)), 1e-9), np.clip(center, lower, upper), s0, float(y.min())]
    params, _ = curve_fit(gaussian, x, y, p0=initial,
                          bounds=([0, lower, 0.1, -np.inf], [np.inf, upper, smax, np.inf]),
                          maxfev=20000)
    dense = np.linspace(lower, upper, 1000)
    fitted = gaussian(dense, *params)
    i = int(np.argmax(fitted))
    if i <= 1 or i >= len(dense) - 2:
        warnings.warn("Fitted peak is near the window boundary; inspect the emission band")
    return float(fitted[i]), float(dense[i]), float(params[1])


def calculate_response(folder, material, window=None, sigma_initial=None, sigma_max=None):
    """Fit the DI reference first, then the corresponding band of each sample."""
    window = WINDOWS[material] if window is None else tuple(window)
    if not 0 < window[0] < window[1]:
        raise ValueError("Invalid peak window")
    x, spectra = mean_spectra(folder)
    kwargs = dict(sigma_initial=sigma_initial, sigma_max=sigma_max)
    i0, l0, center = fit_peak(x, spectra["DI"], window, material, **kwargs)
    if i0 <= 0:
        raise ValueError("Reference peak intensity must be positive")
    rows = []
    for condition, y in spectra.items():
        if condition == "DI":
            continue
        intensity, wavelength, _ = fit_peak(x, y, window, material, center, **kwargs)
        rows.append({"Condition": condition, "N": 3, "I0": i0, "I": intensity,
                     "lambda0_nm": l0, "lambda_nm": wavelength,
                     "intensity_change_percent": 100 * (intensity - i0) / i0,
                     "wavelength_shift_nm": wavelength - l0,
                     "wavelength_shift_percent": 100 * (wavelength - l0) / l0})
    return pd.DataFrame(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", required=True, type=Path, help="Directory of sample subdirectories")
    p.add_argument("--output", required=True, type=Path, help="Output CSV file")
    p.add_argument("--material", required=True, choices=WINDOWS)
    p.add_argument("--window", nargs=2, type=float, metavar=("LOW", "HIGH"))
    p.add_argument("--sigma-initial", type=float)
    p.add_argument("--sigma-max", type=float)
    a = p.parse_args()
    folders = sorted(d for d in a.input.iterdir() if d.is_dir() and not d.name.startswith(("_", ".")))
    if not folders:
        raise ValueError("No sample directories found")
    frames = []
    for folder in folders:
        df = calculate_response(folder, a.material, a.window, a.sigma_initial, a.sigma_max)
        df.insert(0, "Sample", folder.name)
        df.insert(1, "Material", a.material)
        frames.append(df)
    a.output.parent.mkdir(parents=True, exist_ok=True)
    pd.concat(frames, ignore_index=True).to_csv(a.output, index=False)


if __name__ == "__main__":
    main()
