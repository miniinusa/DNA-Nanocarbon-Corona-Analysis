"""Shared optical-response PCA: signed log, feature standardization and PC1/PC2."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial import ConvexHull, QhullError
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler


def load_responses(path):
    """Rows: Material, Sensor; remaining columns: numeric analyte responses."""
    df = pd.read_csv(path)
    if not {"Material", "Sensor"}.issubset(df.columns) or len(df.columns) < 4:
        raise ValueError("Require Material, Sensor and at least two analyte columns")
    if df[["Material", "Sensor"]].isna().any().any():
        raise ValueError("Missing sample labels")
    for key in ("Material", "Sensor"):
        df[key] = df[key].astype(str).str.strip()
        if (df[key] == "").any():
            raise ValueError("Empty sample labels")
    df = df.set_index(["Material", "Sensor"])
    if not df.index.is_unique:
        raise ValueError("Duplicate material–sensor rows")
    df = df.apply(pd.to_numeric, errors="raise")
    if not np.isfinite(df.to_numpy()).all():
        raise ValueError("Missing or nonfinite responses are not imputed")
    return df


def feature_matrix(df, mode):
    materials = df.index.get_level_values("Material").unique().tolist()
    sensors = df.index.get_level_values("Sensor").unique().tolist()
    if mode == "corona":
        # A balanced library is not needed for corona-based PCA (e.g. controls).
        return df.copy()
    if mode != "analyte":
        raise ValueError("Mode must be analyte or corona")
    expected = pd.MultiIndex.from_product([materials, sensors], names=df.index.names)
    if set(df.index) != set(expected):
        raise ValueError("Analyte-based PCA requires the same sensors for each material")
    blocks = [df.loc[m].loc[sensors].T for m in materials]
    result = pd.concat(blocks, keys=materials, names=["Material", "Analyte"])
    return result


def prepare_features(intensity, wavelength, mode):
    if intensity is None:
        return feature_matrix(wavelength, mode)
    a = feature_matrix(intensity, mode)
    if wavelength is None:
        return a
    if set(intensity.index) != set(wavelength.index) or set(intensity.columns) != set(wavelength.columns):
        raise ValueError("Intensity and wavelength matrices must have identical sample and analyte labels")
    b = feature_matrix(wavelength.reindex(index=intensity.index, columns=intensity.columns), mode)
    return pd.concat([a.add_suffix("_int"), b.add_suffix("_shift")], axis=1)


def calculate_pca(features):
    x = features.to_numpy(float)
    if min(x.shape) < 2:
        raise ValueError("At least two observations and two features are required")
    transformed = np.sign(x) * np.log1p(np.abs(x))
    scaled = StandardScaler().fit_transform(transformed)
    model = PCA(n_components=2, random_state=42)
    scores = pd.DataFrame(model.fit_transform(scaled), index=features.index, columns=["PC1", "PC2"])
    loadings = pd.DataFrame(model.components_.T, index=features.columns, columns=["PC1_loading", "PC2_loading"])
    return scores, model, loadings


def plot_scores(scores, model, output):
    """Convex hulls describe dispersion in the PC1–PC2 score plane."""
    fig, ax = plt.subplots(figsize=(8, 8))
    colors = {"SWCNT": "red", "CQD": "blue", "GQD": "green"}
    areas = []
    for material, group in scores.groupby(level="Material", sort=False):
        points = group[["PC1", "PC2"]].to_numpy()
        artist = ax.scatter(*points.T, label=material, color=colors.get(material), edgecolors="black")
        color = artist.get_facecolor()[0]
        area = np.nan
        try:
            if len(np.unique(points, axis=0)) >= 3:
                hull = ConvexHull(points)
                border = points[hull.vertices]
                ax.fill(*border.T, color=color, alpha=0.12)
                ax.plot(*np.vstack([border, border[0]]).T, color=color)
                area = float(hull.volume)
        except QhullError:
            pass  # A degenerate hull has no defined two-dimensional area.
        areas.append({"Material": material, "Area": area})
    ax.set(xlabel=f"PC1 ({model.explained_variance_ratio_[0]*100:.2f}%)",
           ylabel=f"PC2 ({model.explained_variance_ratio_[1]*100:.2f}%)")
    ax.set_box_aspect(1)
    ax.legend()
    fig.tight_layout()
    fig.savefig(output, dpi=300, transparent=True)
    plt.close(fig)
    return pd.DataFrame(areas)


def main(kind):
    p = argparse.ArgumentParser(description=f"{kind} PCA")
    if kind == "fused":
        p.add_argument("--intensity", required=True)
        p.add_argument("--wavelength", required=True)
    else:
        p.add_argument("--input", required=True)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--mode", choices=("both", "analyte", "corona"), default="both")
    a = p.parse_args()
    intensity = load_responses(a.intensity) if kind == "fused" else load_responses(a.input) if kind == "intensity" else None
    wavelength = load_responses(a.wavelength) if kind == "fused" else load_responses(a.input) if kind == "wavelength" else None
    a.output.mkdir(parents=True, exist_ok=True)
    for mode in (("analyte", "corona") if a.mode == "both" else (a.mode,)):
        features = prepare_features(intensity, wavelength, mode)
        scores, model, loadings = calculate_pca(features)
        prefix = a.output / f"{kind}_{mode}"
        scores.to_csv(f"{prefix}_scores.csv")
        loadings.to_csv(f"{prefix}_loadings.csv", index_label="Feature")
        pd.DataFrame({"PC": ["PC1", "PC2"], "explained_variance_percent": model.explained_variance_ratio_*100}).to_csv(f"{prefix}_variance.csv", index=False)
        plot_scores(scores, model, f"{prefix}_pca.png").to_csv(f"{prefix}_hull_area.csv", index=False)
