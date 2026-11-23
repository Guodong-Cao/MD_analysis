#!/usr/bin/env python
"""Run coordinate PCA on protein alpha carbons and plot PC1 against PC2.

Create config.json with config.py, then run ``python pca_ca_coordinates.py``.
Each trajectory frame is one sample; the x, y, z coordinates of every protein
C-alpha atom are the features. Coordinates are used as supplied, without
alignment. Multiple DCD files are combined in the configured order.
"""

import argparse
import csv
import json
from pathlib import Path

import MDAnalysis as mda
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


def load_config(config_path):
    config_path = Path(config_path).expanduser().resolve()
    with config_path.open(encoding="utf-8") as handle:
        config = json.load(handle)

    topology = config.get("topology", config.get("prmtop"))
    conformation = config.get(
        "conformation", config.get("inpcrd", config.get("reference"))
    )
    trajectories = config.get(
        "trajectories", config.get("dcd_files", config.get("trajectory"))
    )
    if isinstance(trajectories, str):
        trajectories = [trajectories]
    if not topology or not conformation or not trajectories:
        raise ValueError(
            "Config must specify topology (.prmtop), conformation (.inpcrd), "
            "and at least one trajectory (.dcd)."
        )

    def resolve(value):
        path = Path(value).expanduser()
        return path.resolve() if path.is_absolute() else (config_path.parent / path).resolve()

    topology = resolve(topology)
    conformation = resolve(conformation)
    trajectories = [resolve(path) for path in trajectories]
    for path in [topology, conformation, *trajectories]:
        if not path.is_file():
            raise FileNotFoundError("Input file not found: {}".format(path))
    return config_path, topology, trajectories, config


def write_csv(path, header, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        writer.writerows(rows)


def analyze(config_path):
    config_path, topology, trajectories, config = load_config(config_path)
    output_dir = Path(config.get("output_dir", "analysis_output")).expanduser()
    if not output_dir.is_absolute():
        output_dir = config_path.parent / output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    universe = mda.Universe(str(topology), *[str(path) for path in trajectories])
    ca_atoms = universe.select_atoms("protein and name CA")
    if not len(ca_atoms):
        raise ValueError("No protein alpha-carbon atoms were found.")

    n_frames = len(universe.trajectory)
    if n_frames < 2:
        raise ValueError("PCA requires at least two trajectory frames.")

    # One row per frame; flatten atom coordinates in stable atom-selection order.
    coordinate_matrix = np.empty((n_frames, 3 * len(ca_atoms)), dtype=np.float64)
    frame_numbers = np.empty(n_frames, dtype=np.int64)
    for row_index, timestep in enumerate(universe.trajectory):
        coordinate_matrix[row_index] = ca_atoms.positions.reshape(-1)
        frame_numbers[row_index] = timestep.frame

    # Standard covariance PCA: center each coordinate feature but do not scale
    # or align the structures. SVD avoids constructing a large covariance matrix.
    feature_mean = coordinate_matrix.mean(axis=0)
    centered = coordinate_matrix - feature_mean
    left_vectors, singular_values, _ = np.linalg.svd(centered, full_matrices=False)
    # Centering makes the maximum possible rank min(n_frames - 1, n_features).
    # Drop numerically zero singular values so output contains only meaningful PCs.
    tolerance = (
        np.finfo(singular_values.dtype).eps
        * max(centered.shape)
        * singular_values[0]
    )
    n_valid = int(np.count_nonzero(singular_values > tolerance))
    if n_valid < 2:
        raise ValueError("At least two non-zero principal components are needed for a 2D map.")
    singular_values = singular_values[:n_valid]
    left_vectors = left_vectors[:, :n_valid]
    scores = left_vectors * singular_values
    variances = singular_values ** 2 / (n_frames - 1)
    total_variance = variances.sum()
    if total_variance == 0:
        raise ValueError("All C-alpha coordinates are identical across frames; PCA is undefined.")
    explained_ratio = variances / total_variance
    cumulative_ratio = np.cumsum(explained_ratio)

    n_components = scores.shape[1]
    score_header = ["frame"] + ["PC{}".format(i + 1) for i in range(n_components)]
    score_rows = [
        [int(frame_numbers[row])] + scores[row].tolist()
        for row in range(n_frames)
    ]
    write_csv(output_dir / "ca_pca_scores.csv", score_header, score_rows)

    write_csv(
        output_dir / "ca_pca_explained_variance.csv",
        ["component", "variance", "explained_variance_percent", "cumulative_percent"],
        [
            (
                "PC{}".format(i + 1),
                float(variances[i]),
                float(explained_ratio[i] * 100.0),
                float(cumulative_ratio[i] * 100.0),
            )
            for i in range(n_components)
        ],
    )

    pc1_percent = explained_ratio[0] * 100.0
    pc2_percent = explained_ratio[1] * 100.0
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.scatter(scores[:, 0], scores[:, 1], s=28, alpha=0.8, color="#2878B5")
    ax.set_xlabel("PC1 score ({:.2f}% variance)".format(pc1_percent))
    ax.set_ylabel("PC2 score ({:.2f}% variance)".format(pc2_percent))
    ax.set_title("C-alpha coordinate PCA")
    variance_legend = Line2D(
        [], [], linestyle="none", marker="o", markersize=6, color="#2878B5",
        label="PC1: {:.2f}% variance\nPC2: {:.2f}% variance".format(
            pc1_percent, pc2_percent
        ),
    )
    ax.legend(handles=[variance_legend], loc="best", frameon=True, title="Explained variance")
    ax.grid(alpha=0.2)
    fig.tight_layout()
    fig.savefig(output_dir / "ca_pca_pc1_pc2.png", dpi=300, bbox_inches="tight")
    fig.savefig(output_dir / "ca_pca_pc1_pc2.svg", bbox_inches="tight")
    plt.close(fig)

    print("Analyzed {} frame(s) from {} DCD file(s).".format(n_frames, len(trajectories)))
    print("C-alpha atoms: {} ({} coordinate features).".format(len(ca_atoms), coordinate_matrix.shape[1]))
    print("PC1 explains {:.2f}% and PC2 explains {:.2f}% of variance.".format(pc1_percent, pc2_percent))
    print("Results written to: {}".format(output_dir))
    print("  ca_pca_scores.csv")
    print("  ca_pca_explained_variance.csv")
    print("  ca_pca_pc1_pc2.png and ca_pca_pc1_pc2.svg")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="config.json", help="Path to config.json")
    args = parser.parse_args()
    analyze(args.config)


if __name__ == "__main__":
    main()
