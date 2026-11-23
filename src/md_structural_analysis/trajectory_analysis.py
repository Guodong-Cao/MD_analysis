#!/usr/bin/env python
"""Calculate frame RMSD, pairwise frame RMSD, and C-alpha RMSF from config.json.

Run ``python config.py`` (or ``python main.py``) first to create the config,
then run ``python trajectory_analysis.py``. Outputs are CSV files in the
``analysis_output`` directory beside this script, unless ``output_dir`` is
provided in config.json.
"""

import argparse
import csv
import json
from pathlib import Path

import MDAnalysis as mda
import numpy as np
from MDAnalysis.analysis import align
from MDAnalysis.analysis.rms import rmsd


def load_config(config_path):
    config_path = Path(config_path).expanduser().resolve()
    with config_path.open(encoding="utf-8") as handle:
        config = json.load(handle)

    # Accept the keys emitted by config.py and a few descriptive alternatives.
    topology = config.get("topology", config.get("prmtop"))
    reference = config.get("conformation", config.get("inpcrd", config.get("reference")))
    trajectories = config.get("trajectories", config.get("dcd_files", config.get("trajectory")))
    if isinstance(trajectories, str):
        trajectories = [trajectories]
    if not topology or not reference or not trajectories:
        raise ValueError(
            "Config must specify topology (.prmtop), conformation (.inpcrd), "
            "and at least one trajectory (.dcd)."
        )

    # Resolve relative entries relative to config.json, not the current directory.
    def resolve(path):
        path = Path(path).expanduser()
        return path.resolve() if path.is_absolute() else (config_path.parent / path).resolve()

    topology, reference = resolve(topology), resolve(reference)
    trajectories = [resolve(path) for path in trajectories]
    for path in [topology, reference, *trajectories]:
        if not path.is_file():
            raise FileNotFoundError("Input file not found: {}".format(path))
    return config_path, topology, reference, trajectories, config


def write_csv(path, header, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        writer.writerows(rows)


def analyze(config_path):
    config_path, topology, reference, trajectories, config = load_config(config_path)
    output_dir_value = config.get("output_dir", "analysis_output")
    output_dir = Path(output_dir_value).expanduser()
    if not output_dir.is_absolute():
        output_dir = config_path.parent / output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    # MDAnalysis accepts multiple coordinate files as one trajectory reader.
    universe = mda.Universe(str(topology), *[str(path) for path in trajectories])
    reference_universe = mda.Universe(str(topology), str(reference))
    mobile_atoms = universe.select_atoms("protein and name CA")
    reference_atoms = reference_universe.select_atoms("protein and name CA")
    if not len(mobile_atoms):
        raise ValueError("No protein alpha-carbon atoms found in topology/trajectory.")
    if len(mobile_atoms) != len(reference_atoms):
        raise ValueError(
            "Trajectory and reference have different numbers of protein C-alpha atoms "
            "({} vs {}).".format(len(mobile_atoms), len(reference_atoms))
        )

    ref_positions = reference_atoms.positions.copy()
    ref_residues = reference_atoms.resids.copy()
    ref_resnames = reference_atoms.resnames.copy()
    n_frames = len(universe.trajectory)
    n_atoms = len(mobile_atoms)
    coordinates = np.empty((n_frames, n_atoms, 3), dtype=np.float64)
    frame_ids = np.empty(n_frames, dtype=np.int64)
    rmsd_reference = np.empty(n_frames, dtype=np.float64)

    # RMSD is calculated after optimal rigid-body superposition (translation
    # and rotation), matching the usual structural RMSD definition.
    for frame_index, timestep in enumerate(universe.trajectory):
        positions = mobile_atoms.positions.copy()
        coordinates[frame_index] = positions
        frame_ids[frame_index] = timestep.frame
        rmsd_reference[frame_index] = rmsd(positions, ref_positions, center=True, superposition=True)

    write_csv(
        output_dir / "rmsd_to_reference.csv",
        ["frame", "rmsd_angstrom"],
        zip(frame_ids.tolist(), rmsd_reference.tolist()),
    )

    # Calculate optimal-fit RMSD for every frame pair. Centering independently
    # makes this independent of periodic box translations in the input DCD.
    pairwise = np.zeros((n_frames, n_frames), dtype=np.float64)
    centered = coordinates - coordinates.mean(axis=1, keepdims=True)
    for i in range(n_frames):
        pairwise[i, i + 1:] = [
            rmsd(centered[i], centered[j], center=False, superposition=True)
            for j in range(i + 1, n_frames)
        ]
        pairwise[i + 1:, i] = pairwise[i, i + 1:]
    pairwise_path = output_dir / "pairwise_rmsd.csv"
    with pairwise_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["frame"] + frame_ids.tolist())
        for frame_id, row in zip(frame_ids, pairwise):
            writer.writerow([int(frame_id)] + row.tolist())

    # RMSF over trajectory coordinates after whole-protein alignment per frame,
    # so overall translation and rotation do not inflate fluctuations.
    average = coordinates.mean(axis=0)
    aligned = np.empty_like(coordinates)
    for i in range(n_frames):
        x = coordinates[i] - coordinates[i].mean(axis=0)
        y = average - average.mean(axis=0)
        rotation, _ = align.rotation_matrix(x, y)
        aligned[i] = x @ rotation + average.mean(axis=0)
    mean_structure = aligned.mean(axis=0)
    atom_rmsf = np.sqrt(np.mean(np.sum((aligned - mean_structure) ** 2, axis=2), axis=0))

    # One CA per residue is expected; preserve residue identifiers and names.
    rmsf_rows = []
    for residue_index, (resid, resname, value) in enumerate(zip(ref_residues, ref_resnames, atom_rmsf)):
        rmsf_rows.append((residue_index + 1, int(resid), str(resname), float(value)))
    write_csv(
        output_dir / "ca_rmsf.csv",
        ["residue_index", "resid", "resname", "rmsf_angstrom"],
        rmsf_rows,
    )

    print("Analyzed {} frame(s) from {} DCD file(s).".format(n_frames, len(trajectories)))
    print("Results written to: {}".format(output_dir))
    print("  rmsd_to_reference.csv")
    print("  pairwise_rmsd.csv")
    print("  ca_rmsf.csv")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="config.json", help="Path to config.json")
    args = parser.parse_args()
    analyze(args.config)


if __name__ == "__main__":
    main()
