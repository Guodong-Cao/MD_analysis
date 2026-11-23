#!/usr/bin/env python
"""Calculate protein residue-pair contact probabilities from configured DCDs.

Run ``python residue_contact_probability.py`` after creating config.json with
config.py. Multiple DCD files are analyzed as one concatenated trajectory.
Only the final probability matrix is written; per-frame distances are held in
temporary memory and discarded after each frame.
"""

import argparse
import csv
import json
from pathlib import Path

import MDAnalysis as mda
import numpy as np
from MDAnalysis.lib.distances import capped_distance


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
    return config_path, topology, conformation, trajectories, config


def residue_label(residue):
    """Include segid and residue name so repeated resid values remain distinct."""
    return "{}:{}:{}".format(str(residue.segid).strip(), int(residue.resid), str(residue.resname))


def valid_box(dimensions):
    if dimensions is None or len(dimensions) < 6:
        return None
    dimensions = np.asarray(dimensions, dtype=float)
    if not np.all(np.isfinite(dimensions)) or np.any(dimensions[:3] <= 0):
        return None
    if np.any(dimensions[3:] <= 0) or np.any(dimensions[3:] > 180):
        return None
    return dimensions


def analyze(config_path, cutoff):
    config_path, topology, conformation, trajectories, config = load_config(config_path)
    output_dir = Path(config.get("output_dir", "analysis_output")).expanduser()
    if not output_dir.is_absolute():
        output_dir = config_path.parent / output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    universe = mda.Universe(str(topology), *[str(path) for path in trajectories])
    # This analysis concerns protein residue contacts, so waters and other
    # non-protein residues are excluded.
    heavy_atoms = universe.select_atoms("protein and not name H*")
    if not len(heavy_atoms):
        raise ValueError("No protein heavy atoms were found.")

    residues = list(heavy_atoms.residues)
    if len(residues) < 2:
        raise ValueError("At least two protein residues with heavy atoms are required.")
    residue_index_by_topology_index = {
        int(residue.resindex): index for index, residue in enumerate(residues)
    }
    atom_residue_indices = np.fromiter(
        (residue_index_by_topology_index[int(resindex)] for resindex in heavy_atoms.resindices),
        dtype=np.int64,
        count=len(heavy_atoms),
    )
    labels = [residue_label(residue) for residue in residues]
    if len(set(labels)) != len(labels):
        labels = ["{}#{}".format(label, index + 1) for index, label in enumerate(labels)]

    n_frames = len(universe.trajectory)
    if n_frames == 0:
        raise ValueError("The configured trajectories contain no frames.")
    n_residues = len(residues)
    contact_counts = np.zeros((n_residues, n_residues), dtype=np.int64)

    for timestep in universe.trajectory:
        coordinates = heavy_atoms.positions
        box = valid_box(timestep.dimensions)

        # Temporary distance matrix for this frame only. capped_distance finds
        # every atom pair that could satisfy the cutoff; residue pairs without
        # such an atom pair remain infinity and therefore are noncontacts.
        frame_residue_distances = np.full(
            (n_residues, n_residues), np.inf, dtype=np.float64
        )
        atom_pairs, atom_distances = capped_distance(
            coordinates,
            coordinates,
            max_cutoff=cutoff,
            box=box,
            return_distances=True,
        )
        if len(atom_pairs):
            first_atoms = atom_pairs[:, 0]
            second_atoms = atom_pairs[:, 1]
            first_residues = atom_residue_indices[first_atoms]
            second_residues = atom_residue_indices[second_atoms]
            inter_residue = first_residues != second_residues
            # Keep the strict comparison requested by the user (< cutoff).
            within_cutoff = inter_residue & (atom_distances < cutoff)
            np.minimum.at(
                frame_residue_distances,
                (first_residues[within_cutoff], second_residues[within_cutoff]),
                atom_distances[within_cutoff],
            )

        frame_contacts = frame_residue_distances < cutoff
        np.fill_diagonal(frame_contacts, False)
        contact_counts += frame_contacts
        # frame_residue_distances and atom-level candidates are replaced next
        # iteration; no per-frame distance arrays are written to disk.

    probabilities_percent = (contact_counts.astype(np.float64) / n_frames) * 100.0
    np.fill_diagonal(probabilities_percent, 0.0)

    output_path = output_dir / "residue_contact_probability.csv"
    with output_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["residue_id"] + labels)
        for label, row in zip(labels, probabilities_percent):
            writer.writerow([label] + ["{:.6f}".format(value) for value in row])

    print("Analyzed {} frame(s) from {} DCD file(s).".format(n_frames, len(trajectories)))
    print("Protein residues analyzed: {}".format(n_residues))
    print("Heavy-atom contact cutoff: {} Å (strictly below).".format(cutoff))
    print("Wrote contact probability matrix: {}".format(output_path))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="config.json", help="Path to config.json")
    parser.add_argument(
        "--cutoff",
        type=float,
        default=3.0,
        help="Heavy-atom distance cutoff in Å (default: 3.0)",
    )
    args = parser.parse_args()
    if args.cutoff <= 0:
        parser.error("--cutoff must be greater than zero")
    analyze(args.config, args.cutoff)


if __name__ == "__main__":
    main()
