#!/usr/bin/env python3
"""Count protein hydrogen bonds in each frame listed in config.json.

Create a config with ``md-sim-analysis configure --output config_smd.json``,
then run:

    md-sim-analysis hbond-count --config config_smd.json

The config supplies an Amber topology, conformation file, and one or more DCD
files. Multiple DCDs are analyzed as one continuous trajectory in listed order.
"""

import argparse
import csv
import json
from pathlib import Path

import MDAnalysis as mda
from MDAnalysis.analysis.hydrogenbonds.hbond_analysis import HydrogenBondAnalysis
from MDAnalysis.exceptions import NoDataError
from md_structural_analysis.output_paths import output_path as category_output_path


def read_config(config_file):
    """Read and resolve topology, coordinate, and trajectory paths."""
    config_path = Path(config_file).expanduser().resolve()
    with config_path.open(encoding="utf-8") as handle:
        config = json.load(handle)

    topology_value = config.get("topology", config.get("prmtop"))
    conformation_value = config.get(
        "conformation", config.get("inpcrd", config.get("reference"))
    )
    trajectory_values = config.get(
        "trajectories", config.get("dcd_files", config.get("trajectory"))
    )
    if isinstance(trajectory_values, str):
        trajectory_values = [trajectory_values]
    if not topology_value or not conformation_value or not trajectory_values:
        raise ValueError(
            "Config must specify topology (.prmtop), conformation (.inpcrd), "
            "and at least one trajectory (.dcd)."
        )

    def resolve(value, label):
        path = Path(value).expanduser()
        if not path.is_absolute():
            path = config_path.parent / path
        path = path.resolve()
        if not path.is_file():
            raise FileNotFoundError("{} file not found: {}".format(label, path))
        return path

    topology = resolve(topology_value, "Topology")
    conformation = resolve(conformation_value, "Conformation")
    trajectories = [resolve(value, "Trajectory") for value in trajectory_values]
    return config_path, config, topology, conformation, trajectories


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="config.json", help="Path to config.json")
    parser.add_argument(
        "--distance-cutoff",
        type=float,
        default=3.5,
        help="Donor-acceptor distance cutoff in Å (default: 3.5)",
    )
    parser.add_argument(
        "--angle-cutoff",
        type=float,
        default=150.0,
        help="Donor-hydrogen-acceptor angle cutoff in degrees (default: 150)",
    )
    parser.add_argument(
        "--output",
        help="Output CSV name or path (relative paths go under md_analysis/)",
    )
    args = parser.parse_args()

    if args.distance_cutoff <= 0:
        parser.error("--distance-cutoff must be greater than zero")
    if not 0 <= args.angle_cutoff <= 180:
        parser.error("--angle-cutoff must be between 0 and 180 degrees")

    try:
        config_path, config, topology, conformation, trajectories = read_config(
            args.config
        )

        # Validate/load the reference coordinates separately. They are not
        # appended as a trajectory frame; counts are calculated only for DCDs.
        reference = mda.Universe(str(topology), str(conformation))
        universe = mda.Universe(str(topology), *[str(path) for path in trajectories])
        if len(reference.atoms) != len(universe.atoms):
            raise ValueError(
                "The topology/conformation and topology/trajectory atom counts "
                "do not match."
            )
        if len(universe.trajectory) == 0:
            raise ValueError("The configured DCD files contain no frames.")
        if len(universe.select_atoms("protein")) == 0:
            raise ValueError("No protein atoms were found in the topology.")

        # Protein-only selections exclude water and other non-protein molecules.
        analysis = HydrogenBondAnalysis(
            universe,
            donors_sel="protein and (name N* or name O* or name S*)",
            hydrogens_sel="protein and name H*",
            d_a_cutoff=args.distance_cutoff,
            d_h_a_angle_cutoff=args.angle_cutoff,
        )
        try:
            analysis.acceptors_sel = analysis.guess_acceptors(select="protein")
        except NoDataError:
            # PDB-like topologies may not contain partial charges.
            analysis.acceptors_sel = "protein and name O*"
        analysis.run()

        frame_count = len(universe.trajectory)
        counts = [0] * frame_count
        for hbond in analysis.results.hbonds:
            frame_index = int(hbond[0])
            if 0 <= frame_index < frame_count:
                # Each donor-hydrogen-acceptor event contributes one count.
                counts[frame_index] += 1

        output_path = category_output_path(
            args.output or "hbond_count_per_frame.csv", "trajectory"
        )
        with output_path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(["frame", "hydrogen_bond_count"])
            for frame_index, count in enumerate(counts):
                writer.writerow([frame_index, count])

    except (ValueError, OSError, json.JSONDecodeError) as error:
        parser.error(str(error))

    print("Analyzed {} frame(s) from {} DCD file(s).".format(
        frame_count, len(trajectories)
    ))
    print("D-A cutoff: {} Å".format(args.distance_cutoff))
    print("D-H-A angle cutoff: {} degrees".format(args.angle_cutoff))
    print("Hydrogen bonds per frame: {} to {}".format(min(counts), max(counts)))
    print("Results written to: {}".format(output_path))


if __name__ == "__main__":
    main()
