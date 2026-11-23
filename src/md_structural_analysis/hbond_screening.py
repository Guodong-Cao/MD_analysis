#!/usr/bin/env python
"""Count protein residue-pair hydrogen bonds across configured DCD trajectories.

Run ``python config.py`` (or ``python main.py``) to create config.json, then
run ``python hbond_screening.py``. The output is written to
``analysis_output/hbond_residue_pair_occurrence.csv`` by default.
"""

import argparse
import csv
import json
from pathlib import Path

import MDAnalysis as mda
from MDAnalysis.analysis.hydrogenbonds.hbond_analysis import HydrogenBondAnalysis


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
    args = parser.parse_args()
    if args.distance_cutoff <= 0:
        parser.error("--distance-cutoff must be greater than zero")
    if not 0 <= args.angle_cutoff <= 180:
        parser.error("--angle-cutoff must be between 0 and 180 degrees")

    config_path, topology, conformation, trajectories, config = load_config(args.config)
    output_dir = Path(config.get("output_dir", "analysis_output")).expanduser()
    if not output_dir.is_absolute():
        output_dir = config_path.parent / output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    # The inpcrd supplies the same reference coordinates as the companion
    # trajectory analysis; H-bond occupancy itself is evaluated on the DCDs.
    universe = mda.Universe(str(topology), *[str(path) for path in trajectories])
    protein_indices = set(universe.select_atoms("protein").indices.tolist())
    if not protein_indices:
        raise ValueError("No protein atoms were found in the topology.")

    # Restrict donor and hydrogen candidates to protein atoms. MDAnalysis uses
    # topology charges to identify chemically valid protein acceptors. Limiting
    # the search to protein atoms also avoids spending time on solvent bonds.
    analysis = HydrogenBondAnalysis(
        universe,
        donors_sel="protein and (name N* or name O* or name S*)",
        hydrogens_sel="protein and name H*",
        d_a_cutoff=args.distance_cutoff,
        d_h_a_angle_cutoff=args.angle_cutoff,
    )
    analysis.acceptors_sel = analysis.guess_acceptors(select="protein")
    analysis.run()
    hbonds = analysis.results.hbonds
    n_frames = len(universe.trajectory)
    if n_frames == 0:
        raise ValueError("The configured trajectories contain no frames.")

    # Count each residue pair once per frame, even when multiple donor-H-acceptor
    # combinations connect that pair in the same frame.
    frame_pairs = [set() for _ in range(n_frames)]
    for row in hbonds:
        frame = int(row[0])
        donor_index = int(row[1])
        acceptor_index = int(row[3])
        if donor_index not in protein_indices or acceptor_index not in protein_indices:
            continue

        donor = universe.atoms[donor_index]
        acceptor = universe.atoms[acceptor_index]
        donor_residue = donor.residue
        acceptor_residue = acceptor.residue

        # Keep identity unambiguous when resid values repeat across segments.
        residue_a = (
            str(donor_residue.segid), int(donor_residue.resid), str(donor_residue.resname)
        )
        residue_b = (
            str(acceptor_residue.segid), int(acceptor_residue.resid), str(acceptor_residue.resname)
        )
        if residue_b < residue_a:
            residue_a, residue_b = residue_b, residue_a
        frame_pairs[frame].add((residue_a, residue_b))

    occurrence = {}
    for pairs in frame_pairs:
        for pair in pairs:
            occurrence[pair] = occurrence.get(pair, 0) + 1

    output_path = output_dir / "hbond_residue_pair_occurrence.csv"
    with output_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow([
            "segid_1", "resid_1", "resname_1",
            "segid_2", "resid_2", "resname_2",
            "frames_present", "total_frames", "occupancy_fraction", "occupancy_percent",
        ])
        for (residue_a, residue_b), count in sorted(occurrence.items()):
            fraction = count / n_frames
            writer.writerow([
                *residue_a, *residue_b, count, n_frames,
                "{:.8f}".format(fraction), "{:.3f}".format(fraction * 100.0),
            ])

    print("Analyzed {} frame(s) from {} DCD file(s).".format(n_frames, len(trajectories)))
    print(
        "Cutoffs: donor-acceptor {} Å; donor-hydrogen-acceptor {}°.".format(
            args.distance_cutoff, args.angle_cutoff
        )
    )
    print("Found {} protein residue pair(s) with hydrogen bonds.".format(len(occurrence)))
    print("Results written to: {}".format(output_path))


if __name__ == "__main__":
    main()
