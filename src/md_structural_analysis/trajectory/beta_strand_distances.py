#!/usr/bin/env python3
"""Calculate frame-by-frame distances between DSSP beta-strand mass centres.

Choose one structure input form:

  PDB:                 --pdb protein.pdb
  topology + coords:   --topology system.prmtop --coordinates system.inpcrd

Then provide one or more DCD files, for example:

  python beta_strand_distances.py --topology system.prmtop \
      --coordinates system.inpcrd --trajectory run.dcd

At startup, enter optional inclusive residue-ID ranges such as
``[[2, 5], [18, 25], [29, 34]]`` to define strands manually. Press Enter to
identify strands with MDAnalysis DSSP instead. The script follows the chosen
residues through the trajectory and writes pairwise strand mass-centre
distances for every frame, including frame 0.
"""

import argparse
import ast
import csv
from itertools import combinations
from pathlib import Path

import MDAnalysis as mda
import numpy as np
from md_structural_analysis.output_paths import output_path as category_output_path


def residue_key(residue):
    """Identity fields used to confirm reference and trajectory residue order."""
    return (
        str(getattr(residue, "segid", "")),
        str(getattr(residue, "chainID", "")),
        int(residue.resid),
        str(residue.resname),
    )


def identify_beta_strands(structure):
    """Run MDAnalysis DSSP and return contiguous beta-strand residue indices."""
    try:
        from MDAnalysis.analysis.dssp import DSSP
    except ImportError as error:
        raise RuntimeError(
            "MDAnalysis DSSP is unavailable. It was added in MDAnalysis 2.8; "
            "upgrade MDAnalysis to version 2.8 or newer."
        ) from error

    protein_residues = structure.select_atoms("protein").residues
    if len(protein_residues) < 6:
        raise ValueError("DSSP requires at least six protein residues.")

    assignment = DSSP(structure).run().results.dssp[0]
    if len(assignment) != len(protein_residues):
        raise ValueError(
            "DSSP assignments could not be mapped to the protein residues."
        )

    strands = []
    current = []
    previous = None

    def finish_strand():
        if current:
            strands.append(list(current))
            current.clear()

    for residue_index, (residue, code) in enumerate(zip(protein_residues, assignment)):
        if str(code) != "E":
            finish_strand()
            previous = None
            continue

        if previous is not None:
            same_chain = (
                str(getattr(previous, "segid", "")) == str(getattr(residue, "segid", ""))
                and str(getattr(previous, "chainID", "")) == str(getattr(residue, "chainID", ""))
            )
            # Do not join separate sequence segments across missing residue IDs.
            adjacent_residues = int(residue.resid) <= int(previous.resid) + 1
            if not same_chain or not adjacent_residues:
                finish_strand()

        current.append(residue_index)
        previous = residue

    finish_strand()
    return strands, protein_residues


def parse_manual_strands(text, protein_residues):
    """Validate inclusive residue-ID ranges and convert them to local indices."""
    try:
        ranges = ast.literal_eval(text)
    except (ValueError, SyntaxError) as error:
        raise ValueError(
            "Use a Python list of residue-ID pairs, e.g. [[2, 5], [18, 25]]."
        ) from error

    if not isinstance(ranges, list) or not ranges:
        raise ValueError("The strand input must be a non-empty 2D list of pairs.")

    residue_count = len(protein_residues)
    strands = []
    previous_end = None
    for pair_number, pair in enumerate(ranges, start=1):
        if not isinstance(pair, list) or len(pair) != 2:
            raise ValueError(
                "Entry {} must be a 2-element list, e.g. [2, 5].".format(pair_number)
            )
        if any(isinstance(value, bool) or not isinstance(value, int) for value in pair):
            raise ValueError("Residue IDs must be integers.")

        start, end = pair
        if start < 0:
            raise ValueError("Residue IDs cannot be below 0.")
        if end > residue_count:
            raise ValueError(
                "Residue ID {} exceeds the protein residue count ({}).".format(
                    end, residue_count
                )
            )
        if start > end:
            raise ValueError(
                "Range {} is reversed: {} is greater than {}.".format(
                    pair_number, start, end
                )
            )
        if previous_end is not None and start < previous_end:
            raise ValueError(
                "Ranges must be in ascending order: range {} starts at {} "
                "before the previous range ends at {}.".format(
                    pair_number, start, previous_end
                )
            )

        indices = []
        for resid in range(start, end + 1):
            matches = [
                index for index, residue in enumerate(protein_residues)
                if int(residue.resid) == resid
            ]
            if not matches:
                raise ValueError(
                    "Residue ID {} in range {} is not present in the protein.".format(
                        resid, pair_number
                    )
                )
            if len(matches) > 1:
                raise ValueError(
                    "Residue ID {} occurs more than once (likely across chains); "
                    "manual ranges require unique residue IDs.".format(resid)
                )
            indices.append(matches[0])

        chain_keys = {
            (
                str(getattr(protein_residues[index], "segid", "")),
                str(getattr(protein_residues[index], "chainID", "")),
            )
            for index in indices
        }
        if len(chain_keys) > 1:
            raise ValueError("Each strand range must belong to a single chain.")

        strands.append(indices)
        previous_end = end

    return strands


def describe_strand(number, residue_indices, residues):
    members = [residues[int(index)] for index in residue_indices]
    first, last = members[0], members[-1]
    chain = str(getattr(first, "chainID", "")).strip() or str(
        getattr(first, "segid", "")
    ).strip() or "?"
    return "β{}: chain {}, {}{}–{}{} ({} residues)".format(
        number,
        chain,
        first.resname,
        first.resid,
        last.resname,
        last.resid,
        len(members),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--pdb", help="Protein PDB file")
    source.add_argument("--topology", help="Topology file, e.g. .prmtop")
    parser.add_argument(
        "--coordinates",
        help="Coordinate/reference file paired with --topology, e.g. .inpcrd",
    )
    parser.add_argument(
        "--trajectory", nargs="+", required=True, help="One or more DCD trajectory files"
    )
    parser.add_argument(
        "--output",
        default="beta_strand_pair_distances.csv",
        help="Output CSV path (default: beta_strand_pair_distances.csv)",
    )
    parser.add_argument(
        "--strand-output",
        help=(
            "Output CSV for strand residue ranges (default: a sibling file "
            "named <distance-output-stem>_strands.csv)"
        ),
    )
    args = parser.parse_args()

    if args.topology and not args.coordinates:
        parser.error("--coordinates is required when --topology is used")
    if args.pdb and args.coordinates:
        parser.error("--coordinates is only used together with --topology")

    structure_path = Path(args.pdb or args.topology).expanduser().resolve()
    coordinate_path = (
        Path(args.coordinates).expanduser().resolve() if args.coordinates else None
    )
    trajectory_paths = [Path(path).expanduser().resolve() for path in args.trajectory]
    for path in [structure_path, *([coordinate_path] if coordinate_path else []), *trajectory_paths]:
        if not path.is_file():
            parser.error("Input file not found: {}".format(path))

    if args.pdb:
        structure = mda.Universe(str(structure_path))
        trajectory = mda.Universe(str(structure_path), *[str(p) for p in trajectory_paths])
    else:
        structure = mda.Universe(str(structure_path), str(coordinate_path))
        trajectory = mda.Universe(str(structure_path), *[str(p) for p in trajectory_paths])

    reference_residues = structure.select_atoms("protein").residues
    try:
        manual_input = input(
            "Enter beta-strand residue ID ranges as [[first, last], ...] "
            "(e.g. [[2, 5], [18, 25], [29, 34]]) or press Enter for DSSP: "
        ).strip()
    except EOFError:
        manual_input = ""
    if manual_input:
        try:
            strands = parse_manual_strands(manual_input, reference_residues)
        except ValueError as error:
            parser.error(str(error))
        strand_source = "manual residue ranges"
    else:
        strands, reference_residues = identify_beta_strands(structure)
        strand_source = "MDAnalysis DSSP"

    if not strands:
        raise ValueError("No beta strands were supplied or identified by DSSP.")

    trajectory_protein_residues = trajectory.select_atoms("protein").residues
    reference_keys = [residue_key(residue) for residue in reference_residues]
    trajectory_keys = [residue_key(residue) for residue in trajectory_protein_residues]
    if reference_keys != trajectory_keys:
        raise ValueError(
            "The protein residues in the reference structure and DCD topology "
            "do not match in identity and order."
        )

    print("Beta strands from {}: {}".format(strand_source, len(strands)))
    for index, strand in enumerate(strands, start=1):
        print(describe_strand(index, strand, reference_residues))

    # Map the DSSP residue indices onto the matching DCD topology and collect
    # the atom indices that contribute to each strand's mass centre.
    strand_atom_indices = []
    for strand in strands:
        resindices = {
            int(trajectory_protein_residues[int(index)].ix) for index in strand
        }
        atom_indices = np.flatnonzero(np.isin(trajectory.atoms.resindices, list(resindices)))
        if len(atom_indices) == 0:
            raise ValueError("A beta strand mapped to no trajectory atoms.")
        strand_atom_indices.append(atom_indices)

    strand_pairs = list(combinations(range(len(strands)), 2))
    headers = [
        "dist(β{}-β{})_A".format(first + 1, second + 1)
        for first, second in strand_pairs
    ]
    output_path = category_output_path(args.output, "trajectory")

    strand_output_path = (
        category_output_path(args.strand_output, "trajectory")
        if args.strand_output
        else output_path.with_name(output_path.stem + "_strands.csv")
    )
    strand_output_path.parent.mkdir(parents=True, exist_ok=True)

    def residue_label(residue):
        return "{}{}".format(residue.resname, residue.resid)

    with strand_output_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["No. of beta strand", "First residue", "Last residue"])
        for strand_number, strand in enumerate(strands, start=1):
            first_residue = reference_residues[int(strand[0])]
            last_residue = reference_residues[int(strand[-1])]
            writer.writerow([
                "β{}".format(strand_number),
                residue_label(first_residue),
                residue_label(last_residue),
            ])

    with output_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["frame"] + headers)
        for frame_index, timestep in enumerate(trajectory.trajectory):
            centers = []
            for atom_indices in strand_atom_indices:
                centers.append(
                    trajectory.atoms[atom_indices].center_of_mass(unwrap=False)
                )
            distances = [
                float(np.linalg.norm(centers[first] - centers[second]))
                for first, second in strand_pairs
            ]
            writer.writerow([frame_index] + distances)

    print("Analyzed {} trajectory frame(s).".format(len(trajectory.trajectory)))
    print("Distance columns: {}".format(len(headers)))
    print("Results written to: {}".format(output_path))
    print("Strand residue ranges written to: {}".format(strand_output_path))


if __name__ == "__main__":
    main()
