#!/usr/bin/env python3
"""Identify beta-strand residue runs in a PDB using MDTraj DSSP.

By default only DSSP ``E`` residues (extended beta-ladder strands) are grouped
into strands. Isolated beta-bridge residues (DSSP ``B``) are counted and
reported separately, since they are not extended strand runs and are treated
differently by some DSSP interfaces.

Example:
    python beta_strands_mdtraj.py --pdb protein.pdb
"""

import argparse
import csv
from pathlib import Path

import mdtraj as md
from md_structural_analysis.output_paths import output_path as category_output_path


def decode_code(code):
    if isinstance(code, bytes):
        return code.decode("ascii")
    return str(code)


def find_strands(topology, assignments):
    """Return contiguous runs of E assignments, split at chain/residue gaps."""
    residues = list(topology.residues)
    if len(residues) != len(assignments):
        raise ValueError(
            "MDTraj DSSP output length does not match the PDB residue count."
        )

    strands = []
    current = []
    previous = None

    def finish():
        if current:
            strands.append(list(current))
            current.clear()

    for residue, raw_code in zip(residues, assignments):
        code = decode_code(raw_code)
        if code != "E":
            finish()
            previous = None
            continue

        if previous is not None:
            same_chain = residue.chain.index == previous.chain.index
            seqres = getattr(residue, "resSeq", residue.index + 1)
            prev_seqres = getattr(previous, "resSeq", previous.index + 1)
            no_sequence_gap = seqres <= prev_seqres + 1
            if not same_chain or not no_sequence_gap:
                finish()

        current.append(residue)
        previous = residue

    finish()
    return strands


def residue_label(residue):
    seqres = getattr(residue, "resSeq", residue.index + 1)
    return "{}{}".format(residue.name, seqres)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdb", default="protein.pdb", help="Input PDB (default: protein.pdb)")
    parser.add_argument(
        "--output",
        help="Output CSV (default: <pdb-stem>_mdtraj_beta_strands.csv)",
    )
    args = parser.parse_args()

    pdb_path = Path(args.pdb).expanduser().resolve()
    if not pdb_path.is_file():
        parser.error("PDB file not found: {}".format(pdb_path))

    trajectory = md.load_pdb(str(pdb_path))
    # Full DSSP codes distinguish extended ladder residues (E) from isolated
    # beta bridges (B); E is used here for the strand ranges.
    assignments = md.compute_dssp(trajectory, simplified=False)[0]
    codes = [decode_code(code) for code in assignments]
    strands = find_strands(trajectory.topology, codes)
    bridge_residues = [
        residue for residue, code in zip(trajectory.topology.residues, codes)
        if code == "B"
    ]

    output_path = (
        category_output_path(
            args.output or pdb_path.stem + "_mdtraj_beta_strands.csv",
            "trajectory",
        )
    )
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow([
            "No. of beta strand", "First residue", "Last residue", "Residue count"
        ])
        for number, strand in enumerate(strands, start=1):
            writer.writerow([
                "β{}".format(number),
                residue_label(strand[0]),
                residue_label(strand[-1]),
                len(strand),
            ])

    print("PDB: {}".format(pdb_path))
    print("MDTraj version: {}".format(md.__version__))
    print("DSSP E residues: {}".format(sum(code == "E" for code in codes)))
    print("DSSP isolated B residues: {} (not included in strand runs)".format(len(bridge_residues)))
    if bridge_residues:
        print("Isolated B residues: {}".format(
            ", ".join(residue_label(residue) for residue in bridge_residues)
        ))
    print("Beta-strand runs: {}".format(len(strands)))
    for number, strand in enumerate(strands, start=1):
        print("β{}: {}–{} ({} residues)".format(
            number,
            residue_label(strand[0]),
            residue_label(strand[-1]),
            len(strand),
        ))
    print("Results written to: {}".format(output_path))


if __name__ == "__main__":
    main()
