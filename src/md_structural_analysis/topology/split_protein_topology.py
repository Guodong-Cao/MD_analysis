#!/usr/bin/env python
"""Write Amber topologies for a protein complex and two protein components.

The script reads ``topology`` and ``conformation`` from the selected JSON
config (the keys written by the shared config creator). It identifies protein
chains from peptide C--N bonds.
For more than two chains, use ``--group1 1,2`` or answer the interactive prompt;
all unlisted chains make up group 2.
"""

import argparse
import copy
import json
from pathlib import Path

import MDAnalysis as mda
from md_structural_analysis.output_paths import output_dir as category_output_dir
import parmed


def read_inputs(config_path):
    config_path = Path(config_path).expanduser().resolve()
    with config_path.open(encoding="utf-8") as handle:
        config = json.load(handle)

    topology = config.get("topology", config.get("prmtop"))
    coordinates = config.get(
        "conformation", config.get("inpcrd", config.get("reference"))
    )
    if not topology or not coordinates:
        raise ValueError(
            "Config must specify topology (.prmtop) and conformation (.inpcrd)."
        )

    def resolve(value):
        path = Path(value).expanduser()
        return path.resolve() if path.is_absolute() else (config_path.parent / path).resolve()

    topology, coordinates = resolve(topology), resolve(coordinates)
    for path in (topology, coordinates):
        if not path.is_file():
            raise FileNotFoundError("Input file not found: {}".format(path))
    return config_path, topology, coordinates, config


def find_protein_chains(universe):
    """Return protein residue-index groups connected by peptide C--N bonds."""
    protein = universe.select_atoms("protein")
    if not len(protein):
        raise ValueError("No protein atoms were found in the topology.")

    residue_indices = sorted(set(int(i) for i in protein.resindices))
    parent = {resindex: resindex for resindex in residue_indices}

    def root(index):
        while parent[index] != index:
            parent[index] = parent[parent[index]]
            index = parent[index]
        return index

    def union(first, second):
        first_root, second_root = root(first), root(second)
        if first_root != second_root:
            parent[second_root] = first_root

    protein_indices = set(int(i) for i in protein.indices)
    atom_names = universe.atoms.names
    peptide_bonds = 0
    for atom_a, atom_b in universe.bonds.indices:
        atom_a, atom_b = int(atom_a), int(atom_b)
        if atom_a not in protein_indices or atom_b not in protein_indices:
            continue
        residue_a = int(universe.atoms[atom_a].resindex)
        residue_b = int(universe.atoms[atom_b].resindex)
        if residue_a == residue_b:
            continue
        names = {str(atom_names[atom_a]).upper(), str(atom_names[atom_b]).upper()}
        if names == {"C", "N"}:
            union(residue_a, residue_b)
            peptide_bonds += 1

    if len(residue_indices) > 1 and peptide_bonds == 0:
        raise ValueError(
            "No inter-residue peptide C--N bonds were found. Cannot reliably "
            "infer chain boundaries from this topology."
        )

    groups = {}
    for resindex in residue_indices:
        groups.setdefault(root(resindex), []).append(resindex)
    chains = sorted(groups.values(), key=lambda group: min(group))

    # Report residue identities in each detected chain for easy confirmation.
    summaries = []
    for number, group in enumerate(chains, start=1):
        residues = [universe.residues[index] for index in group]
        summaries.append((number, group, residues))
    return summaries, protein_indices


def parse_group1(value, n_chains):
    cleaned = value.strip().strip("{}").replace(" ", "")
    try:
        numbers = [int(item) for item in cleaned.split(",") if item]
    except ValueError as error:
        raise ValueError("Enter chain numbers separated by commas, e.g. 1,2.") from error
    if not numbers:
        raise ValueError("Group 1 must include at least one chain.")
    if len(set(numbers)) != len(numbers):
        raise ValueError("A chain number was entered more than once.")
    invalid = [number for number in numbers if number < 1 or number > n_chains]
    if invalid:
        raise ValueError("Invalid chain number(s): {}".format(invalid))
    if len(numbers) == n_chains:
        raise ValueError("Group 2 would be empty; leave at least one chain for group 2.")
    return set(numbers)


def write_prmtop(source, included_atom_indices, output_path):
    # ParmEd preserves Amber force-field terms while pruning atoms and any
    # bonded terms that refer to removed atoms.
    structure = copy.deepcopy(source)
    keep = set(included_atom_indices)
    delete_mask = [index not in keep for index in range(len(structure.atoms))]
    structure.strip(delete_mask)
    if not structure.atoms:
        raise ValueError("Refusing to write an empty topology: {}".format(output_path))
    structure.save(str(output_path), format="amber", overwrite=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="config.json", help="Path to config.json")
    parser.add_argument(
        "--group1",
        help="For more than two chains, comma-separated chain numbers in group 1 (e.g. 1,2)",
    )
    parser.add_argument(
        "--output-dir",
        help="Subfolder under the project topology/ output folder",
    )
    args = parser.parse_args()

    config_path, topology_path, coordinate_path, config = read_inputs(args.config)
    universe = mda.Universe(str(topology_path), str(coordinate_path))
    chains, protein_atom_indices = find_protein_chains(universe)

    print("Detected {} protein chain(s):".format(len(chains)))
    for number, _, residues in chains:
        first, last = residues[0], residues[-1]
        print(
            "  {}: {} residues, {} {} to {} {}".format(
                number, len(residues), first.resname, first.resid, last.resname, last.resid
            )
        )

    if len(chains) == 1:
        print("Only one protein chain was found; no files were written.")
        return

    if len(chains) == 2:
        group1 = {1}
        group2 = {2}
        group_names = ("chain_1", "chain_2")
    else:
        entered = args.group1
        while entered is None:
            entered = input(
                "Enter all chain numbers for group 1 (e.g. {1, 2}); "
                "the remaining chains form group 2: "
            )
            try:
                group1 = parse_group1(entered, len(chains))
            except ValueError as error:
                print("Error:", error)
                entered = None
        if args.group1 is not None:
            group1 = parse_group1(args.group1, len(chains))
        group2 = set(range(1, len(chains) + 1)) - group1
        group_names = ("group_1", "group_2")

    group_residues = []
    for group_number in (group1, group2):
        group_residues.append(
            {resindex for number, resindices, _ in chains if number in group_number for resindex in resindices}
        )

    atoms_by_residue = {}
    for atom in universe.atoms:
        if int(atom.index) in protein_atom_indices:
            atoms_by_residue.setdefault(int(atom.resindex), []).append(int(atom.index))
    group_atoms = [
        {atom for resindex in residue_set for atom in atoms_by_residue.get(resindex, [])}
        for residue_set in group_residues
    ]
    if group_atoms[0] & group_atoms[1]:
        raise RuntimeError("The two requested groups overlap.")

    # Check that ParmEd and MDAnalysis read the same atom ordering/count before
    # applying the MDAnalysis-derived atom indices to the Amber topology.
    source = parmed.load_file(str(topology_path), xyz=str(coordinate_path))
    if len(source.atoms) != len(universe.atoms):
        raise ValueError(
            "MDAnalysis and ParmEd read different atom counts ({} vs {}). "
            "Cannot safely map protein atoms to the Amber topology.".format(
                len(universe.atoms), len(source.atoms)
            )
        )

    base_output_dir = category_output_dir("topology")
    output_dir = Path(args.output_dir).expanduser() if args.output_dir else Path()
    if output_dir.is_absolute():
        output_dir = Path(output_dir.name)
    output_dir = (base_output_dir / output_dir).resolve()
    if not output_dir.is_relative_to(base_output_dir.resolve()):
        parser.error("--output-dir must stay inside the project's topology/ folder")
    output_dir.mkdir(parents=True, exist_ok=True)

    complex_path = output_dir / "protein_complex.prmtop"
    write_prmtop(source, protein_atom_indices, complex_path)
    for atom_indices, name in zip(group_atoms, group_names):
        output_path = output_dir / "protein_{}.prmtop".format(name)
        write_prmtop(source, atom_indices, output_path)

    print("Wrote protein-only Amber topologies to {}".format(output_dir))
    print("  {}".format(complex_path.name))
    for name in group_names:
        print("  protein_{}.prmtop".format(name))


if __name__ == "__main__":
    main()
