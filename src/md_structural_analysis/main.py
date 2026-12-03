"""Command-line entry point for the MD simulation analysis package."""

import argparse
import sys


COMMANDS = {
    "configure": "config",
    "rmsd": "trajectory.trajectory_analysis",
    "hbonds": "trajectory.hbond_screening",
    "hbond-count": "trajectory.hbond_count_per_frame",
    "contacts": "trajectory.residue_contact_probability",
    "pca": "trajectory.pca_ca_coordinates",
    "beta-strand-distances": "trajectory.beta_strand_distances",
    "beta-strands-mdtraj": "trajectory.beta_strands_mdtraj",
    "smd-force-displacement": "smd.force_displacement_time",
    "split-topology": "topology.split_protein_topology",
}


def main():
    parser = argparse.ArgumentParser(
        prog="md-sim-analysis",
        description="Analyze molecular-dynamics structures and trajectories.",
    )
    argv = sys.argv[1:]
    if not argv:
        command, remainder = "configure", []
    elif argv[0] in ("-h", "--help"):
        parser.add_argument("command", nargs="?", choices=COMMANDS)
        parser.print_help()
        return
    else:
        command, remainder = argv[0], argv[1:]
        if command not in COMMANDS:
            parser.error("unknown command: {}".format(command))

    module_name = COMMANDS[command]
    module = __import__(
        "{}.{}".format(__package__, module_name), fromlist=["main"]
    )
    sys.argv = ["md-sim-analysis {}".format(command)] + remainder
    module.main()


if __name__ == "__main__":
    main()
