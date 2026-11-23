"""Command-line entry point for the structural-analysis package."""

import argparse
import sys


COMMANDS = {
    "configure": "config",
    "rmsd": "trajectory_analysis",
    "hbonds": "hbond_screening",
    "contacts": "residue_contact_probability",
    "pca": "pca_ca_coordinates",
    "split-topology": "split_protein_topology",
}


def main():
    parser = argparse.ArgumentParser(
        prog="md-analysis",
        description="Analyze Amber molecular-dynamics structures and trajectories.",
    )
    # Preserve the historical behavior of running the config prompt with no
    # arguments, while offering each tool through one package command.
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
    module = __import__("{}.{}".format(__package__, module_name), fromlist=["main"])
    sys.argv = ["md-analysis {}".format(command)] + remainder
    module.main()


if __name__ == "__main__":
    main()
