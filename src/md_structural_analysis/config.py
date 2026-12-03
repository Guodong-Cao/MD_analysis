#!/usr/bin/env python
# coding: utf-8

from dataclasses import dataclass
import argparse
import json
from pathlib import Path


CONFORMATION_FILE = ""
TOPOLOGY_FILE = ""

TRAJECTORY_FILES = [
    # "/path/to/replica1.dcd",
    # "/path/to/replica2.dcd",
]

DEFAULT_CONFIG_NAME = "config.json"


@dataclass(frozen=True)
class Config:
    conformation: Path
    topology: Path
    trajectories: tuple


def save_config(config, output_path=DEFAULT_CONFIG_NAME):
    """Write topology, conformation, and trajectory paths to JSON."""
    output_path = Path(output_path).expanduser().resolve()
    data = {
        "conformation": str(config.conformation),
        "topology": str(config.topology),
        "trajectories": [str(path) for path in config.trajectories],
    }
    output_path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    return output_path


def _clean_path_string(value):
    return value.strip().strip("\"'")


def _validate_file(path_str, expected_extension):
    cleaned = _clean_path_string(path_str)

    if not cleaned:
        raise ValueError("A file path is required.")

    path = Path(cleaned).expanduser().resolve()

    if not path.is_file():
        raise ValueError("File not found: {}".format(path))

    if path.suffix.lower() != expected_extension.lower():
        raise ValueError(
            "Expected a {} file, got: {}".format(
                expected_extension, path.name
            )
        )

    return path


def _ask_file(prompt, expected_extension):
    while True:
        entered = input(prompt)
        try:
            return _validate_file(entered, expected_extension)
        except ValueError as error:
            print("Error:", error)


def _ask_trajectories():
    trajectories = []

    print("\nEnter the trajectory (.dcd) file locations.")
    print("You may enter:")
    print("  - one file path at a time")
    print("  - or multiple file paths separated by semicolons (;)")
    print("Press Enter on an empty line when finished.\n")

    while True:
        entered = input("DCD path(s): ").strip()

        if not entered:
            if trajectories:
                return trajectories
            print("Please provide at least one .dcd file.")
            continue

        entries = [
            item.strip()
            for item in entered.split(";")
            if item.strip()
        ]

        for item in entries:
            try:
                path = _validate_file(item, ".dcd")
            except ValueError as error:
                print("Skipped:", error)
                continue

            if path in trajectories:
                print("Skipped duplicate:", path)
                continue

            trajectories.append(path)
            print("Added:", path)


def get_config():
    if CONFORMATION_FILE:
        conformation = _validate_file(CONFORMATION_FILE, ".inpcrd")
    else:
        conformation = _ask_file(
            "Enter conformation/reference file (.inpcrd): ",
            ".inpcrd",
        )

    if TOPOLOGY_FILE:
        topology = _validate_file(TOPOLOGY_FILE, ".prmtop")
    else:
        topology = _ask_file(
            "Enter topology file (.prmtop): ",
            ".prmtop",
        )

    if TRAJECTORY_FILES:
        trajectories = []
        seen = set()

        for item in TRAJECTORY_FILES:
            path = _validate_file(item, ".dcd")
            if path not in seen:
                trajectories.append(path)
                seen.add(path)
    else:
        trajectories = _ask_trajectories()

    return Config(
        conformation=conformation,
        topology=topology,
        trajectories=tuple(trajectories),
    )


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Create a JSON config for one MD trajectory set. Create separate "
            "configs for equilibrium and SMD trajectories."
        )
    )
    parser.add_argument(
        "--output",
        default=DEFAULT_CONFIG_NAME,
        help="Config filename (default: config.json; e.g. config_eq.json)",
    )
    args = parser.parse_args()

    config = get_config()
    output_path = save_config(config, args.output)

    print("\nLoaded configuration:")
    print("  Conformation :", config.conformation)
    print("  Topology     :", config.topology)
    print("  Trajectories :")
    for traj in config.trajectories:
        print("    -", traj)
    print("  Saved to      :", output_path)


if __name__ == "__main__":
    main()

