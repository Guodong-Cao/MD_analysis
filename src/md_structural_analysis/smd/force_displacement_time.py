
#!/usr/bin/env python3

"""
Analyse NAMD 2.14 SMD simulations.

Constant-velocity:
    Extracts the SMD force components from NAMD log records,
    projects the force onto SMDDir, and plots force vs time.

Constant-force:
    Extracts the pulled-group COM coordinates from SMD log records,
    projects displacement onto SMDDir, and plots displacement vs time.

Important:
    NAMD's built-in SMD is a constant-velocity moving harmonic restraint.
    A constant-force protocol must be explicitly identified or selected.
    Its log must contain SMD coordinate records for this script to work.
"""

import argparse
import csv
import math
import re
import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from md_structural_analysis.output_paths import output_dir as category_output_dir


def read_namd_config(filename):
    """Read simple NAMD configuration assignments."""
    params = {}

    with open(filename, "r") as f:
        for line in f:
            # Remove comments
            line = line.split("#", 1)[0].strip()

            if not line:
                continue

            parts = line.split(None, 1)

            if len(parts) != 2:
                continue

            key, value = parts
            params[key.lower()] = value.strip().strip('"').strip("'")

    return params


def get_float(params, key, default=None):
    value = params.get(key.lower())

    if value is None:
        return default

    try:
        return float(value.split()[0])
    except ValueError:
        return default


def get_vector(params, key):
    value = params.get(key.lower())

    if value is None:
        return None

    # Accept vectors separated by spaces or commas
    values = re.split(r"[\s,]+", value.strip())

    try:
        vector = np.array([float(x) for x in values if x])
    except ValueError:
        return None

    if len(vector) != 3:
        return None

    norm = np.linalg.norm(vector)

    if norm == 0:
        return None

    return vector / norm


def get_vector_from_log(log_file, label="SMD DIRECTION"):
    """Read a resolved vector from a NAMD information line in the log."""
    pattern = re.compile(
        re.escape(label) + r"\s+([-+0-9.eE]+)\s+([-+0-9.eE]+)\s+([-+0-9.eE]+)",
        re.IGNORECASE,
    )
    with open(log_file, "r", errors="replace") as stream:
        for line in stream:
            match = pattern.search(line)
            if match:
                vector = np.asarray([float(value) for value in match.groups()], dtype=float)
                norm = np.linalg.norm(vector)
                if norm > 0:
                    return vector / norm
    return None


def determine_protocol(params, requested_mode):
    """
    Determine the pulling protocol.

    Automatic detection:
      SMD on + nonzero SMDVel -> constant velocity.

    Constant force is not a standard built-in NAMD SMD mode.
    It must be explicitly declared or selected manually.
    """

    if requested_mode != "auto":
        return requested_mode

    declared_mode = (
        params.get("smdmode")
        or params.get("smdprotocol")
        or params.get("pullingmode")
    )

    if declared_mode:
        mode = declared_mode.lower().replace("_", "-").replace(" ", "-")

        if mode in ("constant-force", "constantforce", "force"):
            return "constant-force"

        if mode in ("constant-velocity", "constantvelocity", "velocity"):
            return "constant-velocity"

    smd_on = params.get("smd", "off").lower() == "on"
    smd_vel = get_float(params, "smdvel")

    if smd_on and smd_vel is not None and abs(smd_vel) > 0:
        return "constant-velocity"

    if smd_on and smd_vel is None:
        raise ValueError(
            "SMD is on, but SMDVel could not be read. "
            "Check the SMDVel value in your .namd file."
        )

    raise ValueError(
        "The pulling protocol cannot be identified automatically.\n"
        "NAMD's built-in SMD is constant velocity, not constant force.\n"
        "If you used a custom constant-force method, run with "
        "--mode constant-force."
    )


def extract_smd_records(log_file):
    """
    Extract records of the form:

    SMD timestep x y z Fx Fy Fz

    Coordinates are in Angstroms.
    Forces are in pN.
    """

    records = []

    with open(log_file, "r", errors="replace") as f:
        for line in f:
            stripped = line.strip()

            if not stripped.startswith("SMD"):
                continue

            parts = stripped.split()

            if len(parts) < 8:
                continue

            try:
                values = [float(x) for x in parts[1:8]]
            except ValueError:
                continue

            step, x, y, z, fx, fy, fz = values

            records.append({
                "step": step,
                "x": x,
                "y": y,
                "z": z,
                "fx": fx,
                "fy": fy,
                "fz": fz,
            })

    if not records:
        raise ValueError(
            "No valid SMD records were found in the log file.\n"
            "Expected records beginning with: SMD timestep x y z Fx Fy Fz"
        )

    return records


def analyse(config_file, log_file, mode="auto"):

    params = read_namd_config(config_file)

    # Determine pulling protocol
    protocol = determine_protocol(params, mode)

    print("\n========== NAMD SMD ANALYSIS ==========")
    print("Protocol:", protocol)

    # Read simulation timestep
    timestep_fs = get_float(params, "timestep")

    if timestep_fs is None or timestep_fs <= 0:
        raise ValueError(
            "Could not read a valid timestep from the .namd file."
        )

    # Read pulling direction
    direction = get_vector(params, "smddir")
    if direction is None:
        # NAMD configurations often source Tcl variables for SMDDir. In that
        # case NAMD prints the resolved vector as "Info: SMD DIRECTION ...".
        direction = get_vector_from_log(log_file)

    if direction is None:
        raise ValueError(
            "Could not read a valid three-component SMDDir."
        )

    # Other SMD parameters
    smd_velocity = get_float(params, "smdvel")
    smd_k = get_float(params, "smdk")
    output_freq = get_float(params, "smdoutputfreq", 1)

    print(f"Timestep: {timestep_fs} fs")
    print(f"SMD direction (normalised): {direction}")
    print(f"SMD velocity: {smd_velocity}")
    print(f"SMD spring constant: {smd_k}")
    print(f"SMD output frequency: {output_freq}")

    # Extract log data
    records = extract_smd_records(log_file)

    steps = np.array([r["step"] for r in records])

    # Elapsed time in ps, relative to first SMD record
    time_ps = (steps - steps[0]) * timestep_fs / 1000.0

    positions = np.array([
        [r["x"], r["y"], r["z"]] for r in records
    ])

    forces = np.array([
        [r["fx"], r["fy"], r["fz"]] for r in records
    ])

    # Project force onto the pulling direction
    force_parallel = forces @ direction

    # Project COM displacement onto pulling direction
    displacement_vector = positions - positions[0]
    displacement = displacement_vector @ direction

    # Save extracted data
    output_dir = category_output_dir("smd")
    output_csv = output_dir / (Path(log_file).stem + ".smd_analysis.csv")

    with open(output_csv, "w", newline="") as f:
        writer = csv.writer(f)

        writer.writerow([
            "Step",
            "Time_ps",
            "COM_x_A",
            "COM_y_A",
            "COM_z_A",
            "Force_x_pN",
            "Force_y_pN",
            "Force_z_pN",
            "Force_parallel_pN",
            "Displacement_parallel_A",
        ])

        for i in range(len(steps)):
            writer.writerow([
                steps[i],
                time_ps[i],
                *positions[i],
                *forces[i],
                force_parallel[i],
                displacement[i],
            ])

    print(f"\nExtracted {len(records)} SMD records.")
    print("CSV saved:", output_csv)

    # Plot the appropriate curve
    if protocol == "constant-velocity":

        plt.figure(figsize=(8, 5))
        plt.plot(time_ps, force_parallel, linewidth=1.2)

        plt.xlabel("Time (ps)")
        plt.ylabel("Force along SMDDir (pN)")
        plt.title("Constant-velocity SMD: Force vs Time")
        plt.grid(alpha=0.3)

        output_plot = output_dir / (Path(log_file).stem + ".force_time.png")

    elif protocol == "constant-force":

        plt.figure(figsize=(8, 5))
        plt.plot(time_ps, displacement, linewidth=1.2)

        plt.xlabel("Time (ps)")
        plt.ylabel("COM displacement along SMDDir (Å)")
        plt.title("Constant-force SMD: Displacement vs Time")
        plt.grid(alpha=0.3)

        output_plot = output_dir / (Path(log_file).stem + ".displacement_time.png")

    plt.tight_layout()
    plt.savefig(output_plot, dpi=300)
    plt.show()

    print("Plot saved:", output_plot)

    print("\n========== ANALYSIS COMPLETE ==========")


def main():

    parser = argparse.ArgumentParser(
        description="Analyse NAMD SMD simulation data."
    )

    parser.add_argument(
        "-c", "--config",
        required=True,
        help="NAMD .namd configuration file"
    )

    parser.add_argument(
        "-l", "--log",
        required=True,
        help="NAMD .log output file"
    )

    parser.add_argument(
        "--mode",
        choices=["auto", "constant-velocity", "constant-force"],
        default="auto",
        help="Pulling protocol (default: automatic detection)"
    )

    args = parser.parse_args()

    try:
        analyse(args.config, args.log, args.mode)
    except Exception as error:
        print("\nERROR:", error)
        sys.exit(1)


if __name__ == "__main__":
    main()
