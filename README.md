# MD Simulation Analysis

Command-line tools for analyzing molecular-dynamics structures and
trajectories. The package includes general trajectory analyses, steered MD
(SMD) force/displacement analysis, and Amber protein-topology splitting.

## Requirements

- Python 3.10 or newer
- MDAnalysis, NumPy, Matplotlib, and ParmEd (installed with the package)
- MDTraj is optional and is used only by the `beta-strands-mdtraj` command

## Install

From the project directory, install the package in editable mode:

```bash
python -m pip install -e .
```

To install the optional MDTraj command as well:

```bash
python -m pip install -e ".[mdtraj]"
```

After installation, use the `md-sim-analysis` command. You can also run the
package with `python -m md_structural_analysis` from the project environment.

## Configure trajectory inputs

Create one config file per set of trajectories. This is useful for keeping
equilibrium and SMD input lists separate:

```bash
md-sim-analysis configure --output config_eq.json
md-sim-analysis configure --output config_smd.json
```

For each config, enter the Amber topology (`.prmtop`), reference coordinates
(`.inpcrd`), and one or more trajectory files (`.dcd`). Enter DCD paths
separated by semicolons, or add them one at a time and press Enter on an empty
line when finished. Each config contains absolute input paths, so it can be
used from another working directory by passing its path with `--config`.

## Commands

### Trajectory analysis

These commands accept a shared config and analyze all DCD files listed in it
as one trajectory:

```bash
md-sim-analysis rmsd --config config_eq.json
md-sim-analysis hbonds --config config_eq.json
md-sim-analysis hbond-count --config config_smd.json
md-sim-analysis contacts --config config_eq.json
md-sim-analysis pca --config config_eq.json
```

- `rmsd`: RMSD of each frame to the reference, pairwise frame RMSD, and
  per-residue C-alpha RMSF.
- `hbonds`: residue-pair hydrogen-bond occurrence across the trajectory.
- `hbond-count`: hydrogen-bond count per frame. Donor–acceptor distance and
  donor–hydrogen–acceptor angle cutoffs can be set on the command line.
- `contacts`: residue-pair contact probabilities; the default distance cutoff
  is 3 Å and can be changed on the command line.
- `pca`: principal component analysis of C-alpha coordinates and a PC1/PC2
  scatter plot. Coordinates are used as provided; the trajectory is not
  aligned by this command.

### Beta-strand analysis

Calculate distances between beta-strand mass centres over a trajectory using
MDAnalysis DSSP by default:

```bash
md-sim-analysis beta-strand-distances \
  --topology system.prmtop \
  --coordinates system.inpcrd \
  --trajectory run1.dcd run2.dcd
```

At startup, enter manual residue ranges as a list such as
`[[2, 5], [18, 25]]`, or press Enter to use DSSP. The command writes a table
of strand-pair distances and a table of strand residue ranges.

For a PDB-based DSSP comparison using MDTraj:

```bash
md-sim-analysis beta-strands-mdtraj --pdb protein.pdb
```

This command requires the optional `mdtraj` dependency.

### Steered MD and topology

Analyze a NAMD SMD config and log to determine the pulling protocol and write
the corresponding force–time or displacement–time data:

```bash
md-sim-analysis smd-force-displacement \
  --config pulling.namd \
  --log pulling.log
```

Split a protein from an Amber topology and coordinate pair:

```bash
md-sim-analysis split-topology --config config_eq.json
```

The topology command writes a protein complex topology and, when applicable,
component topologies. For more than two protein chains, it prompts for the
chain numbers to place in the first group. Use `--help` after any command to
see its available options.

## Output locations

Outputs are placed under the current working directory of the Python process,
not inside the installed package. For example, if a user's script runs from
`my_analysis/`, the outputs go into subfolders of `my_analysis/`:

| Tool folder | Output folder |
| --- | --- |
| `trajectory/` | `md_analysis/` |
| `topology/` | `topology/` |
| `smd/` | `smd_analysis/` |

Folders are created when needed. Relative custom output names stay inside the
corresponding output folder. The SMD force/displacement command names its
files from the input log filename. A Python script can also set the output
location by changing its working directory before calling an analysis.

## Project layout

```text
src/md_structural_analysis/
├── config.py          # Interactive config-file creator
├── main.py            # Command-line command routing
├── output_paths.py    # Shared output-folder rules
├── trajectory/        # RMSD, hydrogen bonds, contacts, PCA, beta strands
├── topology/          # Protein topology splitting
└── smd/               # SMD force/displacement analysis
```

`examples/` contains sample structures, trajectories, and example results.
`tests/` contains small sample structure and trajectory files. Generated
configs and analysis output folders are ignored by Git; see `.gitignore`.
