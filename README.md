# MD Structural Analysis

This directory is the self-contained project root for packaging or Git upload.
It contains only the analysis package, its build metadata, and documentation.

Small command-line tools for Amber (`.prmtop` / `.inpcrd`) molecular-dynamics
systems and DCD trajectories. Multiple DCDs are read in the order listed in
the JSON configuration and treated as one trajectory.

## Install

From this directory, install the package and its dependencies in the active
Python environment:

```bash
python -m pip install -e .
```

## Configure inputs

Create a `config.json` interactively:

```bash
md-analysis configure
```

The config stores absolute paths to the `.prmtop`, `.inpcrd`, and one or more
`.dcd` files. Relative paths in an existing config are resolved relative to
that config file. The generated `config.json` is ignored by Git because it
contains machine-specific paths.

## Run analyses

```bash
md-analysis rmsd
md-analysis hbonds
md-analysis contacts
md-analysis pca
md-analysis split-topology
```

The same commands can be run without installing the console entry point by
using `python -m md_structural_analysis`, for example:

```bash
python -m md_structural_analysis pca --config config.json
```

Choose a config file with `--config path/to/config.json`. Tool-specific
options are passed after the command:

```bash
md-analysis hbonds --distance-cutoff 3.5 --angle-cutoff 150
md-analysis contacts --cutoff 3.0
md-analysis split-topology --output-dir protein_topologies
```

The `rmsd` command writes reference RMSD, pairwise RMSD, and C-alpha RMSF
tables. `hbonds` writes protein residue-pair hydrogen-bond occupancy.
`contacts` writes a residue contact-probability matrix. `pca` writes PCA
scores, explained variance, and a PC1-versus-PC2 scatter plot. `split-topology`
writes protein-only Amber topologies for the complex and its two components;
when more than two chains are detected, it asks which chains belong to group 1.

Outputs go to `analysis_output/` by default, except topology splits, which go
to `protein_topologies/`. Both directories are ignored by Git. Raw topology,
coordinate, and trajectory files are also ignored; keep those data outside
the source package when publishing it.

## Requirements

- Python 3.8 or newer
- MDAnalysis
- NumPy
- Matplotlib
- ParmEd (used to write Amber topology files)
