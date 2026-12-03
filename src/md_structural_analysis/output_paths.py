"""Stable output locations for the command line analysis tools."""

from pathlib import Path

_OUTPUT_FOLDERS = {
    "trajectory": "md_analysis",
    "topology": "topology",
    "smd": "smd_analysis",
}


def output_dir(category):
    """Return (and create) a category output folder under the caller's cwd."""
    try:
        folder_name = _OUTPUT_FOLDERS[category]
    except KeyError as error:
        raise ValueError("Unknown output category: {}".format(category)) from error
    path = Path.cwd() / folder_name
    path.mkdir(parents=True, exist_ok=True)
    return path


def output_path(path, category):
    """Resolve an output path inside its category folder.

    Absolute output arguments are treated as filenames; the fixed category
    folder remains the destination.
    """
    path = Path(path).expanduser()
    base = output_dir(category)
    if path.is_absolute():
        path = Path(path.name)
    path = (base / path).resolve()
    if not path.is_relative_to(base.resolve()):
        raise ValueError("Output path must remain inside {}".format(base))
    path.parent.mkdir(parents=True, exist_ok=True)
    return path
