#!/usr/bin/env python3
# /// codebase-meta
# exempt: >-
#   Where a launcher run keeps its files: one table of the run folder's sibling folders, in
#   PROJ_BASE's layout and in an analysis folder's, and the manifest naming its inputs. Split out
#   of run_report so that export_mgf reads the same rule without the report; the judging scripts
#   find each run's mzML by it too. Reads only the manifest and folder listing it is given; writes
#   nothing.
# ///
"""A launcher run's layout: its run folder beside the folder of FragPipe's tables, and its manifest.

The manifest in the run folder names each input file with its experiment, bioreplicate and data
type. run_report reads it for the page's inputs; export_mgf, validate_spectra and class_set_psms
for where the spectra are.
"""

import os

MANIFEST = "fragpipe-files.fp-manifest"
MANIFEST_TYPE_COL = 3  # path, experiment, bioreplicate, data type

# A run's folder and a folder of FragPipe's tables beside it, each under the folder both sit in,
# {name} the run's name. Read in order, the first whose folder exists wins. PROJ_BASE's layout comes
# first, so a results/<name> beside a runs/<name> keeps the pairing every earlier run had. Then an
# analysis folder's: FragPipe's whole work folder, and the published copy, the one a pull brings to
# a laptop without intermediate/ (D-F64).
SIBLINGS = (
    ("runs/{name}", "results/{name}"),
    ("info/{name}", "intermediate/{name}/fragpipe"),
    ("info/{name}", "results/{name}"),
)

# Where the judging job writes a run's tables beside its run folder, as fragpipe's JUDGE_OUT names
# it: an analysis folder's results/<name>/validation/ and PROJ_BASE's validation/<name>/. Needed for
# a run from before [request] recorded judge_out (12b5467): on the cluster the folder of FragPipe's
# tables is intermediate/<name>/fragpipe, which holds no validation/ (D-F101).
JUDGE_SIBLINGS = (
    ("info/{name}", "results/{name}/validation"),
    ("runs/{name}", "validation/{name}"),
)


def _path_size(p):
    """Size of a file, or of a whole directory for Bruker .d inputs."""
    try:
        if os.path.isdir(p):
            return sum(os.path.getsize(os.path.join(dp, n)) for dp, _, ns in os.walk(p) for n in ns)
        return os.path.getsize(p)
    except OSError:
        return None


def load_manifest(path):
    """Read the manifest into dicts of path/name/size/experiment/type."""
    rows = []
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if not line.strip():
                    continue
                f = line.rstrip("\n").split("\t")
                rows.append(
                    {
                        "path": f[0],
                        "name": os.path.basename(f[0]),
                        "size": _path_size(f[0]),
                        "experiment": f[1] if len(f) > 1 else "",
                        "type": f[MANIFEST_TYPE_COL] if len(f) > MANIFEST_TYPE_COL else "",
                    }
                )
    except OSError:
        pass
    return rows


def input_dirs(files):
    """Directories the run's input files sit in, in manifest order.

    MSFragger writes *_uncalibrated.mzML beside a raw input, not into the results
    tree, and an mzML input sits there itself, so anything that reads spectra looks
    where the inputs came from. export_mgf uses this too, so the two can never
    disagree on where a scan lives.
    """
    dirs = []
    for f in files:
        d = os.path.dirname(f["path"])
        if d and d not in dirs:
            dirs.append(d)
    return dirs


def _sibling(path, here, there):
    """The folder at THERE beside PATH, when PATH ends as HERE does and that folder exists.

    Args:
        path: A run folder or a folder of FragPipe's tables.
        here: PATH's template in SIBLINGS.
        there: The other template of the same pair.

    Returns:
        The sibling's path, or "" when PATH does not end as HERE or the sibling is no folder.
    """
    parts = os.path.abspath(path).rstrip(os.sep).split(os.sep)
    want = here.split("/")
    if len(parts) <= len(want):
        return ""
    name = None
    for got, part in zip(parts[-len(want) :], want, strict=True):
        if part == "{name}":
            name = got
        elif got != part:
            return ""
    root = os.sep.join(parts[: -len(want)]) or os.sep
    found = os.path.join(root, *there.format(name=name).split("/"))
    return found if os.path.isdir(found) else ""


def results_dir_for(run_dir, ru):
    """Where FragPipe wrote its tables for this run.

    The launcher records results_dir in the resource log, a cluster path; where it is not
    a folder, as on a laptop a pull brought the run to, and for runs from before that
    record, it is derived from the run folder by SIBLINGS. Deriving it from the run
    directory is the point: reading a config file instead would resolve to whatever
    project that config currently names, which is not necessarily the project this run
    belongs to.
    """
    recorded = ru.get("results_dir") or ""
    if recorded and os.path.isdir(recorded):
        return recorded
    for run, work in SIBLINGS:
        found = _sibling(run_dir, run, work)
        if found:
            return found
    return recorded


def judge_dirs(run_dir, ru):
    """The folders that may hold the judging job's tables for this run, in the order to try them.

    The JUDGE_SIBLINGS folder beside the run folder, then validation/ in the folder of FragPipe's
    tables, where a pull to a laptop puts it. Only for a run whose [request] has no judge_out.
    """
    found = [_sibling(run_dir, run, judged) for run, judged in JUDGE_SIBLINGS]
    results = results_dir_for(run_dir, ru)
    return [d for d in found if d] + ([os.path.join(results, "validation")] if results else [])


def run_dir_for(work_dir):
    """The run directory behind a folder of FragPipe's tables: results_dir_for read backwards.

    Same table, same reason: the manifest of THIS run is beside its tables,
    whatever project a config file names today.
    """
    for run, work in SIBLINGS:
        found = _sibling(work_dir, work, run)
        if found:
            return found
    return ""


def resolve_data_dirs(workdir, given):
    """--spectra-dir as given, else this rule: the input dirs in this run's manifest.

    Args:
        workdir: FragPipe's results directory, such as <proj>/results/<name>.
        given: Directories from --spectra-dir, possibly empty.

    Returns:
        (directories, where they came from, or why there are none).
    """
    if given:
        return given, "--spectra-dir"
    run_dir = run_dir_for(workdir)
    if not run_dir:
        return [], "no launcher run directory beside this results directory, by run_layout.SIBLINGS"
    manifest = os.path.join(run_dir, MANIFEST)
    dirs = input_dirs(load_manifest(manifest))
    return dirs, manifest if dirs else f"no input file named in {manifest}"


def holds_spectra(folder):
    """Whether folder directly holds a file ending .mzML, as every name _find_mzml opens does."""
    try:
        names = os.listdir(folder)
    except OSError:
        return False
    return any(n.endswith(".mzML") and os.path.isfile(os.path.join(folder, n)) for n in names)
