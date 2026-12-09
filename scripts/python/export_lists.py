#!/usr/bin/env python3
# /// codebase-meta
# exempt: >-
#   The two lists other steps hand export_mgf: --first's proteins, which run_report writes, and
#   --scans' PSMs, the judge's peptides table. Split out of export_mgf to keep it under the
#   file-length ratchet. Reads only the TSV it is given; writes nothing.
# ///
"""The lists export_mgf takes from other steps: proteins to export first, and the PSMs to export."""

import csv


def _rows(path):
    """The TSV's rows as dicts, its # lines left out."""
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"))


def read_first(path):
    """{accession: True for every peptide, False for --per-protein of them}, from --first's TSV.

    Its accession column names the proteins exported before any other, and a yes in its every column
    lifts --per-protein for that protein. run_report writes it, which knows which proteins a reader
    must see, so the classes that decide it are not copied here.
    """
    return {r["accession"].strip(): (r.get("every") or "").strip() == "yes" for r in _rows(path)}


def read_scans(path):
    """{(run, scan, rank)} of each peptide's best PSM, from the judge's <prefix>_peptides.tsv.

    Exported exactly, these give the report a spectrum for every peptide it lists, a modified form
    included, which one pick per protein and plain peptide cannot (D-F106). A peptide with no best
    PSM, every one of its PSMs unreadable to the judge, names no scan and is left out.
    """
    rows = [r for r in _rows(path) if (r["best_scan"] or "").strip()]
    return {(r["best_run"].strip(), int(r["best_scan"]), int(r["best_rank"] or 1)) for r in rows}


def read_list(p, flag, path, reader, wants):
    """(path, what reader returns), or argparse's stop naming the flag and the columns it wants."""
    try:
        return path, reader(path)
    except (OSError, KeyError, ValueError, csv.Error) as exc:
        p.error(f"{flag} {path} cannot be read as a TSV with {wants}: {exc}")
