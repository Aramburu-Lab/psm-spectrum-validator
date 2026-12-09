#!/usr/bin/env python3
# /// codebase-meta
# exempt: >-
#   psm.tsv reading for the report and export_mgf, split out of the report's old spectrum section
#   when ruff format pushed it past the 600-line ratchet (ADR-12). Reads only the files it is given.
# ///
"""FragPipe psm.tsv files and FASTA sequences, read for the PSMs a page or an export needs."""

import collections
import os
import re

from report_accession import fasta_accession, is_contaminant_row, is_decoy_row

MAX_PSMS_PER_PROTEIN = 8  # spectra you can page through for one protein
_RANK_FILE = re.compile(r"(?:^|[/\\])(?:interact-)?(?P<base>[^/\\]+)_rank(?P<rank>\d+)\.pep\.xml$")
_SPECTRUM = re.compile(r"^(?P<run>.+)\.(?P<scan>\d+)\.(?P<scan2>\d+)\.(?P<z>\d+)$")


def psm_rank(row):
    """A psm.tsv row's DDA+ rank, or None when its Spectrum File names none, as under DDA.

    The rank is in the file name and nowhere else in psm.tsv. FragPipe 24 converts Percolator's
    output per rank, to interact-<base>_rankN.pep.xml, for any file whose data type is not
    exactly DDA (CmdPercolator.java line 227, PercolatorOutputToPepXML.java lines 403 to 406),
    and Philosopher copies that path into Spectrum File. Every reader of a rank calls this.

    The suffix counts only after the run's own name, the <run> of the row's Spectrum: a DDA run
    whose raw file is dose_rank2 is interact-dose_rank2.pep.xml, rank none, and searched as DDA+
    its rank 1 is interact-dose_rank2_rank1.pep.xml. A row whose Spectrum names no run is read
    by its file name alone, as nothing else says where its run name ends.
    """
    found = _RANK_FILE.search(row.get("Spectrum File") or "")
    if not found:
        return None
    parts = spectrum_parts(row)
    return None if parts and parts[0] != found["base"] else int(found["rank"])


def spectrum_parts(row):
    """(run, scan, charge text) of the row's Spectrum, <run>.<scan>.<scan>.<charge>, or None.

    (run, scan) is one spectrum whatever charge a PSM gave it: DDA+ can report one scan under
    two charges, and those are two Spectrum strings.
    """
    found = _SPECTRUM.match(row.get("Spectrum") or "")
    return (found["run"], int(found["scan"]), found["z"]) if found else None


def _psm_rows(path, ragged=None):
    """Yield psm.tsv rows as dicts.

    A non-blank line whose field count differs from the header, such as the last
    line of a file cut short, is skipped. Pass a list as `ragged` to receive its
    line number, so a caller that accounts for every row can count it.

    A file that cannot be read raises. psm_tables lists only files that are there, so skipping
    one left every PSM of its experiment out of an export whose counts still balanced.
    """
    with open(path, encoding="utf-8", errors="replace") as fh:
        yield from psm_rows_in(fh, ragged)


def psm_rows_in(fh, ragged=None):
    """_psm_rows() of a psm.tsv already open as text, for a reader that hashes what it reads."""
    hdr = fh.readline().rstrip("\n").split("\t")
    for number, line in enumerate(fh, start=2):
        f = line.rstrip("\n").split("\t")
        if len(f) == len(hdr):
            yield dict(zip(hdr, f, strict=True))
        elif ragged is not None and line.strip():
            ragged.append(number)


def _num(row, key):
    try:
        return float(row.get(key, ""))
    except (TypeError, ValueError):
        return 0.0


def fasta_sequences(path, wanted):
    """Fetch sequences for a handful of accessions. Second pass over the FASTA.

    Needed for the coverage ribbon: peptide positions are found by locating the
    peptide in the protein sequence, which works regardless of whether the
    result tables happen to carry Start/End columns.

    Decoys are skipped, and that is not cosmetic. Philosopher writes them as
    `rev_sp|P12345|NAME`, which splits to the SAME accession as the target — so
    without this the decoy silently overwrites the real sequence and every
    coverage ribbon is drawn against a reversed protein.
    """
    out, acc, buf = {}, None, []
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith(">"):
                    if acc in wanted:
                        out[acc] = "".join(buf)
                    hdr = line[1:].strip()
                    first = hdr.split()[0] if hdr.split() else hdr
                    acc = fasta_accession(first)
                    if first.startswith(("rev_", "decoy_")):
                        acc = None
                    buf = []
                elif acc in wanted:
                    buf.append(line.strip())
        if acc in wanted:
            out[acc] = "".join(buf)
    except OSError:
        return {}
    return out


def psm_tables(workdir):
    """Paths of <workdir>/<experiment>/psm.tsv, sorted by experiment name.

    <workdir>/psm.tsv is read only when no experiment has one, the fallback
    report_proteins.find_protein_tables applies to protein.tsv.
    """
    try:
        entries = sorted(os.listdir(workdir))
    except OSError:
        return []
    paths = (os.path.join(workdir, e, "psm.tsv") for e in entries)
    found = [p for p in paths if os.path.isfile(p)]
    root = os.path.join(workdir, "psm.tsv")
    return found or ([root] if os.path.isfile(root) else [])


def dda_plus_note(ranks):
    """The unit a DDA+ run's presence and spectra are counted in, or "" when no file names a rank.

    Args:
        ranks: {psm_rank: target PSMs} over the run's psm.tsv files, the key None for a row whose
            Spectrum File names no rank.

    Returns:
        One sentence of plain text, to be escaped by the page that shows it.
    """
    named = [r for r in ranks if r is not None]
    if not named:
        return ""
    higher = sum(n for r, n in ranks.items() if r is not None and r > 1)
    return (
        f"This is a DDA+ run. FragPipe pools ranks 1 to {max(named)} of each spectrum into one "
        "PSM list, up to msfragger.output_report_topN_dda_plus ranks (5 in this launcher's "
        f"base.workflow), and this section counts that pooled list: {higher:,} of "
        f"{sum(ranks.values()):,} PSMs are rank 2 or above, a peptide co-isolated with a "
        "better-scoring one on the same spectrum."
    )


def read_psm_tables(workdir, tallies):
    """Every psm.tsv psm_tables lists, each opened once and each line handed to every tally.

    The report's three readers of psm.tsv, presence, the Cys check and the spectra, each read
    every file in turn until 2026-11-18 (audit efficiency-02); now each is a tally, and one pass
    feeds them all. A tally has begin(experiment, header), True when it reads that file;
    add(row, fields, whole); and unreadable(experiment, error) for a file that cannot be read.
    experiment is the file's directory, None for the <workdir>/psm.tsv psm_tables falls back
    to. whole is False for a line whose field count is not the header's, which _psm_rows
    skips; its row is then its fields zipped to the header as far as both go.

    Returns:
        The tallies, filled.
    """
    root = os.path.join(workdir, "psm.tsv")
    for path in psm_tables(workdir):
        experiment = None if path == root else os.path.basename(os.path.dirname(path))
        try:
            with open(path, encoding="utf-8", errors="replace") as fh:
                hdr = fh.readline().rstrip("\n").split("\t")
                taking = [t for t in tallies if t.begin(experiment, hdr)]
                for line in fh:
                    fields = line.rstrip("\n").split("\t")
                    row = dict(zip(hdr, fields, strict=False))
                    for t in taking:
                        t.add(row, fields, len(fields) == len(hdr))
        except OSError as exc:
            for t in tallies:
                t.unreadable(experiment, exc)
    return tallies


class PsmPicks:
    """collect_psms as a tally: the best PSM per peptide of each wanted accession.

    ranks counts the psm_rank of every target row read, wanted or not.
    """

    def __init__(self, wanted):
        """Pick for the accessions in wanted."""
        self.wanted, self.ranks = wanted, collections.Counter()
        self._best, self._peptides = {}, {}  # (acc, peptide) -> best row; acc -> peptides

    def begin(self, _experiment, _header):
        """Every file, the fallback included."""
        return True

    def unreadable(self, _experiment, error):
        """A file left out would leave its PSMs out with nothing said, so it stops the read."""
        raise error

    def add(self, row, _fields, whole):
        """Keep the row if it is a wanted target's best PSM of its peptide so far."""
        if not whole or is_decoy_row(row) or is_contaminant_row(row):
            return
        self.ranks[psm_rank(row)] += 1
        acc = fasta_accession(row.get("Protein ID", "").strip())
        pep = row.get("Peptide", "").strip()
        if acc not in self.wanted or not pep:
            return
        self._peptides.setdefault(acc, set()).add(pep)
        prev = self._best.get((acc, pep))
        if prev is None or _num(row, "Hyperscore") > _num(prev, "Hyperscore"):
            self._best[acc, pep] = row

    def found(self):
        """{accession: {"psms": [row, ...], "peptides": set()}}, as collect_psms returns."""
        rows = {}
        for (acc, _pep), row in self._best.items():
            rows.setdefault(acc, []).append(row)
        return {
            acc: {
                "psms": sorted(kept, key=lambda r: -_num(r, "Hyperscore"))[:MAX_PSMS_PER_PROTEIN],
                "peptides": self._peptides.get(acc, set()),
            }
            for acc, kept in rows.items()
        }


def collect_psms(workdir, wanted, ranks=None):
    """One pass over every psm.tsv, keeping several PSMs per accession.

    A protein normally has many PSMs — several distinct peptides, each re-observed
    in every sample. Keeping only the best one throws away the evidence a reader
    most wants to leaf through, so up to MAX_PSMS_PER_PROTEIN are retained, one
    per distinct peptide (the highest-scoring scan for that peptide), ordered by
    score. Decoy rows are skipped: a decoy's PSM is no evidence for any protein. So are
    contaminant rows, whose Protein ID is the bare accession the report would class.

    Pass a Counter as `ranks` to receive the psm_rank of every target row read.

    -> {accession: {"psms": [row, ...], "peptides": set()}}
    """
    (picks,) = read_psm_tables(workdir, [PsmPicks(wanted)])
    if ranks is not None:
        ranks.update(picks.ranks)
    return picks.found()
