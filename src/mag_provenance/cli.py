import argparse
import csv
import logging
import os
import shlex
import sys
import time
from collections import Counter
from dataclasses import fields as dataclass_fields
from typing import Iterable, List, Optional, Sequence, Tuple, Union

from .common import LOG, _join, _number, _write_tsv
from .ena_portal_client import EnaClient, EnaError
from .input_genomes import (Accession, GenomeRecord,
                            STATUS_ACCESSION_NOT_FOUND, STATUS_INVALID,
                            STATUS_MAG_SAMPLE_NOT_FOUND, STATUS_NOT_A_MAG,
                            STATUS_REPEATED_INPUT, STATUS_TRACED,
                            classify_accession, lookup_genomes, split_version, versioned)
from .checksums import (IDENTICAL_FILE, IdenticalSets, SEQ_DUPLICATE, SEQ_DUPLICATE_KEPT,
                        SEQ_NO_FASTA_FILE, SEQ_UNIQUE, choose_kept_copies,
                        find_identical_sequences, write_identical_sequences_tsv)
from .trace import (DUP_DUPLICATE, DUP_DUPLICATE_SEQUENCE, DUP_NOT_DUPLICATE,
                    DUP_NO_CLUSTER, DUP_NO_SOURCE_GROUP, DUP_OTHER_STUDY_NO_CLUSTER,
                    DUP_SINGLE_STUDY, DUP_TO_COMPARE, StudiesByGroup, TraceResult,
                    _multi_study,
                    build_source_groups, find_other_genomes, source_search_keys,
                    studies_by_group, trace_source_samples)
from .duplicates import (CANDIDATES_FILE, CANDIDATE_COLUMNS, assign_duplicates,
                         attach_clusters, build_organism_check_candidates,
                         read_gemsparcl_clusters, write_duplicates_tsv)


LOG_FILE = "mag_source_duplicates.log"


# ---------------------------------------------------------------------------
# Output (phases 1 and 2)
# ---------------------------------------------------------------------------

MAGS_COLUMNS = [
    "source_group_id", "genome_accession", "input_accession",
    "mag_sample", "source_samples",
    "declared_runs",
    "study_accession", "center_name", "last_updated",
    "assembly_software", "binning_software",
    "completeness_score_submitter", "contamination_score_submitter",
    "assembly_type",
    "tax_id", "scientific_name", "fasta_ftp",
    "gemsparcl_cluster",
    "duplicate_status", "source_sample_status", "sequence_check", "sequence_md5",
]


def _to_cell(value: Union[str, List[str]]) -> str:
    """A list is written sorted and joined by commas:
    ["SAMEA2622837", "SAMEA2622733"] -> "SAMEA2622733,SAMEA2622837"."""
    if isinstance(value, list):
        return _join(sorted(set(value)))
    return value


def _from_cell(field_type: object, text: str) -> Union[str, List[str]]:
    """The reverse of _to_cell, for list fields; other fields stay as text."""
    if field_type == List[str]:
        return [part for part in text.split(",") if part]
    return text


def write_mags_tsv(path: str, records: Iterable[GenomeRecord]) -> None:
    """Write one row per genome, including inputs that could not be traced (their
    source_sample_status says why), so every input accession appears in the output."""
    rows = []
    for record in sorted(records, key=lambda r: (r.source_group_id, r.genome_accession,
                                                 r.input_accession)):
        cells = {name: _to_cell(getattr(record, name)) for name in MAGS_COLUMNS}
        cells["genome_accession"] = versioned(record)
        rows.append([cells[name] for name in MAGS_COLUMNS])
    _write_tsv(path, MAGS_COLUMNS, rows)


def read_mags_tsv(path: str) -> List[GenomeRecord]:
    """Rebuild GenomeRecords from mags.tsv, for phase 2. The run stops if the columns
    aren't the ones this script writes, for example in a mags.tsv from an older version:
    a missing column would otherwise be read as empty for every genome."""
    types = {f.name: f.type for f in dataclass_fields(GenomeRecord)}
    records = []
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames != MAGS_COLUMNS:
            raise ValueError("%s: the columns are not the ones this version of the script "
                             "writes. Rerun phase 1." % path)
        for row in reader:
            record = GenomeRecord(**{name: _from_cell(types[name], text or "")
                                     for name, text in row.items()})
            record.genome_accession, record.version = split_version(record.genome_accession)
            records.append(record)
    return records


def _log_row(label: str, count: int, note: str = "") -> None:
    """One line of the run summary: a label, a right-aligned count and an optional note."""
    LOG.info("  %-36s %7s%s", label, _number(count), "  (%s)" % note if note else "")


def _log_status_table(title: str, records: List[GenomeRecord],
                      statuses: Sequence[str]) -> None:
    """Count the records with each duplicate_status in statuses, in two columns: genomes
    from the input list, and genomes found by reverse lookup."""
    inputs = Counter(r.duplicate_status for r in records if r.input_accession)
    found = Counter(r.duplicate_status for r in records if not r.input_accession)
    table = "  %-36s %14s %16s"
    LOG.info("")
    LOG.info(table, title, "input list", "reverse lookup")
    for status in statuses:
        LOG.info(table, "  " + status, _number(inputs[status]), _number(found[status]))
    LOG.info(table, "  total", _number(sum(inputs[s] for s in statuses)),
             _number(sum(found[s] for s in statuses)))


# Inputs that can't be traced, so they are left out of the traced rate.
UNTRACEABLE_STATUSES = (STATUS_INVALID, STATUS_ACCESSION_NOT_FOUND, STATUS_NOT_A_MAG,
                        STATUS_REPEATED_INPUT)


def _log_sequence_check(inputs: List[GenomeRecord], fasta_checked: bool) -> None:
    """Print step 1 of the phase 1 summary: the sequence_check counts of the inputs."""
    LOG.info("Step 1: compare the input genomes' sequences")
    if not fasta_checked:
        LOG.info("  not run (no --fasta-dir)")
        return
    counts = Counter(r.sequence_check for r in inputs)
    LOG.info("  sequence_check of the inputs:")
    for value in (SEQ_UNIQUE, SEQ_DUPLICATE_KEPT, SEQ_DUPLICATE, SEQ_NO_FASTA_FILE):
        note = ""
        if value == SEQ_DUPLICATE_KEPT:
            note = "one per set of identical sequences, in %s" % IDENTICAL_FILE
        _log_row("  " + value, counts[value], note)


def log_phase1_summary(records: List[GenomeRecord], studies_by_group_id: StudiesByGroup,
                       client: EnaClient, fasta_checked: bool = False) -> None:
    """Print the phase 1 summary. fasta_checked is True when --fasta-dir was given."""
    inputs = [r for r in records if r.input_accession]
    statuses = Counter(r.source_sample_status for r in inputs)
    traceable = sum(n for s, n in statuses.items() if s not in UNTRACEABLE_STATUSES)
    left_out = ["%s %s" % (_number(n), s) for s, n in statuses.most_common()
                if s in UNTRACEABLE_STATUSES]
    rate = "%.1f%% of the inputs" % (
        100.0 * statuses[STATUS_TRACED] / traceable if traceable else 0.0)
    if left_out:
        rate += ", leaving out " + ", ".join(left_out)
    multi = sum(1 for studies in studies_by_group_id.values() if len(studies) >= 2)

    _log_row("input accessions", len(inputs))
    _log_sequence_check(inputs, fasta_checked)
    LOG.info("Step 2: trace genomes to their source samples, then find every genome "
             "built from those samples (reverse lookup)")
    LOG.info("  source_sample_status of the inputs:")
    for status, count in statuses.most_common():
        _log_row("  " + status, count, rate if status == STATUS_TRACED else "")
    _log_row("genomes found by reverse lookup", len(records) - len(inputs),
             "from the same source samples, not in the input list")
    _log_row("source groups", len(studies_by_group_id),
             "%s used by 2 or more studies" % _number(multi))
    _log_row("ENA requests", client.request_count,
             "%s answered from the cache" % _number(client.cache_hits))
    _log_status_table("duplicate_status after phase 1", records,
                      (DUP_TO_COMPARE, DUP_SINGLE_STUDY, DUP_DUPLICATE_SEQUENCE,
                       DUP_NO_SOURCE_GROUP))


# ---------------------------------------------------------------------------
# Command line and running the phases
# ---------------------------------------------------------------------------

def read_accessions(path: str) -> List[str]:
    """Read one accession per line, in order, skipping repeats, blank lines, '#' comments
    and any columns after the first."""
    out, seen = [], set()
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.split("#", 1)[0]
            token = line.split("\t")[0].split(",")[0].strip()
            if token and token not in seen:
                seen.add(token)
                out.append(token)
    return out


def _apply_trace(record: GenomeRecord, trace_result: Optional[TraceResult]) -> None:
    """Copy a TraceResult onto a record."""
    if trace_result is not None:
        record.source_samples = list(trace_result.source_samples)
        record.source_sample_status = trace_result.status


def run_pipeline(client: EnaClient, accessions: List[Accession],
                 expand_enabled: bool = True, fasta_dir: Optional[str] = None
                 ) -> Tuple[List[GenomeRecord], StudiesByGroup, Optional[IdenticalSets]]:
    """Phase 1. Look up the input genomes, compare their sequences (with fasta_dir),
    trace them to their source samples, keep one copy of each set of identical genomes,
    find other genomes from the source samples (reverse lookup), trace those too, and
    build the source groups. Returns the records, {source_group_id: studies}, and the
    sets of identical genomes (None without fasta_dir).
    """
    records = lookup_genomes(client, accessions)
    inputs = [records[a.raw] for a in accessions]
    # Every input MAG is checked for identical sequences, including those that can't be
    # traced because ENA lists no sample for them.
    input_mags = [r for r in inputs if not r.source_sample_status]
    identical = find_identical_sequences(input_mags, fasta_dir) if fasta_dir else None
    for record in input_mags:
        if not record.mag_sample:
            record.source_sample_status = STATUS_MAG_SAMPLE_NOT_FOUND
    mags = [r for r in input_mags if not r.source_sample_status]

    sources = trace_source_samples(client, [r.mag_sample for r in mags]) if mags else {}
    for record in mags:
        _apply_trace(record, sources.get(record.mag_sample))
    if identical:
        choose_kept_copies(identical)

    all_records = list(inputs)
    if expand_enabled and sources:
        known = {r.mag_sample for r in inputs if r.mag_sample}
        found = find_other_genomes(client, source_search_keys(sources.values()), known)
        to_trace = [r for r in found if not r.source_sample_status]
        extra_sources = (trace_source_samples(client, [r.mag_sample for r in to_trace])
                         if to_trace else {})
        for record in to_trace:
            _apply_trace(record, extra_sources.get(record.mag_sample))
        all_records.extend(found)

    return all_records, build_source_groups(all_records), identical


def _phase1(client: EnaClient, accessions_file: str, outdir: str,
            fasta_dir: Optional[str] = None, expand: bool = True) -> None:
    """Run phase 1 on the accessions in accessions_file and write mags.tsv (and, with
    fasta_dir, identical_sequences.tsv) to outdir. expand=False skips the reverse lookup.
    Raises ValueError if accessions_file holds no accessions, or fasta_dir is not a
    folder."""
    LOG.info("")
    LOG.info("Phase 1: provenance of the genomes in ENA")
    accessions = [classify_accession(a) for a in read_accessions(accessions_file)]
    if not accessions:
        raise ValueError("no accessions found in %s" % accessions_file)
    if fasta_dir and not os.path.isdir(fasta_dir):
        raise ValueError("%s is not a folder" % fasta_dir)

    records, studies_by_group_id, identical = run_pipeline(
        client, accessions, expand_enabled=expand, fasta_dir=fasta_dir)

    write_mags_tsv(os.path.join(outdir, "mags.tsv"), records)
    if identical is not None:
        write_identical_sequences_tsv(os.path.join(outdir, IDENTICAL_FILE), identical)

    log_phase1_summary(records, studies_by_group_id, client, fasta_checked=bool(fasta_dir))


def _phase2(clusters_file: str, outdir: str) -> None:
    """Run phase 2: read mags.tsv from outdir and the gemsparcl clusters_file, then write
    duplicates.tsv and organism_check_candidates.tsv, and update mags.tsv. Raises
    ValueError if outdir has no mags.tsv, if the column names of mags.tsv are not the
    ones expected, or if the clusters file has no genome_id or cluster column."""
    LOG.info("")
    LOG.info("Phase 2: compare gemsparcl clusters within source groups used by 2 or more "
             "studies")
    mags_path = os.path.join(outdir, "mags.tsv")
    if not os.path.exists(mags_path):
        raise ValueError("%s not found. Run phase 1 first (--accessions)." % mags_path)

    # Read the phase 1 results back, and the studies in each source group.
    records = read_mags_tsv(mags_path)
    studies_by_group_id = studies_by_group(records)

    # Give each genome its gemsparcl cluster. Only the genomes in mags.tsv are kept from
    # the clusters file.
    genomes = {versioned(r) for r in records if r.genome_accession}
    attach_clusters(records, read_gemsparcl_clusters(clusters_file, genomes))

    # In each source group with 2 or more studies, compare the clusters: set every
    # genome's duplicate_status, and collect the duplicate groups.
    duplicates = assign_duplicates(records, studies_by_group_id)
    write_duplicates_tsv(os.path.join(outdir, "duplicates.tsv"), duplicates)
    write_mags_tsv(mags_path, records)

    # Genomes in those groups that have no cluster, to run through gemsparcl query.
    candidates = build_organism_check_candidates(records, studies_by_group_id)
    _write_tsv(os.path.join(outdir, CANDIDATES_FILE), CANDIDATE_COLUMNS, candidates)

    compared = [r for r in records
                if _multi_study(studies_by_group_id, r.source_group_id)]
    _log_status_table("duplicate_status", compared,
                      (DUP_DUPLICATE, DUP_NOT_DUPLICATE, DUP_OTHER_STUDY_NO_CLUSTER,
                       DUP_NO_CLUSTER))
    _log_row("duplicate groups", len(duplicates),
             "%s genomes, in duplicates.tsv"
             % _number(sum(len(dup.genomes) for dup in duplicates)))
    _log_row("genomes for gemsparcl query", len(candidates),
             "the no_cluster ones, in %s" % CANDIDATES_FILE)


HELP_DESCRIPTION = """\
Find MAGs in ENA that were deposited more than once. Two genomes are duplicates when
they come from the same source sample(s), are the same organism (same gemsparcl
cluster) and were deposited by different studies.

phases (give one option to run one phase, or both to run both in one go):
  1. --accessions          look each genome up in ENA, compare their sequences (with
                           --fasta-dir), follow each sample's derived_from links
                           back to the source sample(s), then find every genome built
                           from those samples (reverse lookup)
  2. --gemsparcl-clusters  read the gemsparcl clusters file and report the duplicates"""

HELP_EPILOG = """\
examples:
  # phase 1, then phase 2
  python3 mag_source_duplicates.py --accessions accessions.txt --outdir results/
  python3 mag_source_duplicates.py --gemsparcl-clusters gemsparcl_out/run_clusters.csv \\
      --outdir results/

  # both phases in one go
  python3 mag_source_duplicates.py --accessions accessions.txt \\
      --gemsparcl-clusters gemsparcl_out/run_clusters.csv --outdir results/

output files, in --outdir:
  mags.tsv                       one row per genome: source samples, study,
                                 source_sample_status, duplicate_status, sequence_check
  identical_sequences.tsv        with --fasta-dir: one row per set of input genomes
                                 with identical sequences
  organism_check_candidates.tsv  genomes with no gemsparcl cluster, with a FASTA link;
                                 after phase 2 they can be run through gemsparcl query
  duplicates.tsv                 phase 2: one row per duplicate group
  mag_source_duplicates.log      what was printed on screen, plus the details of
                                 each step, for every run"""


def _help_formatter(prog: str) -> argparse.HelpFormatter:
    """Lay out --help: the description and examples exactly as written, each option's
    help on the same line as its name, and lines 90 characters wide on any terminal."""
    return argparse.RawDescriptionHelpFormatter(prog, max_help_position=30, width=90)


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="mag_source_duplicates.py", description=HELP_DESCRIPTION, epilog=HELP_EPILOG,
        formatter_class=_help_formatter)
    parser.add_argument("--accessions", metavar="FILE",
                        help="run phase 1 on this file of genome accessions (GCA_, ERZ or "
                             "WGS set), one per line")
    parser.add_argument("--gemsparcl-clusters", metavar="FILE",
                        help="run phase 2 with this gemsparcl clusters file "
                             "(*_clusters.csv, columns genome_id and cluster)")
    parser.add_argument("--outdir", metavar="DIR", default="results",
                        help="folder for the output files; phase 2 reads mags.tsv from "
                             "here (default: %(default)s)")
    parser.add_argument("--fasta-dir", metavar="DIR",
                        help="phase 1: compare the input genomes' FASTA files in this "
                             "folder (named by accession, e.g. GCA_937896655.1.fna.gz); "
                             "of genomes with identical sequences, only one is "
                             "compared further")
    parser.add_argument("--cache-dir", metavar="DIR",
                        help="keep ENA answers in this folder, so a rerun reuses them "
                             "instead of asking ENA again")
    parser.add_argument("--no-expand", action="store_true",
                        help="skip the reverse lookup (finding other genomes from the "
                             "same source samples); only the input genomes are compared "
                             "(finds far fewer duplicates)")
    return parser


class _MessageFormatter(logging.Formatter):
    """Print each message as it is, with "WARNING: " or "ERROR: " in front of warnings
    and errors, e.g. ERROR: results/mags.tsv not found. Run phase 1 first (--accessions)."""

    def format(self, record: logging.LogRecord) -> str:
        message = record.getMessage()
        if record.levelno >= logging.WARNING:
            return "%s: %s" % (record.levelname, message)
        return message


def _add_log_handler(handler: logging.Handler, level: int) -> None:
    handler.setLevel(level)
    handler.setFormatter(_MessageFormatter())
    LOG.addHandler(handler)


def _start_logging() -> None:
    """Print the summary, warnings and errors on screen. The log file is added once
    --outdir exists."""
    for handler in list(LOG.handlers):  # so that calling main() twice doesn't print twice
        LOG.removeHandler(handler)
        handler.close()
    LOG.setLevel(logging.DEBUG)
    LOG.propagate = False
    _add_log_handler(logging.StreamHandler(sys.stderr), logging.INFO)


def _start_log_file(path: str) -> None:
    """Write everything printed on screen to the log file, plus the details of each step,
    which aren't printed."""
    if os.path.exists(path) and os.path.getsize(path):
        with open(path, "a", encoding="utf-8") as handle:
            handle.write("\n")  # a blank line between runs
    _add_log_handler(logging.FileHandler(path, encoding="utf-8"), logging.DEBUG)


def main(argv: Optional[Sequence[str]] = None) -> None:
    argv = sys.argv[1:] if argv is None else list(argv)
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    if not args.accessions and not args.gemsparcl_clusters:
        parser.error("give --accessions (phase 1) or --gemsparcl-clusters (phase 2)")
    _start_logging()
    try:
        os.makedirs(args.outdir, exist_ok=True)
        log_path = os.path.join(args.outdir, LOG_FILE)
        _start_log_file(log_path)
        LOG.info("mag_source_duplicates.py, %s", time.strftime("%Y-%m-%d %H:%M"))
        LOG.info("command: %s", " ".join(shlex.quote(a) for a in [sys.argv[0]] + argv))
        # Checked before phase 1, so a wrong path doesn't stop the run after hours of
        # ENA searches.
        if args.gemsparcl_clusters and not os.path.isfile(args.gemsparcl_clusters):
            raise ValueError("%s not found" % args.gemsparcl_clusters)
        if args.accessions:
            _phase1(EnaClient(cache_dir=args.cache_dir), args.accessions, args.outdir,
                    fasta_dir=args.fasta_dir, expand=not args.no_expand)
        if args.gemsparcl_clusters:
            _phase2(args.gemsparcl_clusters, args.outdir)
        LOG.info("")
        LOG.info("Results and %s written to %s", LOG_FILE, args.outdir)
    except (EnaError, ValueError, OSError) as exc:
        LOG.error("%s", exc)
        sys.exit(1)


if __name__ == "__main__":
    main()
