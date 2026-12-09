import gzip
import hashlib
import os
import zlib
from typing import Dict, Iterator, List, Optional, Tuple

from .common import LOG, _dedupe, _join, _number, _write_tsv
from .input_genomes import GenomeRecord, STATUS_TRACED, split_version, versioned


# ---------------------------------------------------------------------------
# Identical sequences (phase 1, step 1, with --fasta-dir)
# ---------------------------------------------------------------------------
#
# Genomes with the same sequence are compared only once: one copy is kept for the source
# groups and gemsparcl, and the other copies get duplicate_status duplicate_sequence.
# Every copy is still traced, so its provenance is recorded.
#
# A genome's checksum is the MD5 of the sorted MD5s of its sequences (uppercased, without
# whitespace), so headers, contig order, line length and case don't change it.

# Values of the sequence_check column (empty if not checked: no --fasta-dir, an
# invalid, not found, not_a_mag or repeated input, or a genome found by reverse lookup):
#   unique          no other checked genome has the same sequence
#   duplicate_kept  the copy kept for the comparisons (see identical_sequences.tsv)
#   duplicate       another copy in the set; it gets duplicate_status duplicate_sequence
#   no_fasta_file   no usable FASTA file: missing, another version, empty or unreadable
# The sequence_md5 column holds each checked genome's checksum, for matching in later
# runs.
SEQ_UNIQUE = "unique"
SEQ_DUPLICATE_KEPT = "duplicate_kept"
SEQ_DUPLICATE = "duplicate"
SEQ_NO_FASTA_FILE = "no_fasta_file"

FASTA_EXTENSIONS = (".fa", ".fasta", ".fna", ".fsa")
IDENTICAL_FILE = "identical_sequences.tsv"
IDENTICAL_COLUMNS = ["sequence_md5", "kept_genome", "n_genomes", "genomes", "studies"]

# A copy from EMG is preferred as the kept one.
EBI_CENTER_NAME = "EMG"

# {checksum: the genomes with that sequence}, for sets of 2 or more identical genomes
IdenticalSets = Dict[str, List[GenomeRecord]]


def _accession_of_file(name: str) -> Optional[Tuple[str, str]]:
    """Read the accession from a FASTA file name:

        GCA_937896655.1.fna.gz  -> ("GCA_937896655", "1")
        ERZ21930252.fa          -> ("ERZ21930252", "")
        notes.txt               -> None
    """
    if name.endswith(".gz"):
        name = name[:-3]
    for extension in FASTA_EXTENSIONS:
        if name.endswith(extension):
            return split_version(name[:-len(extension)])
    return None


def find_fasta_files(fasta_dir: str, records: List[GenomeRecord]
                     ) -> Tuple[List[Tuple[GenomeRecord, str]], List[str]]:
    """Find each record's FASTA file in fasta_dir by its name: GCA_937896655.1.fna.gz or
    GCA_937896655.fna.gz for GCA_937896655 at version 1. A file named with another
    version, such as GCA_937896655.2.fna.gz, is not used. Returns [(record, path)] and
    the names of the files that hold another version of one of these genomes."""
    files_by_accession = {}  # {accession: [(version, file name)]}
    for name in sorted(os.listdir(fasta_dir)):
        parsed = _accession_of_file(name)
        if parsed:
            files_by_accession.setdefault(parsed[0], []).append((parsed[1], name))
    found, other_version = [], []
    for record in records:
        files = files_by_accession.get(record.genome_accession, [])
        usable = [name for version, name in files
                  if not version or not record.version or version == record.version]
        if usable:
            found.append((record, os.path.join(fasta_dir, usable[0])))
        else:
            other_version.extend(name for _, name in files)
    return found, other_version


def _read_fasta_sequences(path: str) -> Iterator[str]:
    """Read the sequences of a FASTA file (plain or gzipped) one at a time, uppercased
    and without whitespace."""
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
        parts = None
        for line in handle:
            if line.startswith(">"):
                if parts is not None:
                    yield "".join(parts).upper()
                parts = []
            elif parts is not None:
                parts.append("".join(line.split()))
        if parts is not None:
            yield "".join(parts).upper()


def sequence_checksum(path: str) -> str:
    """Return the genome's checksum: the MD5 of the sorted MD5s of its sequences, or ""
    if the file holds no sequence."""
    hashes = sorted(hashlib.md5(sequence.encode("ascii", errors="replace")).hexdigest()
                    for sequence in _read_fasta_sequences(path) if sequence)
    if not hashes:
        return ""
    return hashlib.md5("\n".join(hashes).encode("ascii")).hexdigest()


def find_identical_sequences(records: List[GenomeRecord], fasta_dir: str) -> IdenticalSets:
    """Record each input MAG's checksum in sequence_md5, and set sequence_check to unique
    or no_fasta_file. Returns the sets of identical genomes as {checksum: genomes};
    choose_kept_copies() picks the kept copy after tracing."""
    files, other_version = find_fasta_files(fasta_dir, records)
    if other_version:
        LOG.warning("%s FASTA file(s) in %s hold another version of the genome than ENA's "
                    "current one and were not used, e.g. %s",
                    _number(len(other_version)), fasta_dir, other_version[0])
    for record in records:
        record.sequence_check = SEQ_NO_FASTA_FILE
    by_checksum = {}
    for record, path in files:
        try:
            checksum = sequence_checksum(path)
        except (OSError, EOFError, zlib.error) as exc:  # zlib.error: a damaged .gz file
            LOG.warning("can't read %s: %s", path, exc)
            continue
        if not checksum:
            LOG.warning("%s holds no sequence", path)
            continue
        record.sequence_md5 = checksum
        by_checksum.setdefault(checksum, []).append(record)
    for same in by_checksum.values():
        if len(same) == 1:
            same[0].sequence_check = SEQ_UNIQUE
    return {checksum: same for checksum, same in by_checksum.items() if len(same) >= 2}


def _kept_first(record: GenomeRecord) -> Tuple[bool, bool, bool, str]:
    """The order in which the kept copy is chosen: a traced copy first (only traced
    genomes get a source group), then a copy from EMG, then a GCA before an ERZ (a GCA is
    shared with NCBI and DDBJ, and has a version), then the lowest accession
    (GCA_937896655 before GCA_945214255: a fixed rule, so the same copy is kept in every
    run)."""
    return (record.source_sample_status != STATUS_TRACED,
            record.center_name != EBI_CENTER_NAME,
            not record.genome_accession.startswith("GCA_"),
            record.genome_accession)


def choose_kept_copies(sets: IdenticalSets) -> None:
    """After tracing, keep one copy of each set of identical genomes (see _kept_first) and
    mark the other copies duplicate. Each set is sorted with the kept copy first."""
    for same in sets.values():
        same.sort(key=_kept_first)
        same[0].sequence_check = SEQ_DUPLICATE_KEPT
        for record in same[1:]:
            record.sequence_check = SEQ_DUPLICATE


def write_identical_sequences_tsv(path: str, sets: IdenticalSets) -> None:
    """Write identical_sequences.tsv: one row per set of identical genomes, with the
    kept genome listed first."""
    rows = []
    for checksum, same in sorted(sets.items(), key=lambda item: versioned(item[1][0])):
        rows.append([checksum, versioned(same[0]), str(len(same)),
                     _join(versioned(r) for r in same),
                     _join(_dedupe(r.study_accession for r in same if r.study_accession))])
    _write_tsv(path, IDENTICAL_COLUMNS, rows)
