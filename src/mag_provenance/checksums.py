import gzip
import hashlib
import os
import zlib
from typing import Dict, Iterator, List, Optional, Tuple

from .common import LOG, dedupe, join, number, write_tsv
from .input_genomes import GenomeRecord, STATUS_TRACED, split_version, versioned


# ---------------------------------------------------------------------------
# Identical sequences (phase 1, step 1, with --fasta-dir)
# ---------------------------------------------------------------------------
#
# A genome's checksum is the MD5 of the sorted MD5s of its sequences (uppercased, without
# whitespace), so headers, contig order, line length and case don't change it.

# The values of the sequence_check column, each with a short note. docs/output.md
# explains them in full.
SEQ_UNIQUE = "unique"                  # no other checked input genome has the same sequence
SEQ_DUPLICATE_KEPT = "duplicate_kept"  # the copy kept for the comparisons
SEQ_DUPLICATE = "duplicate"            # another copy: gets duplicate_sequence, not compared
SEQ_NO_FASTA_FILE = "no_fasta_file"    # no usable FASTA file

FASTA_EXTENSIONS = (".fa", ".fasta", ".fna", ".fsa")
IDENTICAL_FILE = "identical_sequences.tsv"
IDENTICAL_COLUMNS = ["sequence_md5", "kept_genome", "n_genomes", "genomes", "studies"]

# A copy from EMG is preferred as the kept one.
EBI_CENTER_NAME = "EMG"

# {checksum: the genomes with that sequence}, for sets of 2 or more identical genomes
IdenticalSets = Dict[str, List[GenomeRecord]]


def accession_of_file(name: str) -> Optional[Tuple[str, str]]:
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
    """Find each genome's FASTA file in fasta_dir by its name, which must carry the
    genome's current version in ENA: for GCA_937896655 at version 1, only
    GCA_937896655.1.fna.gz is used, not GCA_937896655.fna.gz or GCA_937896655.2.fna.gz.
    A name without a version could hold an older version of the genome. An ERZ has no
    version, so ERZ21930820.fa is used. Returns the genomes found, each with the path of
    its file, and the names of the files of these genomes that were not used."""
    files_by_accession = {}  # {accession: [(version, file name)]}
    for name in sorted(os.listdir(fasta_dir)):
        parsed = accession_of_file(name)
        if parsed:
            files_by_accession.setdefault(parsed[0], []).append((parsed[1], name))
    found, not_used = [], []
    for record in records:
        files = files_by_accession.get(record.genome_accession, [])
        usable = [name for version, name in files if version == record.version]
        if usable:
            found.append((record, os.path.join(fasta_dir, usable[0])))
        not_used.extend(name for version, name in files if version != record.version)
    return found, not_used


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
    files, not_used = find_fasta_files(fasta_dir, records)
    if not_used:
        LOG.warning("%s FASTA file(s) in %s are not named with the genome's current "
                    "version in ENA and were not used, e.g. %s (all are listed in the log)",
                    number(len(not_used)), fasta_dir, not_used[0])
        for name in not_used:
            LOG.debug("FASTA file not used, not named with the current version: %s", name)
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
    """The order in which the kept copy is chosen (see more in docs/output.md). A GCA comes
    before an ERZ because a GCA has a version."""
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
                     join(versioned(r) for r in same),
                     join(dedupe(r.study_accession for r in same if r.study_accession))])
    write_tsv(path, IDENTICAL_COLUMNS, rows)
