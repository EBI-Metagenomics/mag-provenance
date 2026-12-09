import csv
from dataclasses import dataclass
from typing import Dict, Iterable, List, Set, Tuple

from .common import LOG, _join, _number, _write_tsv
from .input_genomes import GenomeRecord, split_version, versioned
from .trace import (DUP_DUPLICATE, DUP_NOT_DUPLICATE, DUP_NO_CLUSTER,
                    DUP_OTHER_STUDY_NO_CLUSTER, StudiesByGroup, _multi_study, _short_id)


# ---------------------------------------------------------------------------
# Reading the gemsparcl clusters (phase 2)
# ---------------------------------------------------------------------------
#
# gemsparcl assigns genomes of the same organism to the same cluster. The script reads
# the *_clusters.csv of a `gemsparcl cluster` run; it never runs gemsparcl itself.

ENA_FASTA_URL = "https://www.ebi.ac.uk/ena/browser/api/fasta/%s?download=true"


def read_gemsparcl_clusters(path: str, genomes: Set[str]) -> Dict[str, str]:
    """Read a gemsparcl *_clusters.csv and return {genome accession: cluster}, only for
    the given genomes (e.g. GCA_937896655.1), as the file can hold millions of rows. An
    accession without a version (GCA_937896655) matches the genome's version in
    mags.tsv, with a warning."""
    by_unversioned = {split_version(genome)[0]: genome for genome in genomes}
    assignments = {}
    matched_without_version = set()
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        columns = {name.lower(): name for name in (reader.fieldnames or ())}
        id_col = columns.get("genome_id")
        cluster_col = columns.get("cluster")
        if not reader.fieldnames:
            raise ValueError("%s has no header line; expected the columns genome_id and "
                             "cluster" % path)
        if not id_col or not cluster_col:
            raise ValueError(
                "%s: expected genome_id and cluster columns, found %s"
                % (path, reader.fieldnames))
        for row in reader:
            genome = (row.get(id_col) or "").strip()
            cluster = (row.get(cluster_col) or "").strip()
            if not genome or not cluster:
                continue
            if genome in genomes:
                assignments[genome] = cluster
                matched_without_version.discard(genome)
            elif genome in by_unversioned and by_unversioned[genome] not in assignments:
                assignments[by_unversioned[genome]] = cluster
                matched_without_version.add(by_unversioned[genome])
    if matched_without_version:
        LOG.warning("%s genome(s) were matched without a version: %s has accessions "
                    "such as GCA_937896655 instead of GCA_937896655.1",
                    _number(len(matched_without_version)), path)
    return assignments


def attach_clusters(records: Iterable[GenomeRecord], assignments: Dict[str, str]) -> None:
    """Set each genome's gemsparcl_cluster from the clusters file."""
    for record in records:
        record.gemsparcl_cluster = assignments.get(versioned(record), "")


def _fasta_url(record: GenomeRecord) -> str:
    """The link to download the genome's sequence: fasta_ftp if ENA has one (ERZ
    analyses), otherwise ENA's FASTA download of the version in mags.tsv (e.g. for
    GCA_937896655.1)."""
    if record.fasta_ftp:
        ftp = record.fasta_ftp.split(";")[0].strip()
        return ftp if ftp.startswith("http") else "https://" + ftp
    return ENA_FASTA_URL % versioned(record)


def build_organism_check_candidates(records: List[GenomeRecord],
                                    studies_by_group_id: StudiesByGroup
                                    ) -> List[Tuple[str, str, str]]:
    """Genomes in source groups with 2 or more studies that have no gemsparcl cluster
    yet, each with a download link, so they can be run through gemsparcl query."""
    candidates = []
    for record in sorted(records, key=lambda r: (r.source_group_id, r.genome_accession)):
        if not _multi_study(studies_by_group_id, record.source_group_id):
            continue
        if record.gemsparcl_cluster:
            continue
        candidates.append((record.source_group_id, versioned(record),
                           _fasta_url(record)))
    return candidates


CANDIDATES_FILE = "organism_check_candidates.tsv"
CANDIDATE_COLUMNS = ["source_group_id", "genome_accession", "fasta_url"]


# ---------------------------------------------------------------------------
# Finding duplicates (phase 2)
# ---------------------------------------------------------------------------
#
# Genomes are duplicates when they have the same source samples (same source group), are
# the same organism (same gemsparcl cluster) and were deposited by 2 or more studies.

DUPLICATES_COLUMNS = [
    "duplicate_id", "source_group_id", "gemsparcl_cluster", "n_genomes", "n_studies",
    "declared_runs_match", "genomes", "studies", "center_names",
]


@dataclass
class DuplicateGroup:
    """All genomes of one organism from one source group, deposited by 2 or more studies."""

    duplicate_id: str
    source_group_id: str
    gemsparcl_cluster: str
    genomes: List[str]
    studies: List[str]
    center_names: List[str]
    declared_runs_match: str


def _compare_declared_runs(genomes: List[GenomeRecord]) -> str:
    """Compare the runs the genomes list in ENA (their declared_runs), for the
    declared_runs_match column of duplicates.tsv:

        same       every genome lists runs, and the lists are the same
        different  every genome lists runs, but the lists are not all the same
        unknown    at least one genome lists no runs

    The result is for information only: it doesn't decide whether genomes are
    duplicates, because different runs of the same source sample count as the same
    source data."""
    run_sets = {frozenset(genome.declared_runs) for genome in genomes}
    if frozenset() in run_sets:
        return "unknown"
    return "same" if len(run_sets) == 1 else "different"


def _from_other_study(a: GenomeRecord, b: GenomeRecord) -> bool:
    """True when both genomes have a study, and the studies differ."""
    return bool(a.study_accession and b.study_accession
                and a.study_accession != b.study_accession)


def _organism_verdict(record: GenomeRecord, members: List[GenomeRecord]) -> str:
    """Return the phase 2 duplicate_status of one genome (record): compare its gemsparcl
    cluster with the clusters of the genomes from other studies in its source group."""
    if not record.gemsparcl_cluster:
        return DUP_NO_CLUSTER
    others = [m for m in members if _from_other_study(record, m)]
    if any(m.gemsparcl_cluster == record.gemsparcl_cluster for m in others):
        return DUP_DUPLICATE
    if any(not m.gemsparcl_cluster for m in others):
        return DUP_OTHER_STUDY_NO_CLUSTER
    return DUP_NOT_DUPLICATE


def assign_duplicates(records: List[GenomeRecord], studies_by_group_id: StudiesByGroup
                      ) -> List[DuplicateGroup]:
    """Set duplicate_status for every genome in a source group with 2 or more studies;
    return the duplicate groups."""
    members_by_group = {}
    for record in records:
        if _multi_study(studies_by_group_id, record.source_group_id):
            members_by_group.setdefault(record.source_group_id, []).append(record)

    duplicates = []
    for group_id, members in sorted(members_by_group.items()):
        for record in members:
            record.duplicate_status = _organism_verdict(record, members)

        by_cluster = {}
        for record in members:
            if record.gemsparcl_cluster and record.study_accession:
                by_cluster.setdefault(record.gemsparcl_cluster, []).append(record)
        for gemsparcl_cluster, same in sorted(by_cluster.items()):
            studies = sorted({r.study_accession for r in same})
            if len(studies) < 2:
                continue
            duplicates.append(DuplicateGroup(
                # From the unversioned accessions, so a new version keeps the same id.
                duplicate_id=_short_id("dup_", sorted(r.genome_accession for r in same)),
                source_group_id=group_id,
                gemsparcl_cluster=gemsparcl_cluster,
                genomes=sorted(versioned(r) for r in same),
                studies=studies,
                center_names=sorted({r.center_name for r in same if r.center_name}),
                declared_runs_match=_compare_declared_runs(same),
            ))
    return duplicates


def write_duplicates_tsv(path: str, duplicates: List[DuplicateGroup]) -> None:
    """Write duplicates.tsv: one row per duplicate group."""
    _write_tsv(path, DUPLICATES_COLUMNS, [
        [dup.duplicate_id, dup.source_group_id, dup.gemsparcl_cluster,
         str(len(dup.genomes)), str(len(dup.studies)), dup.declared_runs_match,
         _join(dup.genomes), _join(dup.studies), _join(dup.center_names)]
        for dup in sorted(duplicates, key=lambda d: d.duplicate_id)])
