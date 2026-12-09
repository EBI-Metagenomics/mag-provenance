import re
from dataclasses import dataclass, field, replace
from typing import Dict, Iterable, List, Optional, Set, Tuple

from .ena_portal_client import EnaClient, Row


# ---------------------------------------------------------------------------
# Input accessions (phase 1)
# ---------------------------------------------------------------------------

TYPE_GCA = "GCA"
TYPE_ERZ = "ERZ"
TYPE_WGS = "WGS"
TYPE_INVALID = "invalid"

# A WGS set is a 4- or 6-letter prefix, a 2-digit version, then zeros. ENA rejects the
# short form (CALBOS01), so the script pads it.
# GCF_ (RefSeq) is not accepted: ENA does not hold RefSeq, and one GCF_ in a batch makes
# ENA reject the whole batch.
RE_GCA_ACCESSION = re.compile(r"^GCA_[0-9]{9}$")
RE_ERZ_ACCESSION = re.compile(r"^ERZ[0-9]+$")
RE_WGS_ACCESSION = re.compile(r"^[A-Z]{4}([A-Z]{2})?[0-9]{2}0{6,9}$")
RE_WGS_ACCESSION_SHORT = re.compile(r"^[A-Z]{4}([A-Z]{2})?[0-9]{2}$")

# Zeros to add to a short WGS accession, by its length: AAAA02 -> AAAA02000000,
# CALBOS01 -> CALBOS010000000.
WGS_PAD = {6: "0" * 6, 8: "0" * 7}


@dataclass(frozen=True)
class Accession:
    """One input line: what the user wrote (raw), its type (GCA, ERZ, WGS or invalid), and
    the form sent to ENA (query)."""

    raw: str
    accession_type: str
    query: str


def classify_accession(raw: str) -> Accession:
    """Check one line of the accessions file and return the accession to send to ENA.

    Accepted: a GCA assembly, an ERZ analysis, or a WGS set. Examples:

        GCA_937896655.1  -> GCA_937896655    version removed; ENA's latest version is used
        ERZ21930252      -> ERZ21930252
        CALBOS01         -> CALBOS010000000  padded with zeros; ENA rejects the short form

    Anything else, such as a typo or a GCF_ accession, gets type "invalid". The run carries
    on, and the line appears in mags.tsv as invalid_accession.
    """
    original = raw.strip()
    unversioned = split_version(original.upper())[0]

    if RE_GCA_ACCESSION.match(unversioned):
        return Accession(raw=original, accession_type=TYPE_GCA, query=unversioned)
    if RE_ERZ_ACCESSION.match(unversioned):
        return Accession(raw=original, accession_type=TYPE_ERZ, query=unversioned)
    if RE_WGS_ACCESSION.match(unversioned):
        return Accession(raw=original, accession_type=TYPE_WGS, query=unversioned)
    if RE_WGS_ACCESSION_SHORT.match(unversioned):
        return Accession(raw=original, accession_type=TYPE_WGS,
                         query=unversioned + WGS_PAD[len(unversioned)])
    return Accession(raw=original, accession_type=TYPE_INVALID, query="")


# ---------------------------------------------------------------------------
# Looking up each input genome in ENA (phase 1)
# ---------------------------------------------------------------------------

# Values of the source_sample_status column in mags.tsv:
#   traced                every derived_from link led to a source sample
#   partly_traced         some links led to source samples, but at least one did not, so
#                         the genome gets no source group
#   mag_sample_not_found  the genome's ENA record names no sample (e.g. the reference
#                         genome GCA_000001405), or names one that ENA's search doesn't
#                         find (e.g. the NCBI sample SAMN30429671)
#   no_derived_from       the MAG sample's derived_from is empty or holds no accession
#                         (e.g. "missing")
#   source_not_found      derived_from names an accession, but no sample with runs was
#                         found behind it: ENA's search doesn't find that accession (e.g.
#                         the suppressed sample ERS950426), or it is a sample with no
#                         runs and nothing further back (e.g. SRS1615213)
#   trace_too_long        no sample with runs within MAX_TRACE_STEPS (10) steps
#   not_a_mag             ENA's assembly_type is in NON_MAG_ASSEMBLY_TYPES
#   repeated_input        the same genome as an earlier input line
#   accession_not_found   a GCA, ERZ or WGS accession that ENA's search doesn't find,
#                         because it doesn't exist or isn't public (e.g. suppressed)
#   invalid_accession     not a GCA, ERZ or WGS accession, e.g. GCF_000001405
STATUS_TRACED = "traced"
STATUS_PARTLY_TRACED = "partly_traced"
STATUS_MAG_SAMPLE_NOT_FOUND = "mag_sample_not_found"
STATUS_NO_DERIVED_FROM = "no_derived_from"
STATUS_SOURCE_NOT_FOUND = "source_not_found"
STATUS_TRACE_TOO_LONG = "trace_too_long"
STATUS_NOT_A_MAG = "not_a_mag"
STATUS_REPEATED_INPUT = "repeated_input"
STATUS_ACCESSION_NOT_FOUND = "accession_not_found"
STATUS_INVALID = "invalid_accession"

# ENA assembly_type values that are not MAGs. These genomes get not_a_mag and are not
# traced. Any other value, or none, counts as a MAG: a genome is left out only when ENA
# says it isn't one.
NON_MAG_ASSEMBLY_TYPES = frozenset({
    "clone or isolate",                                  # grown in culture
    "environmental single-cell amplified genome (sag)",  # from a single cell
    "primary metagenome",                                # a whole metagenome assembly
    "metatranscriptome",                                 # assembled from RNA
    "covid-19 outbreak",                                 # a SARS-CoV-2 genome
    "clinical isolate assembly",                         # an isolate from a patient
})

# The fields requested from each ENA endpoint. Each endpoint has different fields, and
# asking for one it doesn't have gets HTTP 400, so each has its own list.
ASSEMBLY_FIELDS = [
    "accession", "version", "study_accession", "center_name", "sample_accession",
    "run_accession", "binning_software", "assembly_software", "completeness_score",
    "contamination_score", "assembly_type", "last_updated", "tax_id", "scientific_name",
]
ANALYSIS_FIELDS = [
    "analysis_accession", "study_accession", "center_name",
    "sample_accession", "run_accession", "binning_software", "assembly_software",
    "completeness_score", "contamination_score", "assembly_type", "last_updated",
    "tax_id", "scientific_name",
    # Where ENA keeps an ERZ analysis's sequence: generated_ftp (e.g. for ERZ10779886)
    # or, when that is empty, submitted_ftp (e.g. for ERZ21930252). Used for the
    # download link in organism_check_candidates.tsv, because ENA's FASTA download
    # doesn't work for ERZ analyses.
    "generated_ftp", "submitted_ftp",
]
WGS_FIELDS = [
    "accession", "assembly_accession", "study_accession",
    "sample_accession", "run_accession", "assembly_type", "last_updated",
    "tax_id", "scientific_name",
]


@dataclass
class GenomeRecord:
    """One genome, as one row of mags.tsv. The field names are the column names.

    Read from ENA: the study, center, software, quality scores, taxonomy and fasta_ftp.
    Added by the script: sequence_check, sequence_md5, source_sample_status,
    source_samples, source_group_id, duplicate_status and gemsparcl_cluster (set in
    phase 2).

    version and assembly_accession are not written to mags.tsv: the version is added to
    genome_accession (GCA_937896655.1), and assembly_accession (the GCA of a WGS set,
    e.g. GCA_937896655 for CALBOS01) is only used to look the set up.
    """

    genome_accession: str
    input_accession: str
    source_sample_status: str
    version: str = ""
    mag_sample: str = ""
    study_accession: str = ""
    center_name: str = ""
    last_updated: str = ""
    assembly_software: str = ""
    binning_software: str = ""
    completeness_score_submitter: str = ""
    contamination_score_submitter: str = ""
    assembly_type: str = ""
    assembly_accession: str = ""
    tax_id: str = ""
    scientific_name: str = ""
    fasta_ftp: str = ""
    declared_runs: List[str] = field(default_factory=list)
    source_samples: List[str] = field(default_factory=list)
    source_group_id: str = ""
    duplicate_status: str = ""
    gemsparcl_cluster: str = ""
    sequence_check: str = ""
    sequence_md5: str = ""


# {source_group_id: the study accessions of its genomes}
StudiesByGroup = Dict[str, Set[str]]
# {checksum: the genomes with that sequence}, for sets of 2 or more identical genomes
IdenticalSets = Dict[str, List[GenomeRecord]]


# Where to look up each type of input accession: (ENA endpoint, fields to request, column
# that holds the accession). For example, ERZ21930252 is searched in "analysis" and comes
# back in the "analysis_accession" column. An accession sent to the wrong endpoint gets
# HTTP 400.
ENDPOINTS = {
    TYPE_GCA: ("assembly", ASSEMBLY_FIELDS, "accession"),
    TYPE_ERZ: ("analysis", ANALYSIS_FIELDS, "analysis_accession"),
    TYPE_WGS: ("wgs_set", WGS_FIELDS, "accession"),
}


# ENA fields copied into GenomeRecord as they are, under the same name.
_COPIED_FIELDS = [
    "version", "study_accession", "center_name", "last_updated", "assembly_software",
    "binning_software", "assembly_type", "assembly_accession", "tax_id", "scientific_name",
]
# The quality scores get a new name, to show in mags.tsv that they are the submitter's own.
_RENAMED_FIELDS = {
    "completeness_score": "completeness_score_submitter",
    "contamination_score": "contamination_score_submitter",
}


def _row_to_record(row: Row, acc_key: str) -> GenomeRecord:
    """Turn one row from the assembly, analysis or wgs_set endpoint into a GenomeRecord.

    source_sample_status starts empty, and is set later to not_a_mag or to the result of
    tracing. run_accession can list several runs separated by ";" or ","; they become
    declared_runs.
    """
    declared = [r.strip() for r in re.split(r"[;,]", row.get("run_accession", ""))
                if r.strip()]
    return GenomeRecord(
        genome_accession=row.get(acc_key, ""),
        input_accession="",
        source_sample_status="",
        mag_sample=row.get("sample_accession", ""),
        declared_runs=declared,
        fasta_ftp=row.get("generated_ftp") or row.get("submitted_ftp", ""),
        **{name: row.get(name, "") for name in _COPIED_FIELDS},
        **{attr: row.get(name, "") for name, attr in _RENAMED_FIELDS.items()}
    )


def _version_key(value: Optional[str]) -> int:
    """Turn a version into a number, so version 10 counts as newer than 9 (as text, "10"
    sorts before "9"). A missing version gives -1."""
    try:
        return int(value)
    except (TypeError, ValueError):
        return -1


def _fetch_genomes(client: EnaClient, accession_type: str,
                   accessions: Optional[List[str]] = None,
                   query: Optional[str] = None) -> Dict[str, GenomeRecord]:
    """Fetch genomes of one type (TYPE_GCA, TYPE_ERZ or TYPE_WGS) by accession list or
    search query.

    ENA returns one row per version; only the latest is kept. Returns
    {unversioned accession: GenomeRecord}.
    """
    result, fields, acc_key = ENDPOINTS[accession_type]
    latest = {}
    for row in client.search(result, fields, query=query, accessions=accessions):
        record = _row_to_record(row, acc_key)
        current = latest.get(record.genome_accession)
        if current is None or _version_key(record.version) > _version_key(current.version):
            latest[record.genome_accession] = record
    return latest


def lookup_genomes(client: EnaClient, accessions: List[Accession]
                   ) -> Dict[str, GenomeRecord]:
    """Look up every input accession in ENA.

    Returns {input line: GenomeRecord}, one per line. A line that can't be looked up
    still gets a record, with source_sample_status saying why (invalid_accession,
    accession_not_found, repeated_input), so every input accession appears in mags.tsv
    (an exact repeat of a line is skipped when the file is read).
    """
    records = {}
    wanted = []
    for accession in accessions:
        if accession.accession_type == TYPE_INVALID:
            records[accession.raw] = GenomeRecord(
                genome_accession=accession.raw,
                input_accession=accession.raw,
                source_sample_status=STATUS_INVALID,
            )
        else:
            wanted.append(accession)

    if not wanted:
        return records

    # Look up each distinct accession once: {accession sent to ENA: record}.
    found = {}
    for accession_type in ENDPOINTS:
        queries = sorted({a.query for a in wanted if a.accession_type == accession_type})
        if not queries:
            continue
        if accession_type != TYPE_WGS:
            found.update(_fetch_genomes(client, accession_type, accessions=queries))
            continue
        # ENA rejects a WGS set with a 4-letter prefix (e.g. NVUE02000000) in an accession
        # list, with HTTP 400 for the whole request, but finds it with a query.
        for start in range(0, len(queries), client.batch_size):
            query = " OR ".join('accession="%s"' % q
                                for q in queries[start:start + client.batch_size])
            found.update(_fetch_genomes(client, accession_type, query=query))

    # The wgs_set endpoint has no center, software or quality fields, so a WGS set is
    # replaced by the record of its GCA (its assembly_accession).
    wgs_gcas = {a.query: found[a.query].assembly_accession.strip()
                for a in wanted
                if a.accession_type == TYPE_WGS and a.query in found
                and found[a.query].assembly_accession.strip()}
    if wgs_gcas:
        upgraded = _fetch_genomes(client, TYPE_GCA,
                                  accessions=sorted(set(wgs_gcas.values())))
        for query, gca in wgs_gcas.items():
            if gca in upgraded:
                found[query] = upgraded[gca]

    # One record per input line. When two lines give the same genome (GCA_937896655 and
    # GCA_937896655.1, or CALBOS01 and its GCA_937896655), the later line gets
    # repeated_input.
    taken = set()
    for accession in wanted:
        record = found.get(accession.query)
        if record is None:
            record = GenomeRecord(genome_accession=accession.query, input_accession="",
                                  source_sample_status=STATUS_ACCESSION_NOT_FOUND)
        if record.genome_accession in taken:
            record = GenomeRecord(genome_accession=record.genome_accession,
                                  version=record.version, input_accession="",
                                  source_sample_status=STATUS_REPEATED_INPUT)
        taken.add(record.genome_accession)
        records[accession.raw] = replace(record, input_accession=accession.raw)

    _label_non_mags(records.values())
    return records


def _label_non_mags(records: Iterable[GenomeRecord]) -> None:
    """Set source_sample_status to not_a_mag for genomes whose assembly_type is in
    NON_MAG_ASSEMBLY_TYPES."""
    for record in records:
        if (not record.source_sample_status
                and (record.assembly_type or "").lower() in NON_MAG_ASSEMBLY_TYPES):
            record.source_sample_status = STATUS_NOT_A_MAG


def versioned(record: GenomeRecord) -> str:
    """GCA_937896655 at version 1 is written as GCA_937896655.1."""
    if record.version:
        return record.genome_accession + "." + record.version
    return record.genome_accession


def split_version(accession: str) -> Tuple[str, str]:
    """GCA_937896655.1 -> ("GCA_937896655", "1")."""
    base, dot, version = accession.rpartition(".")
    if dot and version.isdigit():
        return base, version
    return accession, ""
