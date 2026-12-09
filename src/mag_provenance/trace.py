import hashlib
from collections import Counter
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Set, Tuple

from .common import LOG, _dedupe
from .ena_portal_client import (EnaClient, RE_BIOSAMPLE, RE_RANGE, RE_RUN, RE_SECONDARY,
                                Row)
from .input_genomes import (GenomeRecord, STATUS_MAG_SAMPLE_NOT_FOUND, STATUS_NOT_A_MAG,
                            STATUS_NO_DERIVED_FROM, STATUS_PARTLY_TRACED,
                            STATUS_SOURCE_NOT_FOUND, STATUS_TRACED,
                            STATUS_TRACE_TOO_LONG, StudiesByGroup, TYPE_ERZ, TYPE_GCA,
                            _fetch_genomes, _label_non_mags)
from .checksums import SEQ_DUPLICATE


# ---------------------------------------------------------------------------
# Reading derived_from values (phase 1)
# ---------------------------------------------------------------------------
#
# Each MAG has its own sample record in ENA. Its `related_sample_accession` field lists
# the samples the MAG was made from, for example:
#
#     SAMEA2622837:derived_from;SAMEA2622733:derived_from
#
# Submitters fill this in by hand, so the accessions come in four types:
#
#   SAMEA2622837            a BioSample accession
#   ERS492926               the same sample's ERS accession (SRS... or DRS... for
#                           samples from NCBI or DDBJ). Every sample has both, and a
#                           search for one does not find records that used the other,
#                           so the script searches with both.
#   ERR982800               a sequencing run instead of a sample. The script looks up
#                           which sample the run belongs to.
#   ERS9142775-ERS9142786   a range: all 12 samples from ERS9142775 to ERS9142786.
#                           ENA's form for MAG samples (checklist ERC000047) allows
#                           ranges of samples or of runs. Each one is traced. A range
#                           longer than MAX_RANGE_SIZE is kept as written, as one
#                           source sample.
#
# A MAG assembled from several samples lists all of them, in no fixed order.

PARENT_SAMPLE = "sample"
PARENT_RUN = "run"
PARENT_RANGE = "range"
PARENT_UNPARSABLE = "unparsable"

RELATION_DERIVED_FROM = "derived_from"

# The most accessions a range is expanded into, so a typo such as
# ERS9142775-ERS9942786 can't send thousands of requests to ENA. A longer range is
# kept as written, as one source sample, with a warning.
MAX_RANGE_SIZE = 1000

# Spaces, tabs and quotes that submitters sometimes leave around a value,
# e.g. ' "SAMEA2622837" '.
_STRIP_CHARS = ' \t"\''


@dataclass(frozen=True)
class ParentValue:
    """One derived_from value as written (raw), and its type (parent_type): PARENT_SAMPLE,
    PARENT_RUN, PARENT_RANGE or PARENT_UNPARSABLE."""

    raw: str
    parent_type: str


def classify_parent(token: str) -> str:
    """Return the type of one derived_from value:

        SAMEA2622837, ERS492926   -> PARENT_SAMPLE
        ERR982800                 -> PARENT_RUN         its sample is looked up later
        ERS9142775-ERS9142786     -> PARENT_RANGE       expanded into samples or runs
                                                       when traced
        anything else             -> PARENT_UNPARSABLE
    """
    if RE_BIOSAMPLE.match(token) or RE_SECONDARY.match(token):
        return PARENT_SAMPLE
    if RE_RUN.match(token):
        return PARENT_RUN
    if RE_RANGE.match(token):
        return PARENT_RANGE
    return PARENT_UNPARSABLE


def expand_range(token: str) -> List[str]:
    """Return every accession in a range, or [] if it has more than MAX_RANGE_SIZE
    accessions:

        ERS9142775-ERS9142777      -> ["ERS9142775", "ERS9142776", "ERS9142777"]
        ERS9142777-ERS9142775      -> the same (written end first)
        SAMD00202456-SAMD00202458  -> ["SAMD00202456", "SAMD00202457", "SAMD00202458"]
                                      (leading zeros kept)
    """
    prefix, first, last = RE_RANGE.match(token).groups()
    if int(last) < int(first):
        first, last = last, first
    start, end = int(first), int(last)
    if end - start + 1 > MAX_RANGE_SIZE:
        return []
    return ["%s%0*d" % (prefix, len(first), number) for number in range(start, end + 1)]


def parse_related_field(value: Optional[str]) -> List[ParentValue]:
    """Return the derived_from values of a related_sample_accession field.

        "SAMEA2622837:derived_from;SAMEA2622733:derived_from"
        -> [ParentValue("SAMEA2622837", PARENT_SAMPLE),
            ParentValue("SAMEA2622733", PARENT_SAMPLE)]

    Entries with any other relation are skipped. Values keep the order they were written
    in (fingerprint() sorts them later).

    A value that isn't an accession, such as "missing", is kept as PARENT_UNPARSABLE,
    so the MAG is never marked traced: at best it is partly_traced.
    """
    if not value:
        return []
    out = []
    for chunk in value.split(";"):
        entry = chunk.strip(_STRIP_CHARS)
        if not entry or ":" not in entry:
            continue
        token, _, found_relation = entry.rpartition(":")
        token = token.strip(_STRIP_CHARS)
        if found_relation.strip(_STRIP_CHARS) != RELATION_DERIVED_FROM or not token:
            continue
        out.append(ParentValue(raw=token, parent_type=classify_parent(token)))
    return out


# ---------------------------------------------------------------------------
# Tracing each MAG sample back to its source samples (phase 1)
# ---------------------------------------------------------------------------
#
# A MAG has its own sample record in ENA, but the sequencing data is not stored under it.
# Its derived_from field names the sample(s) the MAG was built from. The script follows
# these links until it reaches a sample that has runs (the sequencing data): that sample
# is a source sample. A link can also name a run directly; its sample is then the source
# sample.
#
#   SAMEA112717052 (MAG sample) -> SAMEA3504092 (has run ERR982800)
#   SAMEA112374585 (MAG sample) -> ERR982800 (a run of SAMEA3504092)
#   Both MAGs have the source sample SAMEA3504092.
#
# A linked sample without runs is followed further back through its own derived_from.
# A sample with runs ends the trace, even if it has a derived_from of its own, because
# that link points to where the material came from (e.g. the host), not to more data.
# When derived_from names several samples, each is followed, and the MAG gets all the
# source samples they lead to.
#
# Each step looks up all MAG samples together (one search for runs, one for samples),
# not one MAG at a time.

SAMPLE_FIELDS = ["sample_accession", "secondary_sample_accession",
                 "related_sample_accession"]
READ_RUN_FIELDS = ["run_accession", "sample_accession", "secondary_sample_accession"]

# The most derived_from steps followed back from a MAG sample, so a very long chain can't
# keep sending requests. Loops (A's derived_from names B, and B's names A) end without
# this limit: a sample already looked up for a MAG is not looked up again.
MAX_TRACE_STEPS = 10


@dataclass
class TraceResult:
    """What was found by tracing one MAG sample, e.g. SAMEA112717052:

    source_samples  ["SAMEA3504092"]
    search_keys     {"SAMEA3504092", "ERS811241"}: every accession of the source samples,
                    and any range written in derived_from (e.g. ERS9142775-ERS9142786)
    runs            ["ERR982800"]: the runs of the source samples
    status          "traced": the source_sample_status

    search_keys and runs are used only for the reverse lookup: finding other genomes
    from the same source samples.
    """

    source_samples: List[str] = field(default_factory=list)
    search_keys: Set[str] = field(default_factory=set)
    runs: List[str] = field(default_factory=list)
    status: str = ""


def _both_forms(row: Row) -> List[str]:
    """The two accessions ENA gives for one sample: its BioSample accession and its ERS
    accession."""
    return [row.get("sample_accession", "").strip(),
            row.get("secondary_sample_accession", "").strip()]


def _canonical_sample(row: Row, fallback: str = "") -> str:
    """Return the one accession the script uses for this sample, so the same sample is
    always written the same way: its BioSample accession (SAMEA2622837) if ENA gives one,
    otherwise its ERS accession (ERS492926), otherwise fallback (the value as written in
    derived_from).
    """
    biosample, secondary = _both_forms(row)
    return biosample or secondary or fallback


def _index_samples_by_either_form(rows: List[Row]) -> Dict[str, Row]:
    """Index sample rows under both of their accessions, so a lookup by either accession
    finds the row."""
    index = {}
    for row in rows:
        for form in _both_forms(row):
            if form:
                index.setdefault(form, row)
    return index


def _index_runs(rows: List[Row]) -> Tuple[Dict[str, Row], Dict[str, List[Row]]]:
    """Make two lookups from read_run rows: by run (ERR982800 -> its row) and by sample
    (SAMEA3504092 or ERS811241 -> the rows of all its runs)."""
    by_run = {}
    by_sample = {}
    for row in rows:
        run = row.get("run_accession", "").strip()
        if run:
            by_run.setdefault(run, row)
        for form in _both_forms(row):
            if form:
                by_sample.setdefault(form, []).append(row)
    return by_run, by_sample


class _Trace:
    """The tracing of one MAG sample: what it has found so far (result), the links to
    look up in the next step (to_look_up), and the samples already looked up (visited)."""

    def __init__(self, mag_sample: str) -> None:
        self.result = TraceResult()
        self.visited = {mag_sample}
        self.to_look_up = []
        # A derived_from value that is not an accession (e.g. "missing").
        self.saw_unparsable = False
        # A link that never reaches a sample with runs.
        self.saw_missing_parent = False
        # The MAG had a sample or run to look up. If no source sample is found, this
        # gives source_not_found instead of no_derived_from.
        self.followed_link = False
        # ENA's search doesn't find the MAG sample.
        self.mag_sample_missing = False
        # Ranges longer than MAX_RANGE_SIZE, kept as written instead of split into samples.
        self.unexpanded_ranges = set()

    def add_source(self, canonical: str, search_keys: Iterable[str] = (),
                   runs: Iterable[str] = ()) -> None:
        if canonical and canonical not in self.result.source_samples:
            self.result.source_samples.append(canonical)
        self.result.search_keys.update(form for form in search_keys if form)
        for run in runs:
            if run and run not in self.result.runs:
                self.result.runs.append(run)

    def enqueue(self, parent: ParentValue) -> None:
        """Add one derived_from value of the MAG sample to the trace, according to its
        type:

            SAMEA3504092, ERR982800   a sample or run: looked up in the next step
            ERS9142775-ERS9142786     a range: split into single samples (or runs),
                                      and each one is looked up
            missing                   not an accession: skipped, and the MAG's status
                                      says why
        """
        if parent.parent_type == PARENT_RANGE:
            members = expand_range(parent.raw)
            if not members:
                self.unexpanded_ranges.add(parent.raw)
                self.add_source(parent.raw, search_keys=[parent.raw])
                return
            # ENA matches the exact text, so a MAG that writes this same range is found
            # only by searching for the range itself, not for its samples.
            self.result.search_keys.add(parent.raw)
            for member in members:
                self.enqueue(ParentValue(member, classify_parent(member)))
        elif parent.parent_type == PARENT_UNPARSABLE:
            self.saw_unparsable = True
        elif parent.raw not in self.visited:
            self.visited.add(parent.raw)
            self.to_look_up.append(parent)
            self.followed_link = True

    def finish(self) -> TraceResult:
        """Set the status and return the result.

        If at least one source sample was found, the status is traced, or partly_traced
        if some other link could not be followed.

        If none was found, the status gives the reason. When more than one reason
        applies, the first of these is used: mag_sample_not_found, trace_too_long,
        source_not_found, no_derived_from.
        """
        unfinished = bool(self.to_look_up)
        if self.result.source_samples:
            partial = self.saw_unparsable or self.saw_missing_parent or unfinished
            self.result.status = STATUS_PARTLY_TRACED if partial else STATUS_TRACED
        elif self.mag_sample_missing:
            self.result.status = STATUS_MAG_SAMPLE_NOT_FOUND
        elif unfinished:
            self.result.status = STATUS_TRACE_TOO_LONG
        elif self.saw_missing_parent or self.followed_link:
            self.result.status = STATUS_SOURCE_NOT_FOUND
        else:
            self.result.status = STATUS_NO_DERIVED_FROM
        return self.result


def trace_source_samples(client: EnaClient, mag_samples: Iterable[str]
                         ) -> Dict[str, TraceResult]:
    """Trace each MAG sample back to its source samples.

    Returns {MAG sample: TraceResult}, with an entry for every MAG sample, including
    those that could not be traced (their status says why).
    """
    wanted = _dedupe(s.strip() for s in mag_samples if s and s.strip())
    if not wanted:
        return {}

    traces = {sample: _Trace(sample) for sample in wanted}

    # Fetch the ENA records of all MAG samples, up to 500 per request, and read their
    # derived_from links.
    index = _index_samples_by_either_form(
        client.search("sample", SAMPLE_FIELDS, accessions=wanted))
    for mag_sample, trace in traces.items():
        row = index.get(mag_sample)
        if row is None:
            trace.mag_sample_missing = True
            continue
        trace.visited.update(form for form in _both_forms(row) if form)
        for parent in parse_related_field(row.get("related_sample_accession")):
            trace.enqueue(parent)

    for depth in range(1, MAX_TRACE_STEPS + 1):
        step_links = {parent.raw for trace in traces.values()
                      for parent in trace.to_look_up}
        if not step_links:
            break
        LOG.debug("tracing source samples, step %s: looking up %s accession(s)",
                  depth, len(step_links))

        by_run, by_sample = _index_runs(
            client.search("read_run", READ_RUN_FIELDS, accessions=sorted(step_links)))

        without_runs = {}
        for mag_sample, trace in traces.items():
            current, trace.to_look_up = trace.to_look_up, []
            for parent in current:
                if parent.parent_type == PARENT_RUN:
                    row = by_run.get(parent.raw)
                    if row is None or not _canonical_sample(row):
                        # The link names a run that ENA's search doesn't find. A
                        # run has no derived_from of its own, so this link can't be
                        # followed further.
                        trace.saw_missing_parent = True
                        continue
                    # Look up the run's sample in the next step. That also gives the
                    # sample's other runs, which other MAGs may name instead: e.g.
                    # SAMEA112376089 (MAG sample) names ERR1614694, one of the 8 runs of
                    # SAMEA4427029 (source sample).
                    trace.enqueue(ParentValue(_canonical_sample(row), PARENT_SAMPLE))
                    continue
                rows = by_sample.get(parent.raw)
                if rows:
                    trace.add_source(
                        _canonical_sample(rows[0], fallback=parent.raw),
                        search_keys=_both_forms(rows[0]) + [parent.raw],
                        runs=[r.get("run_accession", "").strip() for r in rows],
                    )
                else:
                    without_runs.setdefault(parent.raw, []).append(mag_sample)

        if not without_runs:
            continue
        # Samples without runs: read their own derived_from links, to follow in the next
        # step.
        parents = _index_samples_by_either_form(
            client.search("sample", SAMPLE_FIELDS, accessions=sorted(without_runs)))
        for token in sorted(without_runs):
            row = parents.get(token)
            for mag_sample in without_runs[token]:
                trace = traces[mag_sample]
                if row is None:
                    trace.saw_missing_parent = True
                    continue
                trace.visited.update(form for form in _both_forms(row) if form)
                links = parse_related_field(row.get("related_sample_accession"))
                for parent in links:
                    trace.enqueue(parent)
                if all(parent.parent_type == PARENT_UNPARSABLE for parent in links):
                    # No runs and no derived_from to follow (e.g. SRS1615213): this link
                    # leads nowhere.
                    trace.saw_missing_parent = True

    unexpanded = Counter(token for trace in traces.values()
                         for token in trace.unexpanded_ranges)
    for token, mag_samples in sorted(unexpanded.items()):
        LOG.warning("range %s in derived_from has more than %s accessions, so it is "
                    "kept as written, as one source sample (named by %s MAG sample(s))",
                    token, MAX_RANGE_SIZE, mag_samples)

    unfinished = sum(1 for trace in traces.values() if trace.to_look_up)
    if unfinished:
        LOG.warning("%s MAG sample(s) still had links to follow after %s steps; they are "
                    "marked trace_too_long or partly_traced",
                    unfinished, MAX_TRACE_STEPS)

    return {mag_sample: trace.finish() for mag_sample, trace in traces.items()}


# ---------------------------------------------------------------------------
# Reverse lookup: finding other genomes from the same source samples (phase 1)
# ---------------------------------------------------------------------------
#
# Tracing goes back from a MAG to its source samples. The reverse lookup goes the other
# way, from the source samples to every genome built from them, because the genomes
# other studies built from them are usually not in the input list. ENA is searched for
# every sample whose derived_from names a source sample. ENA matches only the exact
# accession written, and submitters name the same sample in different ways, so each of
# them is searched. For SAMEA2622837:
#
#   SAMEA2622837   its BioSample accession
#   ERS492926      its ERS accession
#   ERR599156      one of its runs
#
# A range in derived_from (e.g. ERS9142775-ERS9142786) is searched both as written and
# through the samples in it.
#
# A sample found this way that has no MAG (e.g. a bin) becomes a search key in the next
# step, because MAGs can name the bin instead of the source sample. This repeats for up
# to MAX_TRACE_STEPS steps.

def build_derived_from_query(keys: Iterable[str]) -> str:
    """Build the ENA search for samples whose derived_from names any of keys:

        ["SAMEA2622837", "ERS492926"] ->
        related_sample_accession="SAMEA2622837:derived_from" OR
        related_sample_accession="ERS492926:derived_from"

    Unlike a list of accessions, a search can mix SAMEA and ERS accessions."""
    terms = ['related_sample_accession="%s:derived_from"' % key for key in keys]
    return " OR ".join(terms)


def source_search_keys(trace_results: Iterable[TraceResult]) -> List[str]:
    """The accessions and runs of all source samples found, for the reverse lookup. This
    includes partly_traced genomes: some of their links failed, but the source samples
    they have are correct."""
    keys = set()
    for trace_result in trace_results:
        if trace_result.status not in (STATUS_TRACED, STATUS_PARTLY_TRACED):
            continue
        keys.update(form for form in trace_result.search_keys if form)
        keys.update(run for run in trace_result.runs if run)
    return sorted(keys)


def find_samples_derived_from(client: EnaClient, keys: List[str]) -> Dict[str, List[str]]:
    """Search ENA for every sample whose derived_from names one of keys. Returns
    {sample: its accessions}, in the order found; each sample is named by its BioSample
    accession where ENA has one."""
    found = {}
    for start in range(0, len(keys), client.batch_size):
        query = build_derived_from_query(keys[start:start + client.batch_size])
        for row in client.search("sample", SAMPLE_FIELDS, query=query):
            accession = _canonical_sample(row)
            if accession:
                found.setdefault(accession, [form for form in _both_forms(row) if form])
    return found


def find_other_genomes(client: EnaClient, keys: List[str],
                       known_samples: Iterable[str]) -> List[GenomeRecord]:
    """The reverse lookup: search ENA for genomes built from the source samples, step by
    step as described above. keys are the source samples' accessions and runs. The input
    genomes' own samples (known_samples) are skipped."""
    seen = set(known_samples)
    genomes = []
    for depth in range(1, MAX_TRACE_STEPS + 1):
        if not keys:
            break
        found = {sample: accessions
                 for sample, accessions in find_samples_derived_from(client, keys).items()
                 if sample not in seen}
        LOG.debug("reverse lookup, step %s: %s accession(s) searched, %s new "
                  "sample(s) found", depth, len(keys), len(found))
        seen.update(found)
        step_genomes, without_mag = find_genomes_of_samples(client, list(found))
        genomes.extend(step_genomes)
        keys = sorted(accession for sample in without_mag for accession in found[sample])
    return genomes


def find_genomes_of_samples(client: EnaClient, samples: List[str]
                            ) -> Tuple[List[GenomeRecord], List[str]]:
    """Find the genomes of samples found by find_samples_derived_from(). Both the
    assembly (GCA) and analysis (ERZ) endpoints are searched, because another study's
    genome can be either. Returns the genomes (non-MAGs included, as not_a_mag) and the
    samples with no MAG."""
    by_sample = {}
    for start in range(0, len(samples), client.batch_size):
        chunk = samples[start:start + client.batch_size]
        query = " OR ".join('sample_accession="%s"' % s for s in chunk)
        for accession_type in (TYPE_GCA, TYPE_ERZ):
            for record in _fetch_genomes(client, accession_type, query=query).values():
                by_sample.setdefault(record.mag_sample, []).append(record)

    genomes, without_mag = [], []
    for sample in samples:
        records = by_sample.get(sample, [])
        _label_non_mags(records)
        mags = [r for r in records if r.source_sample_status != STATUS_NOT_A_MAG]
        # A MAG submitted as an ERZ analysis also has a GCA under the same sample (e.g.
        # ERZ21930820 and GCA_963687975 under SAMEA114724776), so ERZs are kept only
        # when the sample has no GCA.
        gcas = [r for r in mags if r.genome_accession.startswith("GCA_")]
        genomes.extend(gcas or mags)
        genomes.extend(r for r in records if r.source_sample_status == STATUS_NOT_A_MAG)
        if not mags:
            without_mag.append(sample)
    return genomes, without_mag


# ---------------------------------------------------------------------------
# Source groups (phase 1)
# ---------------------------------------------------------------------------
#
# Genomes with exactly the same source samples form a source group. Only groups with
# genomes from 2 or more studies can hold duplicates; phase 2 checks those.

# Values of the duplicate_status column.
# Set in phase 1:
#   to_compare              its source group has genomes from 2 or more studies, so
#                           phase 2 compares it
#   single_study            all genomes in its source group are from one study, so it
#                           isn't compared (e.g. several same-species bins from one
#                           sample, deposited by one study)
#   duplicate_sequence      another input genome has the same sequence and was kept for
#                           the comparisons (sequence_check duplicate_kept), so this copy
#                           isn't compared
#   no_source_group         its source_sample_status isn't traced, so it has no source
#                           group and can't be compared
# Set in phase 2, which replaces every to_compare with one of these. The other phase 1
# values stay.
#   duplicate               a genome from another study in its source group is in the
#                           same gemsparcl cluster
#   not_duplicate           every genome from another study in its source group is in
#                           another gemsparcl cluster
#   other_study_no_cluster  no genome from another study is in its cluster, but at least
#                           one of them isn't in the clusters file, so this genome could
#                           still be a duplicate
#   no_cluster              this genome isn't in the gemsparcl clusters file
DUP_DUPLICATE = "duplicate"
DUP_NOT_DUPLICATE = "not_duplicate"
DUP_OTHER_STUDY_NO_CLUSTER = "other_study_no_cluster"
DUP_NO_CLUSTER = "no_cluster"
DUP_TO_COMPARE = "to_compare"
DUP_SINGLE_STUDY = "single_study"
DUP_NO_SOURCE_GROUP = "no_source_group"
DUP_DUPLICATE_SEQUENCE = "duplicate_sequence"


def _short_id(prefix: str, items: Iterable[str]) -> str:
    """A short id that stays the same in every run: prefix plus 12 characters of a hash
    of items."""
    return prefix + hashlib.sha1("|".join(items).encode("utf-8")).hexdigest()[:12]


def fingerprint(source_samples: Iterable[str]) -> str:
    """Return the source group id, made from the sorted source samples, so the same
    samples always give the same id:

        ["SAMEA2622837", "SAMEA2622733"] -> sg_3bd7455b797d

    Sorting matters because the same samples can be listed in either order, even within
    one study: in PRJEB82487, SAMEA117322715 lists SAMEA2622837;SAMEA2622733 and
    SAMEA117322723 lists SAMEA2622733;SAMEA2622837. Both get sg_3bd7455b797d."""
    return _short_id("sg_", sorted(set(sample for sample in source_samples if sample)))


def build_source_groups(records: List[GenomeRecord]) -> StudiesByGroup:
    """Give every fully traced genome its source group id and its phase 1
    duplicate_status. Identical copies (sequence_check duplicate) get no group, so they
    are not compared again. Returns {source_group_id: set of study accessions}."""
    for record in records:
        if record.sequence_check == SEQ_DUPLICATE:
            record.source_group_id = ""
            record.duplicate_status = DUP_DUPLICATE_SEQUENCE
        elif record.source_sample_status == STATUS_TRACED and record.source_samples:
            record.source_group_id = fingerprint(record.source_samples)
        else:
            record.source_group_id = ""
            record.duplicate_status = DUP_NO_SOURCE_GROUP

    studies_by_group_id = studies_by_group(records)
    for record in records:
        if record.source_group_id:
            multi = _multi_study(studies_by_group_id, record.source_group_id)
            record.duplicate_status = DUP_TO_COMPARE if multi else DUP_SINGLE_STUDY
    return studies_by_group_id


def studies_by_group(records: Iterable[GenomeRecord]) -> StudiesByGroup:
    """Return {source_group_id: set of study accessions} for records that have a group id.

    Phase 2 uses this to rebuild the groups from mags.tsv.
    """
    studies = {}
    for record in records:
        if not record.source_group_id:
            continue
        group_studies = studies.setdefault(record.source_group_id, set())
        if record.study_accession:
            group_studies.add(record.study_accession)
    return studies


def _multi_study(studies_by_group_id: StudiesByGroup, group_id: str) -> bool:
    """True when the source group has genomes from 2 or more studies."""
    return len(studies_by_group_id.get(group_id, ())) >= 2
