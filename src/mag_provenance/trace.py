import hashlib
from collections import Counter
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Set, Tuple

from .common import LOG, dedupe
from .ena_portal_client import (EnaClient, RE_BIOSAMPLE, RE_RANGE, RE_RUN, RE_SECONDARY,
                                Row, or_queries)
from .input_genomes import (BINNED_METAGENOME, ERZ_ASSEMBLY, GenomeRecord,
                            STATUS_MAG_SAMPLE_NOT_FOUND, STATUS_NOT_A_MAG,
                            STATUS_NO_DERIVED_FROM, STATUS_PARTLY_TRACED,
                            STATUS_SOURCE_NOT_FOUND, STATUS_TRACED,
                            STATUS_TRACE_TOO_LONG, TYPE_ERZ, TYPE_GCA,
                            fetch_genomes, label_non_mags)
from .checksums import SEQ_DUPLICATE


# ---------------------------------------------------------------------------
# Reading derived_from values (phase 1)
# ---------------------------------------------------------------------------
#
# A MAG sample's related_sample_accession field lists what the MAG was built from, e.g.
# "SAMEA2622837:derived_from;SAMEA2622733:derived_from". Submitters write it by hand, so
# a value can be a sample (SAMEA2622837, or its ERS accession ERS492926), a run
# (ERR982800) or a range (ERS9142775-ERS9142786).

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
    """Return the type of one derived_from value: SAMEA2622837 or ERS492926 ->
    PARENT_SAMPLE, ERR982800 -> PARENT_RUN, ERS9142775-ERS9142786 -> PARENT_RANGE,
    anything else -> PARENT_UNPARSABLE."""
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
    """Return the derived_from values of a related_sample_accession field, in the order
    written; other relations are skipped. A value that isn't an accession, such as
    "missing", is kept as PARENT_UNPARSABLE, so the MAG is at best partly_traced.

        "SAMEA2622837:derived_from;SAMEA2622733:derived_from"
        -> [ParentValue("SAMEA2622837", PARENT_SAMPLE),
            ParentValue("SAMEA2622733", PARENT_SAMPLE)]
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
# Follow derived_from from each MAG sample until a sample with runs: that is a source
# sample. A sample with runs ends the trace, even if it has a derived_from of its own:
# its runs are the sequencing data, and a link further back can only name where the
# material came from. This includes the MAG sample itself: GCA_901458655 is filed under
# SAMEA5534342, which has the run ERR3313661. Each step looks up all MAG samples together.

SAMPLE_FIELDS = ["sample_accession", "secondary_sample_accession",
                 "related_sample_accession"]
READ_RUN_FIELDS = ["run_accession", "sample_accession", "secondary_sample_accession"]

# The most derived_from steps followed back from a MAG sample, so a very long chain can't
# keep sending requests. Loops (A's derived_from names B, and B's names A) end without
# this limit: a sample already looked up for a MAG is not looked up again.
MAX_TRACE_STEPS = 10


@dataclass
class TraceResult:
    """What tracing found for one MAG sample:

        source_samples  the samples with runs it traces back to
        runs            the runs of the source samples
        search_keys     every accession of the source samples, and any range in
                        derived_from (used with runs by the reverse lookup)
        first_samples   the samples without runs that the MAG sample's derived_from
                        names, such as a bin sample (used to find bins with a MAG)
        status          traced, partly_traced, or why the trace failed
    """

    source_samples: List[str] = field(default_factory=list)
    search_keys: Set[str] = field(default_factory=set)
    runs: List[str] = field(default_factory=list)
    first_samples: List[str] = field(default_factory=list)
    status: str = ""


def _both_forms(row: Row) -> List[str]:
    """The two accessions ENA gives for one sample: its BioSample accession and its ERS
    accession."""
    return [row.get("sample_accession", "").strip(),
            row.get("secondary_sample_accession", "").strip()]


def _canonical_sample(row: Row, fallback: str = "") -> str:
    """The one accession used for a sample: its BioSample accession (SAMEA2622837),
    else its ERS accession (ERS492926), else fallback (as written in derived_from)."""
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
        """Add one derived_from value to the trace: a sample or run is looked up in the
        next step, a range is split into its members, and a value that isn't an
        accession is skipped (the status says why)."""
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
        """Set the status: traced, or partly_traced if a link failed, when a source
        sample was found; otherwise the first that applies of mag_sample_not_found,
        trace_too_long, source_not_found, no_derived_from."""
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
    """Trace each MAG sample back to its source samples. Returns {MAG sample:
    TraceResult} for every MAG sample, traced or not."""
    wanted = dedupe(s.strip() for s in mag_samples if s and s.strip())
    if not wanted:
        return {}

    traces = {sample: _Trace(sample) for sample in wanted}

    # A MAG sample with runs is its own source sample; the others are traced through
    # their derived_from links.
    index = _index_samples_by_either_form(
        client.search("sample", SAMPLE_FIELDS, accessions=wanted))
    _, own_runs = _index_runs(client.search("read_run", READ_RUN_FIELDS, accessions=wanted))
    for mag_sample, trace in traces.items():
        row = index.get(mag_sample)
        if row is None:
            trace.mag_sample_missing = True
            continue
        trace.visited.update(form for form in _both_forms(row) if form)
        runs = own_runs.get(mag_sample)
        if runs:
            trace.add_source(_canonical_sample(row, fallback=mag_sample),
                             search_keys=_both_forms(row),
                             runs=[r.get("run_accession", "").strip() for r in runs])
            continue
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
                        # ENA's search doesn't find the run, and a run has no
                        # derived_from to follow.
                        trace.saw_missing_parent = True
                        continue
                    # Look up the run's sample next, to get its other runs: other MAGs
                    # may name another run (SAMEA112376089 names ERR1614694, one of the
                    # 8 runs of SAMEA4427029).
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
        # Samples without runs: follow their own derived_from in the next step.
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
                if depth == 1:
                    trace.result.first_samples.append(_canonical_sample(row))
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
# Find every genome built from the source samples, in two ways:
# - samples whose derived_from names a source sample, by any of the source sample's
#   accessions or runs (ENA matches only the exact text). The search is repeated from
#   each sample found, to reach MAGs made from a bin.
# - genomes filed directly under a source sample.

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
    # A query, unlike a list of accessions, can mix SAMEA and ERS accessions.
    for query in or_queries("related_sample_accession", keys, client.batch_size,
                            suffix=":derived_from"):
        for row in client.search("sample", SAMPLE_FIELDS, query=query):
            accession = _canonical_sample(row)
            if accession:
                found.setdefault(accession, [form for form in _both_forms(row) if form])
    return found


def _genome_searches(query: str) -> Tuple[Tuple[str, str], Tuple[str, str]]:
    """Return the two searches for the genomes filed under the samples in query: one for
    GCAs, and one for ERZs that hold an assembly."""
    return ((TYPE_GCA, query),
            (TYPE_ERZ, '(%s) AND analysis_type="%s"' % (query, ERZ_ASSEMBLY)))


def find_other_genomes(client: EnaClient, keys: List[str], known_samples: Iterable[str],
                       known_genomes: Iterable[str] = ()) -> List[GenomeRecord]:
    """The reverse lookup: search ENA for genomes built from the source samples. keys
    are the source samples' accessions and runs. The input genomes (known_genomes) are
    not returned. The input genomes' samples (known_samples) are searched below, but the
    genomes under them aren't looked up."""
    # Genomes filed directly under a source sample: GCAs, and ERZs that hold an assembly
    # (analysis_type SEQUENCE_ASSEMBLY). An ERZ is kept even when a GCA is filed there too:
    # a source sample can hold genomes from several studies, so the GCA may be another
    # genome.
    source_samples = [key for key in keys if RE_BIOSAMPLE.match(key)]
    known = set(known_genomes)
    genomes = []
    for query in or_queries("sample_accession", source_samples, client.batch_size):
        for accession_type, type_query in _genome_searches(query):
            genomes.extend(g for g in fetch_genomes(client, accession_type,
                                                    query=type_query).values()
                           if g.genome_accession not in known)
    label_non_mags(genomes)

    known_samples = set(known_samples)
    seen = set(source_samples)
    for depth in range(1, MAX_TRACE_STEPS + 1):
        if not keys:
            break
        found = {sample: accessions
                 for sample, accessions in find_samples_derived_from(client, keys).items()
                 if sample not in seen}
        LOG.debug("reverse lookup, step %s: %s accession(s) searched, %s new "
                  "sample(s) found", depth, len(keys), len(found))
        seen.update(found)
        genomes.extend(find_genomes_of_samples(
            client, [sample for sample in found if sample not in known_samples]))
        keys = sorted(accession for accessions in found.values()
                      for accession in accessions)
    return genomes


def find_genomes_of_samples(client: EnaClient, samples: List[str]) -> List[GenomeRecord]:
    """Find the genomes of samples found by find_samples_derived_from(). Both the
    assembly (GCA) and analysis (ERZ) endpoints are searched, because another study's
    genome can be either. Returns the genomes, non-MAGs included (as not_a_mag)."""
    by_sample = {}
    for query in or_queries("sample_accession", samples, client.batch_size):
        for accession_type, type_query in _genome_searches(query):
            for record in fetch_genomes(client, accession_type, query=type_query).values():
                by_sample.setdefault(record.mag_sample, []).append(record)

    genomes = []
    for sample in samples:
        records = by_sample.get(sample, [])
        label_non_mags(records)
        mags = [r for r in records if r.source_sample_status != STATUS_NOT_A_MAG]
        # A MAG submitted as an ERZ analysis also has a GCA under the same sample (e.g.
        # ERZ21930820 and GCA_963687975 under SAMEA114724776), so ERZs are kept only
        # when the sample has no GCA.
        gcas = [r for r in mags if r.genome_accession.startswith("GCA_")]
        genomes.extend(gcas or mags)
        genomes.extend(r for r in records if r.source_sample_status == STATUS_NOT_A_MAG)
    return genomes


# ---------------------------------------------------------------------------
# Source groups (phase 1)
# ---------------------------------------------------------------------------
#
# Genomes with exactly the same source samples form a source group. Only groups with
# genomes from 2 or more studies can hold duplicates; phase 2 checks those.

# The values of the duplicate_status column, each with a short note. docs/output.md
# explains them in full.
# Set in phase 1:
DUP_TO_COMPARE = "to_compare"                          # group used by 2 or more studies
DUP_SINGLE_STUDY = "single_study"                      # group used by one study
DUP_DUPLICATE_SEQUENCE = "duplicate_sequence"          # same sequence as the kept copy
DUP_BIN_OF_MAG = "bin_of_mag"                          # the same study also submitted
                                                       # this bin as a MAG
DUP_NO_SOURCE_GROUP = "no_source_group"                # not traced, so no source group
# Set in phase 2, which replaces every to_compare:
DUP_DUPLICATE = "duplicate"                            # same cluster as a genome from
                                                       # another study
DUP_NOT_DUPLICATE = "not_duplicate"                    # every other study's genome is in
                                                       # another cluster
DUP_OTHER_STUDY_NO_CLUSTER = "other_study_no_cluster"  # no match, but another study's
                                                       # genome has no cluster
DUP_NO_CLUSTER = "no_cluster"                          # not in the clusters file


def short_id(prefix: str, items: Iterable[str]) -> str:
    """A short id that stays the same in every run: prefix plus 12 characters of a hash
    of items."""
    return prefix + hashlib.sha1("|".join(items).encode("utf-8")).hexdigest()[:12]


def fingerprint(source_samples: Iterable[str]) -> str:
    """The source group id, made from the sorted source samples:
    ["SAMEA2622837", "SAMEA2622733"] -> sg_3bd7455b797d. Sorting matters because one
    study can list the same samples in either order (SAMEA117322715 and SAMEA117322723
    in PRJEB82487)."""
    return short_id("sg_", sorted(set(sample for sample in source_samples if sample)))


# {source_group_id: the study accessions of its genomes}
StudiesByGroup = Dict[str, Set[str]]


def build_source_groups(records: List[GenomeRecord]) -> StudiesByGroup:
    """Assign every traced genome a source group id, and every genome a phase 1
    duplicate_status. Identical copies (sequence_check duplicate) and bins set aside by
    label_bins_of_mags() get no group, so they are not compared. Returns
    {source_group_id: set of study accessions}."""
    for record in records:
        if record.sequence_check == SEQ_DUPLICATE:
            record.source_group_id = ""
            record.duplicate_status = DUP_DUPLICATE_SEQUENCE
        elif record.duplicate_status == DUP_BIN_OF_MAG:
            record.source_group_id = ""
        elif record.source_sample_status == STATUS_TRACED and record.source_samples:
            record.source_group_id = fingerprint(record.source_samples)
        else:
            record.source_group_id = ""
            record.duplicate_status = DUP_NO_SOURCE_GROUP

    studies_by_group_id = studies_by_group(records)
    for record in records:
        if record.source_group_id:
            multi = multi_study(studies_by_group_id, record.source_group_id)
            record.duplicate_status = DUP_TO_COMPARE if multi else DUP_SINGLE_STUDY
    return studies_by_group_id


def label_bins_of_mags(records: Iterable[GenomeRecord],
                       traces: Dict[str, TraceResult]) -> None:
    """Mark a bin as bin_of_mag when the same study also submitted it as a MAG, so the
    genome is compared once, as the MAG. The MAG's sample names the bin's sample in
    derived_from. Only traced MAGs count, because a MAG that isn't traced is not
    compared."""
    records = list(records)
    made_from = {}  # bin sample -> the studies of the MAGs made from it
    for record in records:
        if _is_bin(record) or record.source_sample_status != STATUS_TRACED:
            continue
        trace_result = traces.get(record.mag_sample)
        for sample in (trace_result.first_samples if trace_result else ()):
            made_from.setdefault(sample, set()).add(record.study_accession)
    for record in records:
        studies = made_from.get(record.mag_sample, ())
        if _is_bin(record) and record.study_accession in studies:
            record.duplicate_status = DUP_BIN_OF_MAG


def _is_bin(record: GenomeRecord) -> bool:
    return (record.assembly_type or "").lower() == BINNED_METAGENOME


def studies_by_group(records: Iterable[GenomeRecord]) -> StudiesByGroup:
    """Return {source_group_id: set of study accessions} for genomes that have the same
    source group. Phase 2 uses it to rebuild the groups from mags.tsv."""
    studies = {}
    for record in records:
        if not record.source_group_id:
            continue
        group_studies = studies.setdefault(record.source_group_id, set())
        if record.study_accession:
            group_studies.add(record.study_accession)
    return studies


def multi_study(studies_by_group_id: StudiesByGroup, group_id: str) -> bool:
    """True when the source group has genomes from 2 or more studies."""
    return len(studies_by_group_id.get(group_id, ())) >= 2
