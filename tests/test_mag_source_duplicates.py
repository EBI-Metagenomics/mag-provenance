"""Tests for mag_source_duplicates.py.

ENA is replaced by FakeClient, which answers from the small made-up tables below, so the
tests need no network. Run them from the repo folder with either of:

    python3 -m unittest discover tests
    python3 -m pytest tests
"""

import contextlib
import csv
import gzip
import io
import os
import re
import shutil
import sys
import tempfile
import unittest
import urllib.error
import urllib.parse
from unittest import mock

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                "src"))
from mag_provenance import (checksums, cli, duplicates, ena_portal_client,  # noqa: E402
                            input_genomes, trace)

# ---------------------------------------------------------------------------
# A fake ENA
#
# FakeClient answers from the tables below, so changes in ENA's data can't break the
# tests. The accessions are made up. The tables hold one source sample, SAMEA9000001,
# with the runs ERR9000001 and ERR9000002, and samples that name it in each way the
# script must handle: by its BioSample, its ERS accession, one of its runs, or through a
# bin, and alongside a dead end, an accession not in ENA, or "missing".
# ---------------------------------------------------------------------------

# A dead end is a sample with no runs and nothing further back.
SAMPLES = {  # BioSample: (ERS accession, related_sample_accession)
    "SAMEA9000001": ("ERS9000001", ""),                           # the source sample
    "SAMEA9000002": ("ERS9000002", ""),                           # a dead end
    "SAMEA9100001": ("ERS9100001", "SAMEA9000001:derived_from"),  # names the source sample
    "SAMEA9100002": ("ERS9100002", "ERR9000002:derived_from"),    # names one of its runs
    "SAMEA9100003": ("ERS9100003",                                # source + a dead end
                     "SAMEA9000001:derived_from;SAMEA9000002:derived_from"),
    "SAMEA9100004": ("ERS9100004", "SAMEA9000002:derived_from"),  # names only a dead end
    "SAMEA9100005": ("ERS9100005", "ERS9000099:derived_from"),    # names an ERS not in ENA
    "SAMEA9100006": ("ERS9100006", "missing:derived_from"),       # names no accession
    "SAMEA9200001": ("ERS9200001", "ERS9000001:derived_from"),    # names the ERS accession
    "SAMEA9200002": ("ERS9200002", "SAMEA9000001:derived_from"),  # a bin, no genome
    "SAMEA9200003": ("ERS9200003", "SAMEA9200002:derived_from"),  # names the bin
    "SAMEA9200004": ("ERS9200004", "ERR9000001:derived_from"),    # names the other run
    "SAMEA9200005": ("ERS9200005", "SAMEA9000001:derived_from"),  # a non-MAG and a MAG
    "SAMEA9200006": ("ERS9200006", "SAMEA9000001:derived_from"),  # a co-assembly, no MAG
    "SAMEA9200007": ("ERS9200007", "SAMEA9200006:derived_from"),  # names the co-assembly
    "SAMEA9200008": ("ERS9200008", "SAMEA9000001:derived_from"),  # holds only a BAM file
}
RUNS = [("ERR9000001", "SAMEA9000001", "ERS9000001"),
        ("ERR9000002", "SAMEA9000001", "ERS9000001")]
MAG = "Metagenome-Assembled Genome (MAG)"
# accession: (version, study, sample, assembly_type, run_accession)
ASSEMBLIES = {
    "GCA_900000001": ("1", "PRJEB1", "SAMEA9100001", MAG, "ERR9000001"),
    "GCA_900000002": ("1", "PRJEB2", "SAMEA9100002", MAG, "ERR9000001"),
    "GCA_900000003": ("1", "PRJEB3", "SAMEA9100003", MAG, ""),
    "GCA_900000004": ("1", "PRJEB3", "SAMEA9100004", MAG, ""),
    "GCA_900000005": ("1", "PRJEB4", "SAMEA9100005", MAG, ""),
    "GCA_900000006": ("1", "PRJEB4", "SAMEA9100006", MAG, ""),
    "GCA_900000007": ("29", "PRJNA1", "", "", ""),                 # has no sample
    "GCA_900000008": ("1", "PRJEB4", "SAMEA9100006", "clone or isolate", ""),
    "GCA_900000009": ("1", "PRJEB4", "SAMEA9100006", "COVID-19 outbreak", ""),
    "GCA_900000011": ("1", "PRJEB5", "SAMEA9200001", MAG, "ERR9000002"),
    "GCA_900000012": ("1", "PRJEB6", "SAMEA9200003", MAG, "ERR9000001"),
    "GCA_900000014": ("1", "PRJEB8", "SAMEA9200005", "primary metagenome", ""),
    "GCA_900000015": ("1", "PRJEB8", "SAMEA9200005", MAG, ""),
    "GCA_900000017": ("1", "PRJEB9", "SAMEA9200007", MAG, "ERR9000002"),
}
ANALYSES = {
    "ERZ9000011": ("", "PRJEB5", "SAMEA9200001", MAG, "ERR9000002"),   # GCA_900000011's ERZ
    "ERZ9000013": ("", "PRJEB7", "SAMEA9200004", MAG, "ERR9000001"),
    "ERZ9000016": ("", "PRJEB9", "SAMEA9200006", "primary metagenome", ""),
    "ERZ9000018": ("", "PRJEB10", "SAMEA9200008", "", ""),
}
# ERZ analyses that are not assemblies. The others are SEQUENCE_ASSEMBLY.
ANALYSIS_TYPES = {"ERZ9000018": "REFERENCE_ALIGNMENT", "ERZ9800047": "REFERENCE_ALIGNMENT"}
# WGS set: its GCA. Sets with a 4-letter prefix are the older format.
WGS_SETS = {
    "ABCD01000000": "GCA_900000001",     # 4-letter prefix
    "ABCDEF010000000": "GCA_900000003",  # 6-letter prefix
}


def _terms(query):
    """The field="value" pairs of an ENA query:
    'sample_accession="X"' -> [("sample_accession", "X")]."""
    return re.findall(r'(\w+)="([^"]*)"', query or "")


class FakeClient:
    """Answers EnaClient.search() from the tables above, like ENA would."""

    batch_size = 500

    def __init__(self, cache_dir=None):
        self.request_count = 0
        self.cache_hits = 0

    def search(self, result, fields, query=None, accessions=None):
        self.request_count += 1
        wanted = set(accessions or [])
        terms = _terms(query)
        if result == "sample":
            rows = []
            for acc, (sec, rel) in SAMPLES.items():
                links = {x for x in rel.split(";") if x}
                named = any(k == "related_sample_accession" and v in links
                            for k, v in terms)
                hit = acc in wanted or sec in wanted or named
                if hit:
                    rows.append({"sample_accession": acc, "secondary_sample_accession": sec,
                                 "related_sample_accession": rel})
            return rows
        if result == "read_run":
            return [{"run_accession": r, "sample_accession": a,
                     "secondary_sample_accession": s}
                    for r, a, s in RUNS if wanted & {r, a, s}]
        if result in ("assembly", "analysis"):
            table = ASSEMBLIES if result == "assembly" else ANALYSES
            key = "accession" if result == "assembly" else "analysis_accession"
            samples = {v for k, v in terms if k == "sample_accession"}
            analysis_types = {v for k, v in terms if k == "analysis_type"}
            rows = []
            for acc, (ver, study, sample, atype, runs) in table.items():
                if (analysis_types and result == "analysis" and
                        ANALYSIS_TYPES.get(acc, "SEQUENCE_ASSEMBLY") not in analysis_types):
                    continue
                if acc in wanted or (sample and sample in samples):
                    row = {key: acc, "study_accession": study, "sample_accession": sample,
                           "assembly_type": atype, "run_accession": runs,
                           "center_name": "C_" + study}
                    if result == "assembly":
                        row["version"] = ver
                    else:
                        row["analysis_type"] = ANALYSIS_TYPES.get(acc, "SEQUENCE_ASSEMBLY")
                    rows.append(row)
            return rows
        if result == "wgs_set":
            # Like ENA, reject a 4-letter WGS set in an accession list (HTTP 400 for the
            # whole request), but find it with a query. A 4-letter set is 12 characters,
            # e.g. ABCD01000000.
            if any(len(a) == 12 for a in wanted):
                raise ena_portal_client.EnaError(
                    "HTTP 400: accession(s) not valid for wgs_set")
            named = {v for k, v in terms if k == "accession"}
            return [{"accession": acc, "assembly_accession": gca}
                    for acc, gca in WGS_SETS.items() if acc in wanted or acc in named]
        raise AssertionError(result)


class EbiFakeClient(FakeClient):
    """Like FakeClient, but PRJEB4 and PRJEB5 are submitted by EBI (center_name EMG)."""

    def search(self, *args, **kwargs):
        rows = super().search(*args, **kwargs)
        for row in rows:
            if row.get("study_accession") in ("PRJEB4", "PRJEB5"):
                row["center_name"] = "EMG"
        return rows


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def run_main(args, client=FakeClient):
    """Run the script with a fake ENA and return (exit code, screen output)."""
    screen = io.StringIO()
    code = 0
    with mock.patch.object(cli, "EnaClient", client), contextlib.redirect_stderr(screen):
        try:
            cli.main(args)
        except SystemExit as exc:
            code = exc.code
    return code, screen.getvalue()


def write_lines(path, lines):
    with open(path, "w") as handle:
        handle.write("\n".join(lines) + "\n")


class TempDirTest(unittest.TestCase):
    """Gives each test class its own folder, removed at the end."""

    @classmethod
    def setUpClass(cls):
        cls.dir = tempfile.mkdtemp()

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.dir)


# ---------------------------------------------------------------------------
# Phase 1 and phase 2, end to end
# ---------------------------------------------------------------------------

class TestBothPhases(TempDirTest):
    """Twelve inputs, covering every source_sample_status and the phase 2 outcomes. The
    clusters file has one id without a version (GCA_900000017), which must not match
    GCA_900000017.1."""

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        accessions = os.path.join(cls.dir, "acc.txt")
        write_lines(accessions, [
            "GCA_900000001", "GCA_900000002", "GCA_900000003", "GCA_900000004",
            "GCA_900000005", "GCA_900000006", "GCA_900000007", "GCA_900000008",
            "GCA_900000009", "GCA_900000010", "GCF_000001405", "GCA_900000001.1"])
        clusters = os.path.join(cls.dir, "run_clusters.csv")
        write_lines(clusters, [
            "genome_id,cluster", "GCA_900000001.1,c1", "GCA_900000002.1,c1",
            "GCA_900000017,c1",
            "GCA_900000011.1,c2", "GCA_900000012.1,c2",
            "GCA_900000015.1,c3", "ERZ9000013,c3"])
        cls.code, cls.screen = run_main(["--accessions", accessions,
                                         "--gemsparcl-clusters", clusters,
                                         "--outdir", cls.dir])
        cls.rows = read_tsv(os.path.join(cls.dir, "mags.tsv"))
        cls.by_input = {r["input_accession"]: r for r in cls.rows if r["input_accession"]}
        cls.by_genome = {r["genome_accession"]: r for r in cls.rows}

    def test_exit_code(self):
        self.assertEqual(self.code, 0)

    def test_source_sample_status_of_each_input(self):
        expected = {
            "GCA_900000001": "traced", "GCA_900000002": "traced",
            "GCA_900000003": "partly_traced",      # names the source sample and a dead end
            "GCA_900000004": "source_not_found",   # names only a dead end
            "GCA_900000005": "source_not_found",   # names a sample not in ENA
            "GCA_900000006": "no_derived_from",    # derived_from is "missing"
            "GCA_900000007": "mag_sample_not_found",
            "GCA_900000008": "not_a_mag", "GCA_900000009": "not_a_mag",
            "GCA_900000010": "accession_not_found",
            "GCF_000001405": "invalid_accession",
            "GCA_900000001.1": "repeated_input",
        }
        for accession, status in expected.items():
            with self.subTest(accession):
                self.assertEqual(self.by_input[accession]["source_sample_status"], status)

    def test_source_group_members(self):
        group = trace.fingerprint(["SAMEA9000001"])
        members = sorted(r["genome_accession"] for r in self.rows
                         if r["source_group_id"] == group)
        self.assertEqual(members, sorted([
            "GCA_900000001.1", "GCA_900000002.1", "GCA_900000011.1", "GCA_900000012.1",
            "ERZ9000013", "GCA_900000015.1", "GCA_900000017.1"]))

    def test_erz_copy_of_a_gca_is_dropped(self):
        self.assertNotIn("ERZ9000011", self.by_genome)

    def test_erz_that_is_not_an_assembly_is_left_out(self):
        """ERZ9000018 is a BAM file. Its assembly_type is empty, so without the
        analysis_type filter it would count as a MAG."""
        self.assertNotIn("ERZ9000018", self.by_genome)

    def test_found_non_mag_is_listed(self):
        self.assertEqual(self.by_genome["GCA_900000014.1"]["source_sample_status"],
                         "not_a_mag")

    def test_duplicate_status_after_phase_2(self):
        expected = {
            "GCA_900000001.1": "duplicate", "GCA_900000002.1": "duplicate",
            "GCA_900000011.1": "duplicate", "GCA_900000012.1": "duplicate",
            "GCA_900000015.1": "duplicate", "ERZ9000013": "duplicate",
            "GCA_900000017.1": "no_cluster", "GCA_900000003.1": "no_source_group",
        }
        for genome, status in expected.items():
            with self.subTest(genome):
                self.assertEqual(self.by_genome[genome]["duplicate_status"], status)

    def test_repeated_input_keeps_its_version(self):
        self.assertEqual(self.by_input["GCA_900000001.1"]["genome_accession"],
                         "GCA_900000001.1")

    def test_cluster_id_without_a_version_is_not_matched(self):
        """GCA_900000017 could be another version than GCA_900000017.1, so its cluster
        isn't used, and a warning counts it."""
        self.assertEqual(self.by_genome["GCA_900000017.1"]["gemsparcl_cluster"], "")
        self.assertIn("1 genome(s) are in", self.screen)
        self.assertIn("only without a version (e.g. GCA_900000017 instead of "
                      "GCA_900000017.1)", self.screen)

    def test_no_sequence_check_without_fasta_dir(self):
        self.assertEqual({r["sequence_check"] + r["sequence_md5"] for r in self.rows}, {""})
        self.assertFalse(os.path.exists(os.path.join(self.dir, "identical_sequences.tsv")))

    def test_duplicates_tsv(self):
        dups = read_tsv(os.path.join(self.dir, "duplicates.tsv"))
        runs = {d["gemsparcl_cluster"]: d["declared_runs_match"] for d in dups}
        self.assertEqual(runs, {"c1": "same", "c2": "different", "c3": "unknown"})
        self.assertIn("center_names", dups[0])

    def test_candidates_after_phase_2(self):
        candidates = read_tsv(os.path.join(self.dir, "organism_check_candidates.tsv"))
        self.assertEqual([c["genome_accession"] for c in candidates], ["GCA_900000017.1"])

    def test_mags_tsv_with_a_missing_column_stops_phase_2(self):
        """A mags.tsv from an older version may lack a column. Read as empty, a missing
        source_group_id would make phase 2 find no duplicates, with no error."""
        out = os.path.join(self.dir, "older_version")
        os.mkdir(out)
        columns = [c for c in self.rows[0] if c != "source_group_id"]
        write_lines(os.path.join(out, "mags.tsv"),
                    ["\t".join(columns)]
                    + ["\t".join(row[c] for c in columns) for row in self.rows])
        code, screen = run_main(["--gemsparcl-clusters",
                                 os.path.join(self.dir, "run_clusters.csv"),
                                 "--outdir", out])
        self.assertEqual(code, 1)
        self.assertIn("Rerun phase 1", screen)
        self.assertFalse(os.path.exists(os.path.join(out, "duplicates.tsv")))

    def test_no_phase_asked_for(self):
        code, screen = run_main(["--outdir", os.path.join(self.dir, "no_phase")])
        self.assertEqual(code, 2)
        self.assertIn("give --accessions (phase 1) or --gemsparcl-clusters (phase 2)",
                      screen)


# ---------------------------------------------------------------------------
# Ranges in derived_from
# ---------------------------------------------------------------------------

class TestExpandRange(unittest.TestCase):

    def test_sample_range(self):
        self.assertEqual(trace.expand_range("ERS9142775-ERS9142777"),
                         ["ERS9142775", "ERS9142776", "ERS9142777"])

    def test_leading_zeros_are_kept(self):
        self.assertEqual(trace.expand_range("SAMD00202456-SAMD00202458"),
                         ["SAMD00202456", "SAMD00202457", "SAMD00202458"])

    def test_range_written_end_first(self):
        self.assertEqual(trace.expand_range("ERS9142777-ERS9142775"),
                         ["ERS9142775", "ERS9142776", "ERS9142777"])

    def test_long_range_is_not_expanded(self):
        self.assertEqual(len(trace.expand_range("ERS9000001-ERS9001000")), 1000)
        self.assertEqual(trace.expand_range("ERS9000001-ERS9001001"), [])
        self.assertEqual(trace.expand_range("ERS9000001-ERS9999999"), [])

    def test_types_of_range(self):
        for value, parent_type in [("SAMEA11496486-SAMEA11496497", trace.PARENT_RANGE),
                                   ("ERR7625732-ERR7625754", trace.PARENT_RANGE),
                                   # different prefixes: not a range
                                   ("ERS9142775-SAMEA11496497", trace.PARENT_UNPARSABLE)]:
            with self.subTest(value):
                self.assertEqual(trace.classify_parent(value), parent_type)

    def test_only_real_prefixes_are_accessions(self):
        # ERS, SRS and DRS (ENA, NCBI, DDBJ) are real; RRS and RRR are not.
        for value, parent_type in [("ERS492926", trace.PARENT_SAMPLE),
                                   ("SRR1614694", trace.PARENT_RUN),
                                   ("RRS492926", trace.PARENT_UNPARSABLE),
                                   ("RRR1614694", trace.PARENT_UNPARSABLE)]:
            with self.subTest(value):
                self.assertEqual(trace.classify_parent(value), parent_type)


# ---------------------------------------------------------------------------
# A sample with no runs that leads back to a sample already looked up
# ---------------------------------------------------------------------------

class TestSecondRouteToASample(unittest.TestCase):
    """A MAG sample can reach its source sample by two routes: directly, and through a
    bin made from the source sample. The bin (SAMEA9200002) has no runs, and its
    derived_from names the source sample (SAMEA9000001), which this MAG has already
    looked up, so tracing doesn't follow it again. The bin must not count as a dead
    end: it leads to the source sample, so the MAG is traced, not partly_traced.

        SAMEA9500001   SAMEA9000001;SAMEA9200002   the source, and a bin made from it
        SAMEA9500002   SAMEA9200002;ERS9200002     both accessions of the bin
        SAMEA9500003   ERS9300001-ERS9300002       two bins made from the source
        SAMEA9600001   SAMEA9600002                a loop: SAMEA9600002 and SAMEA9600003
                                                   name each other, and neither has runs
    """
    SAMPLES = {
        "SAMEA9500001": ("ERS9500001",
                         "SAMEA9000001:derived_from;SAMEA9200002:derived_from"),
        "SAMEA9500002": ("ERS9500002", "SAMEA9200002:derived_from;ERS9200002:derived_from"),
        "SAMEA9300001": ("ERS9300001", "SAMEA9000001:derived_from"),
        "SAMEA9300002": ("ERS9300002", "SAMEA9000001:derived_from"),
        "SAMEA9500003": ("ERS9500003", "ERS9300001-ERS9300002:derived_from"),
        "SAMEA9600001": ("ERS9600001", "SAMEA9600002:derived_from"),
        "SAMEA9600002": ("ERS9600002", "SAMEA9600003:derived_from"),
        "SAMEA9600003": ("ERS9600003", "SAMEA9600002:derived_from"),
    }

    def trace(self, mag_sample):
        with mock.patch.dict(SAMPLES, self.SAMPLES):
            return trace.trace_source_samples(FakeClient(), [mag_sample])[mag_sample]

    def test_second_route_is_not_a_dead_end(self):
        for mag_sample in ("SAMEA9500001", "SAMEA9500002", "SAMEA9500003"):
            with self.subTest(mag_sample):
                result = self.trace(mag_sample)
                self.assertEqual(result.status, "traced")
                self.assertEqual(result.source_samples, ["SAMEA9000001"])

    def test_loop_without_runs(self):
        self.assertEqual(self.trace("SAMEA9600001").status, "source_not_found")


class TestTraceLength(unittest.TestCase):
    """Tracing stops after MAX_TRACE_STEPS (10) steps. SAMEA9700001 starts a chain of 12
    samples without runs, and only the last one names the source sample, so the source
    is never reached.

        SAMEA9700000   names the chain only                   trace_too_long
        SAMEA9700100   names the source and the chain         partly_traced: the source
                                                              is found, the chain isn't
    """
    SAMPLES = dict(
        [("SAMEA97000%02d" % i, ("ERS97000%02d" % i,
                                 "SAMEA97000%02d:derived_from" % (i + 1)))
         for i in range(0, 12)]
        + [("SAMEA9700012", ("ERS9700012", "SAMEA9000001:derived_from")),
           ("SAMEA9700100", ("ERS9700100",
                             "SAMEA9000001:derived_from;SAMEA9700001:derived_from"))])

    def trace(self, mag_sample):
        with mock.patch.dict(SAMPLES, self.SAMPLES):
            return trace.trace_source_samples(FakeClient(), [mag_sample])[mag_sample]

    def test_chain_longer_than_the_limit(self):
        self.assertEqual(self.trace("SAMEA9700000").status, "trace_too_long")

    def test_source_found_alongside_a_long_chain(self):
        result = self.trace("SAMEA9700100")
        self.assertEqual(result.status, "partly_traced")
        self.assertEqual(result.source_samples, ["SAMEA9000001"])


# ---------------------------------------------------------------------------
# A MAG sample that holds the runs itself
# ---------------------------------------------------------------------------

# Samples, runs and genomes for TestMagSampleWithRuns.
OWN_SAMPLES = {
    "SAMEA9800001": ("ERS9800001", ""),                           # has runs, holds MAGs
    "SAMEA9810001": ("ERS9810001", "SAMEA9800001:derived_from"),  # names SAMEA9800001
    "SAMEA9800002": ("ERS9800002", "SAMEA9000001:derived_from"),  # has runs and a link
}
OWN_RUNS = [("ERR9800001", "SAMEA9800001", "ERS9800001"),
            ("ERR9800002", "SAMEA9800002", "ERS9800002")]
OWN_ASSEMBLIES = {
    "GCA_900000041": ("1", "PRJEB20", "SAMEA9800001", MAG, ""),
    "GCA_900000042": ("1", "PRJEB20", "SAMEA9800001", MAG, ""),
    "GCA_900000043": ("1", "PRJEB21", "SAMEA9810001", MAG, ""),
    "GCA_900000044": ("1", "PRJEB22", "SAMEA9800002", MAG, ""),
    "GCA_900000045": ("1", "PRJEB23", "SAMEA9800001", "primary metagenome", ""),
    "GCA_900000046": ("1", "PRJEB24", "SAMEA9800001", "", ""),
}
OWN_ANALYSES = {
    "ERZ9800047": ("", "PRJEB25", "SAMEA9800001", "", ""),       # a BAM file
    "ERZ9800048": ("", "PRJEB26", "SAMEA9800001", MAG, ""),      # an ERZ MAG
    "ERZ9800049": ("", "PRJEB27", "SAMEA9800001", "primary metagenome", ""),
}


class TestMagSampleWithRuns(TempDirTest):
    """Some studies file their MAGs under the sample that holds the runs, instead of a
    MAG sample of their own (in ENA, e.g. GCA_901458655 under SAMEA5534342). That sample
    is the MAG's source sample, and the reverse lookup must find the MAGs filed under it,
    or another study's copy of them is never compared.

        SAMEA9800001   has run ERR9800001    GCA_900000041, GCA_900000042 (PRJEB20) are
                                             filed under it. So are GCA_900000045, a
                                             primary metagenome (not_a_mag), GCA_900000046
                                             with no assembly_type (kept as a MAG, as
                                             everywhere), ERZ9800048, an ERZ MAG (kept,
                                             although GCAs are filed there too),
                                             ERZ9800049, a primary metagenome (not_a_mag),
                                             and ERZ9800047, a BAM file (left out)
        SAMEA9810001   names SAMEA9800001    GCA_900000043 (PRJEB21)
        SAMEA9800002   has run ERR9800002    GCA_900000044 (PRJEB22); its derived_from
                       and names             isn't followed, like that of any sample with
                       SAMEA9000001          runs

    The run starting from GCA_900000041 finds GCA_900000043 through derived_from. The run
    starting from GCA_900000043 finds GCA_900000041 and GCA_900000042 filed under its
    source sample.
    """

    @classmethod
    def run_from(cls, genome):
        outdir = os.path.join(cls.dir, genome)
        os.mkdir(outdir)
        accessions = os.path.join(outdir, "acc.txt")
        write_lines(accessions, [genome])
        this = sys.modules[__name__]
        with mock.patch.dict(SAMPLES, OWN_SAMPLES), \
                mock.patch.dict(ASSEMBLIES, OWN_ASSEMBLIES), \
                mock.patch.dict(ANALYSES, OWN_ANALYSES), \
                mock.patch.object(this, "RUNS", RUNS + OWN_RUNS):
            run_main(["--accessions", accessions, "--outdir", outdir])
        return {r["genome_accession"]: r
                for r in read_tsv(os.path.join(outdir, "mags.tsv"))}

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.from_filed_under = cls.run_from("GCA_900000041")
        cls.from_derived_from = cls.run_from("GCA_900000043")
        cls.with_link = cls.run_from("GCA_900000044")

    def test_mag_sample_with_runs_is_its_own_source_sample(self):
        row = self.from_filed_under["GCA_900000041.1"]
        self.assertEqual(row["source_sample_status"], "traced")
        self.assertEqual(row["source_samples"], "SAMEA9800001")

    def test_both_directions_find_the_other_study(self):
        group = trace.fingerprint(["SAMEA9800001"])
        for name, rows in [("from the MAG filed under the sample", self.from_filed_under),
                           ("from the MAG that names the sample", self.from_derived_from)]:
            with self.subTest(name):
                self.assertEqual(
                    {g: (r["source_group_id"], r["duplicate_status"])
                     for g, r in rows.items()},
                    {"GCA_900000041.1": (group, "to_compare"),
                     "GCA_900000042.1": (group, "to_compare"),
                     "GCA_900000043.1": (group, "to_compare"),
                     "GCA_900000045.1": ("", "no_source_group"),
                     "GCA_900000046.1": (group, "to_compare"),
                     "ERZ9800048": (group, "to_compare"),
                     "ERZ9800049": ("", "no_source_group")})

    def test_non_mags_filed_under_the_sample_are_labelled(self):
        self.assertEqual(
            [self.from_filed_under[g]["source_sample_status"]
             for g in ("GCA_900000045.1", "ERZ9800049")], ["not_a_mag", "not_a_mag"])

    def test_derived_from_of_a_sample_with_runs_is_not_followed(self):
        row = self.with_link["GCA_900000044.1"]
        self.assertEqual(row["source_sample_status"], "traced")
        self.assertEqual(row["source_samples"], "SAMEA9800002")


class TestInputThatIsNotAnAssembly(TempDirTest):
    """An ERZ can be a BAM file (in ENA, e.g. ERZ829730) instead of an assembly. Given
    as an input, it must get not_an_assembly and not be traced: otherwise it is compared
    like a MAG, and its .bam file is listed for gemsparcl query. ERZ9000018 is a BAM file
    under a sample that names the source sample SAMEA9000001."""

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        accessions = os.path.join(cls.dir, "acc.txt")
        write_lines(accessions, ["ERZ9000018"])
        _, cls.screen = run_main(["--accessions", accessions, "--outdir", cls.dir])
        cls.row = read_tsv(os.path.join(cls.dir, "mags.tsv"))[0]

    def test_status(self):
        self.assertEqual((self.row["genome_accession"], self.row["source_sample_status"],
                          self.row["source_samples"], self.row["duplicate_status"]),
                         ("ERZ9000018", "not_an_assembly", "", "no_source_group"))

    def test_summary(self):
        self.assertRegex(self.screen, r"\n    not_an_assembly +1\n")


# Samples, runs and genomes for TestBins. Each bin has its own sample, and a MAG made
# from a bin names the bin's sample in derived_from.
BIN = "binned metagenome"
BIN_SAMPLES = {
    "SAMEA9700001": ("ERS9700001", ""),                           # the source sample
    "SAMEA9710001": ("ERS9710001", "SAMEA9700001:derived_from"),  # bin sample
    "SAMEA9720001": ("ERS9720001", "ERS9710001:derived_from"),    # MAG sample of that bin
    "SAMEA9710002": ("ERS9710002", "SAMEA9700001:derived_from"),  # bin sample, no MAG
    "SAMEA9710003": ("ERS9710003", "SAMEA9700001:derived_from"),  # bin sample (PRJEB31)
    "SAMEA9720003": ("ERS9720003", "SAMEA9710003:derived_from"),  # MAG of that bin, PRJEB32
    "SAMEA9720004": ("ERS9720004", "SAMEA9700001:derived_from"),  # an unrelated MAG
    "SAMEA9710004": ("ERS9710004", "SAMEA9700001:derived_from"),  # bin sample
    "SAMEA9720005": ("ERS9720005",                                # MAG of that bin,
                                                                  # partly traced
                     "ERS9710004:derived_from;missing:derived_from"),
}
BIN_RUNS = [("ERR9700001", "SAMEA9700001", "ERS9700001")]
BIN_ASSEMBLIES = {
    "GCA_900000071": ("1", "PRJEB30", "SAMEA9720001", MAG, ""),
    "GCA_900000073": ("1", "PRJEB32", "SAMEA9720003", MAG, ""),
    "GCA_900000074": ("1", "PRJEB33", "SAMEA9720004", MAG, ""),
    "GCA_900000075": ("1", "PRJEB34", "SAMEA9720005", MAG, ""),
}
BIN_ANALYSES = {
    "ERZ9700001": ("", "PRJEB30", "SAMEA9710001", BIN, ""),
    "ERZ9700002": ("", "PRJEB30", "SAMEA9710002", BIN, ""),
    "ERZ9700003": ("", "PRJEB31", "SAMEA9710003", BIN, ""),
    "ERZ9700004": ("", "PRJEB34", "SAMEA9710004", BIN, ""),
}


class TestBins(TempDirTest):
    """A study may submit a genome twice: first as a bin, then as a MAG made from it.
    The script must find the MAG, and compare the genome only once, as the MAG.

        SAMEA9700001 has the run; each indented sample names the sample above it:
          SAMEA9710001  bin ERZ9700001 (PRJEB30)              bin_of_mag
            SAMEA9720001  MAG GCA_900000071 (PRJEB30)         to_compare
          SAMEA9710002  bin ERZ9700002 (PRJEB30), no MAG      to_compare
          SAMEA9710003  bin ERZ9700003 (PRJEB31)              to_compare
            SAMEA9720003  MAG GCA_900000073 (PRJEB32)         to_compare
          SAMEA9710004  bin ERZ9700004 (PRJEB34)              to_compare
            SAMEA9720005  MAG GCA_900000075 (PRJEB34), also   no_source_group
                          names "missing", so partly_traced
          SAMEA9720004  MAG GCA_900000074 (PRJEB33)           to_compare

    The script is run from three inputs (GCA_900000074, ERZ9700001, GCA_900000071), and
    each run must give the same statuses.
    """

    @classmethod
    def run_from(cls, genome):
        outdir = os.path.join(cls.dir, genome)
        os.mkdir(outdir)
        accessions = os.path.join(outdir, "acc.txt")
        write_lines(accessions, [genome])
        this = sys.modules[__name__]
        with mock.patch.dict(SAMPLES, BIN_SAMPLES), \
                mock.patch.dict(ASSEMBLIES, BIN_ASSEMBLIES), \
                mock.patch.dict(ANALYSES, BIN_ANALYSES), \
                mock.patch.object(this, "RUNS", RUNS + BIN_RUNS):
            _, screen = run_main(["--accessions", accessions, "--outdir", outdir])
        rows = read_tsv(os.path.join(outdir, "mags.tsv"))
        return {r["genome_accession"]: r["duplicate_status"] for r in rows}, screen

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.runs = {genome: cls.run_from(genome)
                    for genome in ("GCA_900000074", "ERZ9700001", "GCA_900000071")}

    def test_bin_of_a_mag_is_set_aside(self):
        expected = {"GCA_900000071.1": "to_compare", "ERZ9700001": "bin_of_mag",
                    "ERZ9700002": "to_compare", "ERZ9700003": "to_compare",
                    "GCA_900000073.1": "to_compare", "GCA_900000074.1": "to_compare",
                    "ERZ9700004": "to_compare", "GCA_900000075.1": "no_source_group"}
        for genome, (statuses, _) in self.runs.items():
            with self.subTest(input=genome):
                self.assertEqual(statuses, expected)

    def test_summary(self):
        _, screen = self.runs["ERZ9700001"]
        self.assertRegex(screen, r"\n    bin_of_mag +1 +0\n")


# Samples, runs and genomes for TestRanges.
RANGE_SAMPLES = {
    "SAMEA9400001": ("ERS9400001", ""),
    "SAMEA9400002": ("ERS9400002", ""),
    "SAMEA9410001": ("ERS9410001", "ERS9400001-ERS9400002:derived_from"),
    "SAMEA9410002": ("ERS9410002",
                     "SAMEA9400001:derived_from;SAMEA9400002:derived_from"),
    "SAMEA9410003": ("ERS9410003", "ERS9400001-ERS9400002:derived_from"),
    "SAMEA9410004": ("ERS9410004", "ERR9400001-ERR9400002:derived_from"),
    "SAMEA9410005": ("ERS9410005", "ERS9400001-ERS9499999:derived_from"),
    "SAMEA9410006": ("ERS9410006", "ERS9400001-ERS9499999:derived_from"),
}
RANGE_RUNS = [("ERR9400001", "SAMEA9400001", "ERS9400001"),
              ("ERR9400002", "SAMEA9400002", "ERS9400002")]
RANGE_ASSEMBLIES = {
    "GCA_900000021": ("1", "PRJEB10", "SAMEA9410001", MAG, ""),  # range of samples
    "GCA_900000022": ("1", "PRJEB11", "SAMEA9410002", MAG, ""),  # list of samples
    "GCA_900000023": ("1", "PRJEB12", "SAMEA9410003", MAG, ""),  # not in the input list
    "GCA_900000024": ("1", "PRJEB13", "SAMEA9410004", MAG, ""),  # range of runs
    "GCA_900000025": ("1", "PRJEB14", "SAMEA9410005", MAG, ""),  # range too long
    "GCA_900000026": ("1", "PRJEB14", "SAMEA9410006", MAG, ""),  # the same range
}


class TestRanges(TempDirTest):
    """A MAG whose derived_from is a range gets the same source samples as a MAG that
    lists the samples one by one, so the two are compared.

        GCA_900000021   ERS9400001-ERS9400002       a range of samples
        GCA_900000022   SAMEA9400001;SAMEA9400002   the same samples, listed
        GCA_900000024   ERR9400001-ERR9400002       a range of their runs
        GCA_900000023   ERS9400001-ERS9400002       not an input: found only by searching
                                                    for the range as written
        GCA_900000025   ERS9400001-ERS9499999       too long, so kept as written
        GCA_900000026   ERS9400001-ERS9499999       the same range: still one warning
    """

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        accessions = os.path.join(cls.dir, "acc.txt")
        write_lines(accessions, ["GCA_900000021", "GCA_900000022", "GCA_900000024",
                                 "GCA_900000025", "GCA_900000026"])
        this = sys.modules[__name__]
        with mock.patch.dict(SAMPLES, RANGE_SAMPLES), \
                mock.patch.dict(ASSEMBLIES, RANGE_ASSEMBLIES), \
                mock.patch.object(this, "RUNS", RUNS + RANGE_RUNS):
            _, cls.screen = run_main(["--accessions", accessions,
                                      "--outdir", cls.dir])
        rows = read_tsv(os.path.join(cls.dir, "mags.tsv"))
        cls.by_genome = {r["genome_accession"]: r for r in rows}

    def test_range_list_and_run_range_share_a_source_group(self):
        group = trace.fingerprint(["SAMEA9400001", "SAMEA9400002"])
        for genome in ("GCA_900000021.1", "GCA_900000022.1", "GCA_900000024.1"):
            with self.subTest(genome):
                row = self.by_genome[genome]
                self.assertEqual(row["source_sample_status"], "traced")
                self.assertEqual(row["source_samples"], "SAMEA9400001,SAMEA9400002")
                self.assertEqual(row["source_group_id"], group)

    def test_reverse_lookup_finds_a_genome_naming_the_same_range(self):
        row = self.by_genome["GCA_900000023.1"]
        self.assertEqual(row["input_accession"], "")
        self.assertEqual(row["source_samples"], "SAMEA9400001,SAMEA9400002")

    def test_long_range_is_kept_as_written(self):
        row = self.by_genome["GCA_900000025.1"]
        self.assertEqual(row["source_samples"], "ERS9400001-ERS9499999")
        self.assertIn("range ERS9400001-ERS9499999 in derived_from has more than",
                      self.screen)
        self.assertEqual(self.screen.count("range ERS9400001-ERS9499999"), 1)
        self.assertIn("(named by 2 MAG sample(s))", self.screen)


# ---------------------------------------------------------------------------
# Reverse lookup from a MAG that names one run
# ---------------------------------------------------------------------------

class TestReverseLookupFromARun(TempDirTest):
    """GCA_900000002's sample names a run (ERR9000002), not the source sample. Other MAGs
    from the same source sample may name the sample, its ERS accession or its other
    run instead, so the reverse lookup searches with all of them and finds all three."""

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        accessions = os.path.join(cls.dir, "acc.txt")
        write_lines(accessions, ["GCA_900000002"])
        run_main(["--accessions", accessions, "--outdir", cls.dir])
        rows = read_tsv(os.path.join(cls.dir, "mags.tsv"))
        cls.found = {r["genome_accession"] for r in rows if not r["input_accession"]}

    def test_finds_every_genome_from_the_source_sample(self):
        for genome, names in [("ERZ9000013", "the other run, ERR9000001"),
                              ("GCA_900000001.1", "the sample, SAMEA9000001"),
                              ("GCA_900000011.1", "its ERS accession, ERS9000001")]:
            with self.subTest(names):
                self.assertIn(genome, self.found)


# ---------------------------------------------------------------------------
# WGS sets as input
# ---------------------------------------------------------------------------

class TestWgsSets(TempDirTest):
    """ENA rejects a WGS set with a 4-letter prefix (e.g. NVUE02000000) in an accession
    list, with HTTP 400 for the whole request, so the script looks WGS sets up with a
    query. Otherwise one such line would stop the whole run. Both prefix lengths must be
    found and replaced by their GCA, and a WGS set ENA doesn't have must get
    accession_not_found, not stop the run.

        ABCD01     4-letter prefix, short form   -> GCA_900000001
        ABCDEF01   6-letter prefix, short form   -> GCA_900000003
        WXYZ01     not in ENA                    -> accession_not_found
    """

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        accessions = os.path.join(cls.dir, "acc.txt")
        write_lines(accessions, ["ABCD01", "ABCDEF01", "WXYZ01"])
        _, cls.screen = run_main(["--accessions", accessions, "--outdir", cls.dir])
        rows = read_tsv(os.path.join(cls.dir, "mags.tsv"))
        cls.by_input = {r["input_accession"]: r for r in rows}

    def test_both_prefix_lengths_are_replaced_by_their_gca(self):
        self.assertEqual(self.by_input["ABCD01"]["genome_accession"], "GCA_900000001.1")
        self.assertEqual(self.by_input["ABCDEF01"]["genome_accession"], "GCA_900000003.1")

    def test_wgs_set_not_in_ena(self):
        self.assertEqual(self.by_input["WXYZ01"]["source_sample_status"],
                         "accession_not_found")


# ---------------------------------------------------------------------------
# Identical sequences (--fasta-dir)
# ---------------------------------------------------------------------------

SAME = ">contig_1 MAG\nACGTacgt\nAC\n>contig_2\nTTTT\n"


class TestIdenticalSequences(TempDirTest):
    """Four input genomes have the same sequence. They test the order in which the kept
    copy is chosen: a traced copy first, then one from EMG.

        GCA_900000011                  traced, from EMG       kept
        GCA_900000006                  not traced, from EMG   not kept: traced comes first
        GCA_900000001, GCA_900000002   traced, not from EMG   not kept
    """

    @classmethod
    def write_fasta(cls, name, text):
        path = os.path.join(cls.fasta, name)
        opener = gzip.open if name.endswith(".gz") else open
        with opener(path, "wt") as handle:
            handle.write(text)
        return path

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.fasta = os.path.join(cls.dir, "fasta")
        os.makedirs(cls.fasta)
        # GCA_900000002's file has the same sequence as SAME, written differently:
        # gzipped, with other headers, contig order, line breaks and case. Its checksum
        # must still match. GCA_900000003's file has no version in its name, so it isn't
        # used and GCA_900000003 gets no_fasta_file.
        cls.f1 = cls.write_fasta("GCA_900000001.1.fna", SAME)
        cls.f2 = cls.write_fasta("GCA_900000002.1.fa.gz", ">y\nTTTT\n>x\nACGTA\nCGTAC\n")
        cls.write_fasta("GCA_900000011.1.fasta", SAME)
        cls.write_fasta("GCA_900000006.1.fa", SAME)
        cls.f12 = cls.write_fasta("GCA_900000012.1.fna", ">a\nACGTACGTAA\n>b\nTTTT\n")
        cls.write_fasta("GCA_900000004.2.fna", ">a\nACGT\n")        # another version
        cls.write_fasta("GCA_900000005.1.fna", "")                    # empty
        cls.write_fasta("GCA_900000003.fna", SAME)                    # no version
        cls.write_fasta("GCA_900000007.29.fna", ">a\nGGGGCCCC\n")    # MAG with no sample
        cls.write_fasta("notes.txt", "not a FASTA file")              # ignored

        cls.accessions = os.path.join(cls.dir, "acc.txt")
        write_lines(cls.accessions, [
            "GCA_900000002", "GCA_900000001", "GCA_900000011", "GCA_900000006",
            "GCA_900000012", "GCA_900000004", "GCA_900000005", "GCA_900000003",
            "GCA_900000007"])
        clusters = os.path.join(cls.dir, "run_clusters.csv")
        write_lines(clusters, ["genome_id,cluster", "GCA_900000011.1,c1",
                               "GCA_900000012.1,c1", "GCA_900000001.1,c1",
                               "GCA_900000002.1,c1"])
        cls.out = os.path.join(cls.dir, "res")
        _, cls.screen = run_main(
            ["--accessions", cls.accessions, "--fasta-dir", cls.fasta,
             "--gemsparcl-clusters", clusters, "--outdir", cls.out], client=EbiFakeClient)
        rows = read_tsv(os.path.join(cls.out, "mags.tsv"))
        cls.rows = rows
        cls.by_input = {r["input_accession"]: r for r in rows if r["input_accession"]}

    def column(self, accession, name):
        return self.by_input[accession][name]

    def test_checksum_ignores_headers_order_line_breaks_case_and_gzip(self):
        self.assertEqual(checksums.sequence_checksum(self.f1),
                         checksums.sequence_checksum(self.f2))

    def test_checksum_differs_for_a_different_sequence(self):
        self.assertNotEqual(checksums.sequence_checksum(self.f1),
                            checksums.sequence_checksum(self.f12))

    def test_file_names(self):
        self.assertEqual(checksums.accession_of_file("GCA_900000001.1.fna.gz"),
                         ("GCA_900000001", "1"))
        self.assertEqual(checksums.accession_of_file("ERZ9000013.fasta"),
                         ("ERZ9000013", ""))
        self.assertIsNone(checksums.accession_of_file("notes.txt"))

    def test_sequence_check(self):
        self.assertEqual({a: self.column(a, "sequence_check") for a in self.by_input}, {
            "GCA_900000011": "duplicate_kept", "GCA_900000001": "duplicate",
            "GCA_900000002": "duplicate", "GCA_900000006": "duplicate",
            "GCA_900000012": "unique", "GCA_900000007": "unique",
            "GCA_900000004": "no_fasta_file", "GCA_900000005": "no_fasta_file",
            "GCA_900000003": "no_fasta_file"})

    def test_sequence_md5_for_every_checked_genome(self):
        self.assertEqual(self.column("GCA_900000001", "sequence_md5"),
                         checksums.sequence_checksum(self.f1))
        self.assertEqual(self.column("GCA_900000012", "sequence_md5"),
                         checksums.sequence_checksum(self.f12))
        self.assertEqual(self.column("GCA_900000004", "sequence_md5"), "")
        self.assertEqual(self.column("GCA_900000003", "sequence_md5"), "")

    def test_mag_with_no_ena_sample_is_still_checked(self):
        self.assertEqual(self.column("GCA_900000007", "source_sample_status"),
                         "mag_sample_not_found")

    def test_copies_are_still_traced(self):
        self.assertEqual([self.column(a, "source_sample_status") for a in
                          ("GCA_900000001", "GCA_900000002", "GCA_900000006")],
                         ["traced", "traced", "no_derived_from"])
        self.assertEqual(self.column("GCA_900000001", "source_samples"), "SAMEA9000001")

    def test_copies_are_not_compared(self):
        for accession in ("GCA_900000001", "GCA_900000002", "GCA_900000006"):
            with self.subTest(accession):
                self.assertEqual(self.column(accession, "duplicate_status"),
                                 "duplicate_sequence")
                self.assertEqual(self.column(accession, "source_group_id"), "")

    def test_kept_copy_is_compared(self):
        self.assertEqual(self.column("GCA_900000011", "duplicate_status"), "duplicate")

    def test_copies_are_not_added_back_by_reverse_lookup(self):
        self.assertEqual(sum(1 for r in self.rows
                             if r["genome_accession"] == "GCA_900000002.1"), 1)

    def test_copies_are_not_candidates(self):
        candidates = read_tsv(os.path.join(self.out, "organism_check_candidates.tsv"))
        self.assertFalse({"GCA_900000001.1", "GCA_900000002.1"}
                         & {c["genome_accession"] for c in candidates})

    def test_identical_sequences_tsv(self):
        self.assertEqual(read_tsv(os.path.join(self.out, "identical_sequences.tsv")), [{
            "sequence_md5": checksums.sequence_checksum(self.f1),
            "kept_genome": "GCA_900000011.1", "n_genomes": "4",
            "genomes": "GCA_900000011.1,GCA_900000001.1,GCA_900000002.1,GCA_900000006.1",
            "studies": "PRJEB5,PRJEB1,PRJEB2,PRJEB4"}])

    def test_summary(self):
        for pattern in (r"Step 1: compare the input genomes' sequences",
                        r"\n    unique +2\n", r"duplicate_kept +1  \(one per set",
                        r"\n    duplicate +3\n", r"no_fasta_file +3\n",
                        r"duplicate_sequence +3 +0"):
            with self.subTest(pattern):
                self.assertRegex(self.screen, pattern)

    def test_warnings(self):
        # GCA_900000003.fna (no version) and GCA_900000004.2.fna (another version)
        self.assertIn("2 FASTA file(s)", self.screen)
        self.assertIn("GCA_900000005.1.fna holds no sequence", self.screen)

    def test_file_name_must_carry_the_current_version(self):
        """Only a file named with ENA's current version is used: a name without a
        version could hold an older version of the genome. An ERZ has no version."""
        gca = input_genomes.GenomeRecord("GCA_900000021", "GCA_900000021", "", version="2")
        erz = input_genomes.GenomeRecord("ERZ9000021", "ERZ9000021", "")
        folder = os.path.join(self.dir, "versions")
        os.makedirs(folder)
        for name in ("GCA_900000021.fna", "GCA_900000021.1.fna", "GCA_900000021.2.fna",
                     "ERZ9000021.fa"):
            write_lines(os.path.join(folder, name), [">a", "ACGT"])
        found, not_used = checksums.find_fasta_files(folder, [gca, erz])
        self.assertEqual([(r.genome_accession, os.path.basename(p)) for r, p in found],
                         [("GCA_900000021", "GCA_900000021.2.fna"),
                          ("ERZ9000021", "ERZ9000021.fa")])
        self.assertEqual(sorted(not_used), ["GCA_900000021.1.fna", "GCA_900000021.fna"])

    def test_missing_folder_stops_the_run(self):
        code, _ = run_main(["--accessions", self.accessions, "--fasta-dir",
                            os.path.join(self.dir, "nope"),
                            "--outdir", os.path.join(self.dir, "res2")])
        self.assertEqual(code, 1)


class TestDamagedFastaFile(TempDirTest):
    """A .gz file damaged in the middle raises zlib.error, not OSError, when read. The
    genome must get no_fasta_file with a warning, instead of the run stopping."""

    def test_damaged_gz_file(self):
        path = os.path.join(self.dir, "GCA_900000001.1.fna.gz")
        data = bytearray(gzip.compress(SAME.encode() * 200))
        data[len(data) // 2:len(data) // 2 + 20] = b"\xff" * 20
        with open(path, "wb") as handle:
            handle.write(bytes(data))
        record = input_genomes.GenomeRecord(genome_accession="GCA_900000001", version="1",
                                            input_accession="GCA_900000001",
                                            source_sample_status="")
        checksums.find_identical_sequences([record], self.dir)
        self.assertEqual(record.sequence_check, "no_fasta_file")


class TestClustersFile(TempDirTest):
    """Problems with the clusters file are reported before any work is done."""

    def test_missing_file_stops_the_run_before_phase_1(self):
        accessions = os.path.join(self.dir, "acc.txt")
        write_lines(accessions, ["GCA_900000001"])
        out = os.path.join(self.dir, "out")
        code, screen = run_main(["--accessions", accessions, "--gemsparcl-clusters",
                                 os.path.join(self.dir, "nope.csv"), "--outdir", out])
        self.assertEqual(code, 1)
        self.assertIn("nope.csv not found", screen)
        self.assertFalse(os.path.exists(os.path.join(out, "mags.tsv")))

    def test_empty_file(self):
        path = os.path.join(self.dir, "empty_clusters.csv")
        open(path, "w").close()
        with self.assertRaisesRegex(ValueError, "has no header line"):
            duplicates.read_gemsparcl_clusters(path, {"GCA_900000001.1"})


# ---------------------------------------------------------------------------
# ENA requests: retries, failures and the cache
# ---------------------------------------------------------------------------

class _Answer:
    """A successful HTTP answer, as urlopen() returns it."""

    def __init__(self, text):
        self.text = text

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def read(self):
        return self.text.encode("utf-8")


def http_error(code):
    return urllib.error.HTTPError(ena_portal_client.ENA_SEARCH_URL, code, "error", {},
                                  io.BytesIO(b"ENA's message"))


class ScriptedNetwork:
    """Stands in for urlopen(): each call gets the next outcome from the list, either the
    text of an answer or an exception to raise. Records what was sent."""

    def __init__(self, outcomes):
        self.outcomes = list(outcomes)
        self.sent = []

    def __call__(self, request, timeout=None):
        self.sent.append(urllib.parse.parse_qs(request.data.decode("utf-8")))
        outcome = self.outcomes.pop(0)
        if isinstance(outcome, Exception):
            raise outcome
        return _Answer(outcome)


ROWS = "sample_accession\nSAMEA2622837\n"   # ENA's answer to the test search: one sample


class TestEnaRequests(unittest.TestCase):

    def ask(self, outcomes, client=None, **search):
        """Send one search through a scripted network. Returns the rows, and the network,
        which records what was sent."""
        network = ScriptedNetwork(outcomes)
        client = client or ena_portal_client.EnaClient(retry_wait=0)
        search = search or {"query": 'sample_accession="SAMEA2622837"'}
        with mock.patch.object(ena_portal_client.urllib.request, "urlopen", network):
            rows = client.search("sample", ["sample_accession"], **search)
        return rows, network

    def test_answer_is_read(self):
        rows, network = self.ask([ROWS])
        self.assertEqual(rows, [{"sample_accession": "SAMEA2622837"}])
        self.assertEqual(len(network.sent), 1)

    def test_wrong_request_is_not_retried(self):
        for code in (400, 404, 414):
            with self.subTest(code):
                with self.assertRaisesRegex(ena_portal_client.EnaError,
                                            "ENA rejected the request"):
                    self.ask([http_error(code), ROWS])

    def test_temporary_failure_is_retried(self):
        for outcome in (http_error(503), "ERROR occurred while searching",
                        OSError("timed out")):
            with self.subTest(repr(outcome)):
                client = ena_portal_client.EnaClient(retry_wait=0)
                rows, network = self.ask([outcome, ROWS], client=client)
                self.assertEqual(len(rows), 1)
                self.assertEqual(len(network.sent), 2)
                self.assertEqual(client.request_count, 2)  # every attempt is counted

    def test_failure_after_every_attempt_stops_the_run(self):
        # So a failure is never read as "ENA found nothing".
        client = ena_portal_client.EnaClient(retry_wait=0)
        for outcome in (http_error(503), "ERROR occurred", OSError("timed out")):
            with self.subTest(repr(outcome)):
                network = ScriptedNetwork([outcome] * client.max_retries)
                with mock.patch.object(ena_portal_client.urllib.request, "urlopen",
                                       network):
                    with self.assertRaisesRegex(ena_portal_client.EnaError,
                                                "failed after 4 attempts"):
                        client.search("sample", ["sample_accession"], query="x")
                self.assertEqual(len(network.sent), client.max_retries)

    def test_cache_answers_the_same_request_again(self):
        with tempfile.TemporaryDirectory() as cache:
            client = ena_portal_client.EnaClient(cache_dir=cache, retry_wait=0)
            self.ask([ROWS], client=client)
            # The network has no answer left, so this one must come from the cache.
            rows, network = self.ask([], client=client)
            self.assertEqual(rows, [{"sample_accession": "SAMEA2622837"}])
            self.assertEqual(client.cache_hits, 1)
            self.assertEqual([f for f in os.listdir(cache) if f.endswith(".part")], [])

    def test_failed_answer_is_not_cached(self):
        with tempfile.TemporaryDirectory() as cache:
            client = ena_portal_client.EnaClient(cache_dir=cache, retry_wait=0,
                                                 max_retries=1)
            with self.assertRaises(ena_portal_client.EnaError):
                self.ask(["ERROR occurred"], client=client)
            self.assertEqual(os.listdir(cache), [])

    def test_empty_answer_to_a_list_is_asked_again_once(self):
        # During outages ENA sometimes answers with an empty table instead of an error.
        header_only = "sample_accession\n"
        for outcomes, found in [([header_only, ROWS], 1), ([header_only, header_only], 0)]:
            with self.subTest(found=found):
                rows, network = self.ask(outcomes, accessions=["SAMEA2622837"])
                self.assertEqual(len(rows), found)
                self.assertEqual(len(network.sent), 2)

    def test_empty_answer_is_not_cached(self):
        with tempfile.TemporaryDirectory() as cache:
            client = ena_portal_client.EnaClient(cache_dir=cache, retry_wait=0)
            self.ask(["sample_accession\n"], client=client)
            self.assertEqual(os.listdir(cache), [])

    def test_sample_accession_forms_go_in_separate_requests(self):
        _, network = self.ask([ROWS, ROWS], accessions=["SAMEA2622837", "ERS811241"])
        sent = sorted(s["includeAccessions"][0] for s in network.sent)
        self.assertEqual(sent, ["ERS811241", "SAMEA2622837"])

    def test_accessions_are_sent_in_batches(self):
        client = ena_portal_client.EnaClient(retry_wait=0, batch_size=2)
        accessions = ["GCA_90000000%s" % i for i in range(1, 6)]
        _, network = self.ask([ROWS] * 3, client=client, accessions=accessions)
        self.assertEqual([s["includeAccessions"][0].count(",") + 1 for s in network.sent],
                         [2, 2, 1])

    def test_ena_failure_ends_the_run_with_an_error(self):
        class FailingClient(FakeClient):
            def search(self, *args, **kwargs):
                raise ena_portal_client.EnaError("ENA request failed after 4 attempts")

        with tempfile.TemporaryDirectory() as out:
            accessions = os.path.join(out, "acc.txt")
            write_lines(accessions, ["GCA_900000001"])
            code, screen = run_main(["--accessions", accessions, "--outdir", out],
                                    client=FailingClient)
            self.assertEqual(code, 1)
            self.assertIn("ERROR: ENA request failed", screen)
            self.assertFalse(os.path.exists(os.path.join(out, "mags.tsv")))


# ---------------------------------------------------------------------------
# The example in examples/, run end to end on saved ENA answers
# ---------------------------------------------------------------------------

EXAMPLES = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                        "examples")


class TestExample(TempDirTest):
    """Both phases on the example, with the output compared to examples/expected/.
    ENA's answers come from examples/ena_cache/; a search not saved there gets an empty
    table, because empty answers are not saved. If the script now sends a new search
    that should find something, the test fails: run the example again on ENA and update
    examples/expected/."""

    def test_output_matches_expected(self):
        def ena_finds_nothing(*args, **kwargs):
            return _Answer("accession\n")

        args = ["--accessions", os.path.join(EXAMPLES, "accessions.txt"),
                "--fasta-dir", os.path.join(EXAMPLES, "fasta"),
                "--gemsparcl-clusters", os.path.join(EXAMPLES, "gemsparcl_clusters.csv"),
                "--cache-dir", os.path.join(EXAMPLES, "ena_cache"),
                "--outdir", self.dir]
        with mock.patch.object(ena_portal_client.urllib.request, "urlopen",
                               ena_finds_nothing), \
                mock.patch.object(ena_portal_client.time, "sleep"), \
                contextlib.redirect_stderr(io.StringIO()):
            cli.main(args)
        for name in ["mags.tsv", "duplicates.tsv", "organism_check_candidates.tsv",
                     "identical_sequences.tsv"]:
            with self.subTest(name):
                with open(os.path.join(self.dir, name), encoding="utf-8") as got, \
                        open(os.path.join(EXAMPLES, "expected", name),
                             encoding="utf-8") as expected:
                    self.assertEqual(got.read(), expected.read())


if __name__ == "__main__":
    unittest.main()
