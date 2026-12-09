import hashlib
import http.client
import json
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from typing import Dict, Iterable, Iterator, List, Optional

from .common import LOG, _dedupe


# What each type of value in a derived_from field looks like:
#   RE_BIOSAMPLE   SAMEA2622837, SAMN39623922, SAMD00202456 (same pattern ENA uses)
#   RE_SECONDARY   ERS492926, also SRS... and DRS...
#   RE_RUN         ERR982800, also SRR... and DRR...
#   RE_RANGE       ERS9142775-ERS9142786, SAMEA11496486-SAMEA11496497 or
#                  ERR7625732-ERR7625754: the same prefix on both sides
# The patterns are strict because these values are sent to ENA up to 500 per request,
# and a single malformed one (e.g. SAMN3962392, which is SAMN39623922 with a digit
# missing) makes ENA reject the whole request with HTTP 400.
RE_BIOSAMPLE = re.compile(r"^(SAMEA?[0-9]{6,}|SAM[ND][0-9]{8})$")
RE_SECONDARY = re.compile(r"^[EDS]RS[0-9]{6,}$")
RE_RUN = re.compile(r"^[EDS]RR[0-9]{6,}$")
RE_RANGE = re.compile(r"^([EDS]R[SR]|SAMEA?|SAM[ND])([0-9]{6,})-\1([0-9]{6,})$")


# ---------------------------------------------------------------------------
# Searching ENA (phase 1)
# ---------------------------------------------------------------------------
#
# Every search is a POST to ENA_SEARCH_URL. A GET with hundreds of accessions makes the
# URL too long, and ENA rejects it.
#
# A request has failed when ENA returns an HTTP error, the connection fails, or the
# answer contains "ERROR occurred" (ENA sometimes reports a temporary failure this way,
# with HTTP 200). A failed request is retried. If it still fails, the run stops with
# an error, so a failure is never read as "ENA found nothing" and reported as
# "no duplicates".

ENA_SEARCH_URL = "https://www.ebi.ac.uk/ena/portal/api/search"
ENA_ERROR_MARKER = "ERROR occurred"

# HTTP codes that mean the request itself is wrong, so it is not retried: 400 (e.g. an
# ERZ accession sent to the assembly endpoint, or SAMEA... and ERS... in one request),
# 404 (unknown endpoint), 414 (request too long). Other codes, such as 500 or 503, are
# retried.
PERMANENT_HTTP_CODES = frozenset({400, 404, 414})

# One row of an ENA answer: {field name: value}.
Row = Dict[str, str]


class EnaError(RuntimeError):
    """A request ENA rejected, or one that still failed after all retries."""


def or_queries(field: str, values: List[str], batch_size: int, suffix: str = ""
               ) -> Iterator[str]:
    """Search ENA for many values: one query per batch_size values, joined with OR.
    suffix is added to each value:

        or_queries("related_sample_accession", ["SAMEA2622837", "ERS492926"], 500,
                   suffix=":derived_from") ->
        'related_sample_accession="SAMEA2622837:derived_from" OR
         related_sample_accession="ERS492926:derived_from"'
    """
    for start in range(0, len(values), batch_size):
        yield " OR ".join('%s="%s%s"' % (field, value, suffix)
                          for value in values[start:start + batch_size])


class EnaHttpError(Exception):
    """An HTTP error status from ENA. EnaClient uses the code to decide whether to retry."""

    def __init__(self, status_code: int, body: str = "") -> None:
        super().__init__("HTTP %s" % status_code)
        self.status_code = status_code
        self.body = body


def _http_post(url: str, data: Dict[str, str], timeout: float) -> str:
    """POST form data and return the response text. An HTTP error status raises
    EnaHttpError."""
    request = urllib.request.Request(url, data=urllib.parse.urlencode(data).encode("utf-8"))
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            return response.read().decode("utf-8", errors="replace")
    except urllib.error.HTTPError as exc:
        try:
            body = exc.read().decode("utf-8", errors="replace")
        except OSError:
            body = ""
        raise EnaHttpError(exc.code, body)


def split_accessions_by_form(accessions: Iterable[str]) -> List[List[str]]:
    """Split accessions into the groups ENA accepts together in one request:

        SAMEA2622837, SAMN39623922    BioSample accessions
        ERS492926, SRS20266877        ERS accessions
        everything else               e.g. GCA_937896655, ERR982800

    A request with both SAMEA2622837 and ERS492926 in it gets HTTP 400.
    """
    biosample, secondary, other = [], [], []
    for accession in accessions:
        if RE_BIOSAMPLE.match(accession):
            biosample.append(accession)
        elif RE_SECONDARY.match(accession):
            secondary.append(accession)
        else:
            other.append(accession)
    return [group for group in (biosample, secondary, other) if group]


class EnaClient:
    """Sends searches to the ENA Portal API.

    A failed request is tried up to 4 times, waiting 5, 10 and 15 seconds in between.
    With cache_dir, each answer is saved as <cache_dir>/<hash of the request>.tsv, and
    the same request in a later run reads that file instead of asking ENA. request_count
    and cache_hits are shown in the phase 1 summary.
    """

    def __init__(self, cache_dir: Optional[str] = None, timeout: float = 180,
                 max_retries: int = 4, retry_wait: float = 5.0,
                 batch_size: int = 500) -> None:
        self.cache_dir = cache_dir
        self.timeout = timeout
        self.max_retries = max_retries
        self.retry_wait = retry_wait
        self.batch_size = batch_size
        self.request_count = 0
        self.cache_hits = 0
        if self.cache_dir:
            os.makedirs(self.cache_dir, exist_ok=True)

    def _cache_path(self, payload: Dict[str, str]) -> Optional[str]:
        """The cache file for this request, or None when there is no cache. Its name is the
        SHA-256 of the request, so the same request always maps to the same file."""
        if not self.cache_dir:
            return None
        key = json.dumps(payload, sort_keys=True)
        digest = hashlib.sha256(key.encode("utf-8")).hexdigest()
        return os.path.join(self.cache_dir, digest + ".tsv")

    def _post(self, payload: Dict[str, str]) -> str:
        """Send one request and return ENA's answer as text. Reads the cache first if there
        is one. Raises EnaError if the request is rejected or still fails after all
        retries."""
        path = self._cache_path(payload)
        if path and os.path.exists(path):
            self.cache_hits += 1
            with open(path, "r", encoding="utf-8") as handle:
                return handle.read()

        last_error = None
        for attempt in range(1, self.max_retries + 1):
            try:
                self.request_count += 1
                text = _http_post(ENA_SEARCH_URL, payload, self.timeout)
                if ENA_ERROR_MARKER in text:
                    last_error = "ENA's answer said '%s'" % ENA_ERROR_MARKER
                    LOG.warning("ENA's answer said '%s', attempt %s/%s (result=%s)",
                                ENA_ERROR_MARKER, attempt, self.max_retries,
                                payload.get("result"))
                else:
                    if path:
                        # Write to <file>.part first, then rename it. If the job is
                        # killed while writing, only the .part file is left, and the
                        # next run asks ENA again instead of reading a half-written answer.
                        partial = path + ".part"
                        with open(partial, "w", encoding="utf-8") as handle:
                            handle.write(text)
                        os.replace(partial, path)
                    return text
            except EnaHttpError as exc:
                last_error = "HTTP %s %s" % (exc.status_code, exc.body[:200])
                if exc.status_code in PERMANENT_HTTP_CODES:
                    raise EnaError(
                        "ENA rejected the request (result=%s): %s"
                        % (payload.get("result"), last_error)
                    )
                LOG.warning("ENA HTTP %s, attempt %s/%s", exc.status_code, attempt,
                            self.max_retries)
            except (OSError, http.client.HTTPException) as exc:
                # Network failures and timeouts. Anything else is a bug in this script and
                # is raised straight away instead of being retried.
                last_error = str(exc)
                LOG.warning("ENA request failed, attempt %s/%s: %s", attempt,
                            self.max_retries, exc)
            if attempt < self.max_retries and self.retry_wait:
                time.sleep(self.retry_wait * attempt)

        raise EnaError("ENA request failed after %s attempts (result=%s): %s"
                       % (self.max_retries, payload.get("result"), last_error))

    @staticmethod
    def _parse_tsv(text: str) -> List[Row]:
        """Turn ENA's TSV answer into one dict per row, keyed by the header line. A row with
        fewer values than the header is padded with "" so it is kept."""
        lines = [line for line in text.split("\n") if line.strip()]
        if len(lines) < 2:
            return []
        header = lines[0].split("\t")
        rows = []
        for line in lines[1:]:
            values = line.split("\t")
            values += [""] * (len(header) - len(values))
            rows.append(dict(zip(header, values)))
        return rows

    def search(self, result: str, fields: List[str], query: Optional[str] = None,
               accessions: Optional[Iterable[str]] = None) -> List[Row]:
        """Search one ENA result type (e.g. "assembly", "sample") and return every row as a
        dict with the requested fields.

        Give one of:
          query       a search expression, e.g. 'sample_accession="SAMEA2622837"'
          accessions  a list of accessions to fetch. Duplicates are removed, BioSample
                      accessions (SAM...) and ERS accessions (ERS...) go in separate
                      requests, and each request holds up to 500 accessions.
        """
        base = {
            "result": result,
            "fields": ",".join(fields),
            "format": "tsv",
            "limit": "0",  # 0 means no limit
        }

        if accessions is not None:
            rows = []
            for group in split_accessions_by_form(_dedupe(a for a in accessions if a)):
                for start in range(0, len(group), self.batch_size):
                    payload = dict(base)
                    payload["includeAccessions"] = ",".join(
                        group[start:start + self.batch_size])
                    rows.extend(self._parse_tsv(self._post(payload)))
            return rows

        payload = dict(base)
        payload["query"] = query or ""
        return self._parse_tsv(self._post(payload))
