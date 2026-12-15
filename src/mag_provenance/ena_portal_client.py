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

from .common import LOG, dedupe


# Sample, run and range accessions: SAMEA2622837 (or SAMN..., SAMD...), ERS492926 (or
# SRS..., DRS...), ERR982800 (or SRR..., DRR...), ERS9142775-ERS9142786. The patterns
# are strict because up to 500 values go in one request, and one malformed value (e.g.
# SAMN3962392, a digit short) makes ENA reject the whole request with HTTP 400.
RE_BIOSAMPLE = re.compile(r"^(SAMEA?[0-9]{6,}|SAM[ND][0-9]{8})$")
RE_SECONDARY = re.compile(r"^[EDS]RS[0-9]{6,}$")
RE_RUN = re.compile(r"^[EDS]RR[0-9]{6,}$")
RE_RANGE = re.compile(r"^([EDS]R[SR]|SAMEA?|SAM[ND])([0-9]{6,})-\1([0-9]{6,})$")


# ---------------------------------------------------------------------------
# Searching ENA (phase 1)
# ---------------------------------------------------------------------------
#
# Every search is a POST: a GET with hundreds of accessions makes the URL too long.
#
# A failed request (an HTTP error, a failed connection, or an answer containing "ERROR
# occurred", which ENA sometimes sends with HTTP 200) is retried. If it still fails, the
# run stops with an error. An empty answer can't be told apart from "nothing found",
# even when ENA sends it because it is struggling.

ENA_SEARCH_URL = "https://www.ebi.ac.uk/ena/portal/api/search"
ENA_ERROR_MARKER = "ERROR occurred"

# HTTP codes that mean the request itself is wrong, so it is not retried: 400 (e.g. an
# ERZ accession sent to the assembly endpoint), 404 and 414 (request too long).
PERMANENT_HTTP_CODES = frozenset({400, 404, 414})

# One row of an ENA answer: {field name: value}.
Row = Dict[str, str]


class EnaError(RuntimeError):
    """A request ENA rejected, or one that still failed after all retries."""


def or_queries(field: str, values: List[str], batch_size: int, suffix: str = ""
               ) -> Iterator[str]:
    """Build queries for many values: one query per batch_size values, joined with OR,
    with suffix added to each value:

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
    """Split accessions into BioSample accessions (SAMEA2622837), ERS accessions
    (ERS492926) and the rest (GCA_937896655, ERR982800), because a request with both
    SAMEA2622837 and ERS492926 in it gets HTTP 400."""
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
    a later run reads that file instead of asking ENA. Empty answers are not saved.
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
        """The cache file for this request (named by its SHA-256), or None without a
        cache."""
        if not self.cache_dir:
            return None
        key = json.dumps(payload, sort_keys=True)
        digest = hashlib.sha256(key.encode("utf-8")).hexdigest()
        return os.path.join(self.cache_dir, digest + ".tsv")

    def _post(self, payload: Dict[str, str]) -> str:
        """Return ENA's answer to one request, from the cache if it holds it. Raises
        EnaError if the request is rejected or still fails after all retries."""
        path = self._cache_path(payload)
        if path and os.path.exists(path):
            with open(path, "r", encoding="utf-8") as handle:
                text = handle.read()
            # An empty answer saved by an older version of the script is asked again.
            if self._parse_tsv(text):
                self.cache_hits += 1
                return text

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
                    if path and self._parse_tsv(text):
                        # Write to a .part file, then rename it, so a job killed while
                        # writing never leaves a half-written answer in the cache.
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
                # Network failures and timeouts. Any other exception is a bug, and is
                # not retried.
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
        """Search one ENA result type (e.g. "sample") with a query (e.g.
        'sample_accession="SAMEA2622837"') or a list of accessions, sent up to 500 per
        request. Returns every row as {field: value}.

        When ENA is struggling, it sometimes answers with an empty table instead of an
        error (e.g. no run for SAMEA5534342, which has the run ERR3313661), so a list of
        accessions that gets an empty answer is asked again once.
        """
        base = {
            "result": result,
            "fields": ",".join(fields),
            "format": "tsv",
            "limit": "0",  # 0 means no limit
        }

        if accessions is not None:
            rows = []
            for group in split_accessions_by_form(dedupe(a for a in accessions if a)):
                for start in range(0, len(group), self.batch_size):
                    payload = dict(base)
                    payload["includeAccessions"] = ",".join(
                        group[start:start + self.batch_size])
                    batch = self._parse_tsv(self._post(payload))
                    if not batch:
                        if self.retry_wait:
                            time.sleep(self.retry_wait)
                        batch = self._parse_tsv(self._post(payload))
                        if batch:
                            LOG.warning("ENA's answer was empty, and not when asked "
                                        "again (result=%s)", result)
                    rows.extend(batch)
            return rows

        payload = dict(base)
        payload["query"] = query or ""
        return self._parse_tsv(self._post(payload))
