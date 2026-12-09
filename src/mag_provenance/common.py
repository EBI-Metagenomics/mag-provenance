import csv
import logging
from typing import Iterable, List, Sequence


LOG = logging.getLogger("mag_source_duplicates")


def _dedupe(items: Iterable[str]) -> List[str]:
    """Remove duplicates but keep the original order, so output is the same on every run."""
    return list(dict.fromkeys(items))


def _join(values: Iterable[str]) -> str:
    return ",".join(values)


def _write_tsv(path: str, columns: List[str], rows: Iterable[Sequence[str]]) -> None:
    """Write a tab-separated file: a header line with the column names, then the rows."""
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)


def _number(value: int) -> str:
    """1234 -> "1,234"."""
    return "{:,}".format(value)
