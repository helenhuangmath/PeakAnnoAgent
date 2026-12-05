"""Reading peak files. Coordinates are zero-based and half-open, as in BED, and stay that way."""
from __future__ import annotations

import gzip
import math
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import List, Optional

import numpy as np


@dataclass
class Peaks:
    ids: List[str]
    chrom: np.ndarray          # object array of chromosome names
    start: np.ndarray          # int64, zero-based
    end: np.ndarray            # int64, exclusive
    score: Optional[np.ndarray] = None   # float64 peak score (BED column 5), or None when the file has none
    notes: List[str] = field(default_factory=list)   # what was changed on reading (reported as warnings)

    def __len__(self) -> int:
        return len(self.ids)

    def subset(self, keep) -> "Peaks":
        keep = np.asarray(keep)
        idx = np.flatnonzero(keep) if keep.dtype == bool else keep
        return Peaks([self.ids[i] for i in idx], self.chrom[idx], self.start[idx], self.end[idx],
                     None if self.score is None else self.score[idx], list(self.notes))

    def write_bed(self, path) -> str:
        """Four columns (chrom, start, end, name), plus the score as column 5 when the peaks have one."""
        with open(path, "w") as handle:
            for i in range(len(self)):
                line = f"{self.chrom[i]}\t{self.start[i]}\t{self.end[i]}\t{self.ids[i]}"
                if self.score is not None:
                    line += f"\t{format_score(self.score[i])}"
                handle.write(line + "\n")
        return str(path)


def format_score(value) -> str:
    value = float(value)
    return str(int(value)) if value.is_integer() else repr(value)


def _whole_number(text: str) -> int:
    try:
        return int(text)
    except ValueError:
        value = float(text)                      # raises ValueError for non-numbers
        if value != int(value):
            raise ValueError("Peak coordinates must be whole numbers.") from None
        return int(value)


def _is_number(text: str) -> bool:
    try:
        float(text)
        return True
    except ValueError:
        return False


def _scores(rows: List[List[str]], column: Optional[int]) -> Optional[np.ndarray]:
    """The score column as numbers, or None unless every peak has a finite number there."""
    if column is None or any(len(r) <= column for r in rows):
        return None
    try:
        values = [float(r[column]) for r in rows]
    except ValueError:
        return None
    if not all(math.isfinite(v) for v in values):
        return None
    return np.array(values, dtype=np.float64)


ENSEMBL_CHROM = re.compile(r"([0-9]{1,2}|X|Y|M|MT)$")


def add_chr_prefix(chrom: np.ndarray):
    """Ensembl/NCBI-style names (1, 2, X, MT) -> UCSC style (chr1, chr2, chrX, chrM), as the gene models use.

    Applied only when no name in the file starts with "chr" and most peaks are on a numbered or sex
    chromosome; other names (unplaced Ensembl contigs such as GL456210.1) are left as they are and QC
    then drops them as non-standard. Returns (names, note or None)."""
    names = set(chrom.tolist())
    if not names or any(str(c).startswith("chr") for c in names):
        return chrom, None
    hits = np.array([bool(ENSEMBL_CHROM.match(str(c))) for c in chrom])
    if hits.mean() < 0.5:
        return chrom, None
    fixed = np.array([("chrM" if c in ("M", "MT") else f"chr{c}") if h else c for c, h in zip(chrom, hits)],
                     dtype=object)
    example = next(str(c) for c, h in zip(chrom, hits) if h)
    note = (f"Chromosome names had no 'chr' prefix (Ensembl style, e.g. '{example}'); it was added to match the "
            f"gene models ({example} -> {'chrM' if example in ('M', 'MT') else 'chr' + example}"
            f"{', MT -> chrM' if 'MT' in names and example != 'MT' else ''}).")
    return fixed, note


def read_peak_file(path) -> Peaks:
    """BED, narrowPeak/broadPeak, or a tab-separated table with Chr/Start/End columns.

    The peak score is kept when the file has one: column 5 of a BED/narrowPeak/broadPeak file, or
    a column named "score" in a table with a header. It is used to choose the strongest peaks for
    the motif scan."""
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        lines = [ln.rstrip("\r\n") for ln in handle
                 if ln.strip() and not ln.startswith(("#", "track", "browser"))]
    if not lines:
        raise ValueError("The peak file contains no peaks.")
    rows = [ln.split("\t") if "\t" in ln else ln.split() for ln in lines]
    header = None
    first = rows[0]
    if len(first) >= 3 and not (_is_number(first[1]) and _is_number(first[2])):
        header, rows = [h.strip() for h in first], rows[1:]
    if any(len(r) < 3 for r in rows):
        raise ValueError("Peak file must contain at least three columns: Chr, Start, End.")
    c_chr, c_start, c_end, c_id = 0, 1, 2, (3 if rows and len(rows[0]) > 3 else None)
    c_score = 4                                   # BED column 5
    if header:
        lower = [h.lower() for h in header]
        c_score = lower.index("score") if "score" in lower else None
        if all(k in lower for k in ("chr", "start", "end")):
            c_chr, c_start, c_end = lower.index("chr"), lower.index("start"), lower.index("end")
            c_id = next((lower.index(k) for k in ("peakid", "name", "peak") if k in lower), None)
    if not rows:
        raise ValueError("The peak file contains no peaks.")
    chrom, note = add_chr_prefix(np.array([r[c_chr] for r in rows], dtype=object))
    start = np.array([_whole_number(r[c_start]) for r in rows], dtype=np.int64)
    end = np.array([_whole_number(r[c_end]) for r in rows], dtype=np.int64)
    ids = [r[c_id] if c_id is not None and c_id < len(r) else "" for r in rows]
    if not all(ids) or len(set(ids)) != len(ids) or all(i in (".", "") for i in ids):
        ids = [f"peak_{i + 1:05d}" for i in range(len(rows))]
    return Peaks(ids, chrom, start, end, _scores(rows, c_score), [note] if note else [])


def check_intervals(peaks: Peaks) -> None:
    if len(peaks) and (np.any(peaks.start < 0) or np.any(peaks.end <= peaks.start)):
        raise ValueError("Peaks must use valid zero-based, half-open intervals: 0 <= Start < End.")
