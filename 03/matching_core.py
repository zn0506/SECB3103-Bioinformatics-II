"""Core sequence matching algorithms and FASTQ/NCBI utilities for Lab 3.

Implemented from scratch using only the Python standard library and ``requests``
for NCBI E-utilities retrieval:
    - fetch_genome(accession)
    - gc_content(seq)
    - revcomp(seq)
    - naive(p, t)
    - boyer_moore(p, t)
    - parse_fastq(content, max_reads=None)
    - match_reads(reads, genome, algorithm="Boyer-Moore")
"""

from __future__ import annotations

from dataclasses import dataclass
import time
from typing import Iterable

import requests

NCBI_EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

SAMPLE_GENOMES = {
    "Escherichia phage lambda (NC_001416.1)": "NC_001416.1",
    "Escherichia phage phiX174 (NC_001422.1)": "NC_001422.1",
}

_COMPLEMENT = str.maketrans(
    "ACGTNacgtn",
    "TGCANtgcan",
)


@dataclass(frozen=True)
class FastqRead:
    name: str
    sequence: str


@dataclass(frozen=True)
class ReadMatchResult:
    name: str
    sequence: str
    forward_offsets: list[int]
    reverse_offsets: list[int]

    @property
    def matched(self) -> bool:
        return bool(self.forward_offsets or self.reverse_offsets)

    @property
    def match_count(self) -> int:
        return len(self.forward_offsets) + len(self.reverse_offsets)

    @property
    def strand(self) -> str:
        has_fwd = bool(self.forward_offsets)
        has_rev = bool(self.reverse_offsets)
        if has_fwd and has_rev:
            return "forward & reverse"
        if has_fwd:
            return "forward"
        if has_rev:
            return "reverse"
        return "none"

    @property
    def all_offsets(self) -> list[int]:
        return sorted(set(self.forward_offsets) | set(self.reverse_offsets))


def fetch_genome(accession: str, timeout: float = 20.0) -> tuple[str, str]:
    """Fetch a nucleotide FASTA record from NCBI E-utilities by accession.

    Returns ``(description, sequence)`` where ``description`` is the FASTA
    header (without the leading ``>``) and ``sequence`` is the uppercased
    concatenated sequence string.
    """
    acc = accession.strip()
    if not acc:
        raise ValueError("Please enter an NCBI accession number.")

    params = {
        "db": "nuccore",
        "id": acc,
        "rettype": "fasta",
        "retmode": "text",
    }
    try:
        response = requests.get(NCBI_EFETCH_URL, params=params, timeout=timeout)
    except requests.RequestException as exc:
        raise ConnectionError(f"Could not reach NCBI E-utilities: {exc}") from exc

    if response.status_code != 200:
        raise ValueError(
            f"Accession '{acc}' could not be retrieved (HTTP {response.status_code})."
        )

    text = response.text.strip()
    if not text or not text.startswith(">"):
        raise ValueError(
            f"Accession '{acc}' was not found or did not return a FASTA record."
        )

    lines = [line.strip() for line in text.splitlines() if line.strip()]
    description = lines[0][1:].strip()
    sequence = "".join(lines[1:]).upper()
    if not sequence:
        raise ValueError(f"Accession '{acc}' returned an empty sequence.")

    return description, sequence


def gc_content(seq: str) -> float:
    """Return GC percentage (0.0 to 100.0) of a DNA sequence."""
    if not seq:
        return 0.0
    upper = seq.upper()
    gc = upper.count("G") + upper.count("C")
    return (gc / len(upper)) * 100.0


def revcomp(seq: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    return seq.translate(_COMPLEMENT)[::-1]


def naive(p: str, t: str) -> list[int]:
    """Return all 0-based start offsets of pattern ``p`` in text ``t``."""
    m = len(p)
    n = len(t)
    if m == 0 or m > n:
        return []

    offsets: list[int] = []
    for i in range(n - m + 1):
        match = True
        for j in range(m):
            if t[i + j] != p[j]:
                match = False
                break
        if match:
            offsets.append(i)
    return offsets


def boyer_moore(p: str, t: str) -> list[int]:
    """Return all 0-based start offsets of ``p`` in ``t`` using Boyer-Moore.

    Uses the bad-character rule (rightmost occurrence of each character in ``p``).
    """
    m = len(p)
    n = len(t)
    if m == 0 or m > n:
        return []

    last: dict[str, int] = {}
    for idx, ch in enumerate(p):
        last[ch] = idx

    offsets: list[int] = []
    s = 0
    while s <= n - m:
        j = m - 1
        while j >= 0 and p[j] == t[s + j]:
            j -= 1
        if j < 0:
            offsets.append(s)
            # Shift past the match using bad-character lookahead if possible.
            if s + m < n:
                s += m - last.get(t[s + m], -1)
            else:
                s += 1
        else:
            bad_idx = last.get(t[s + j], -1)
            shift = max(1, j - bad_idx)
            s += shift
    return offsets


def parse_fastq(
    source: str | Iterable[str], max_reads: int | None = None
) -> list[FastqRead]:
    """Parse FASTQ text or lines into a list of ``FastqRead`` objects."""
    if isinstance(source, str):
        lines = source.splitlines()
    else:
        lines = list(source)

    reads: list[FastqRead] = []
    i = 0
    total_lines = len(lines)
    while i < total_lines:
        header = lines[i].strip()
        if not header:
            i += 1
            continue
        if not header.startswith("@"):
            raise ValueError(f"Invalid FASTQ header at line {i + 1}: {header!r}")
        if i + 3 >= total_lines:
            raise ValueError("Incomplete FASTQ record at end of file.")

        seq = lines[i + 1].strip().upper()
        sep = lines[i + 2].strip()
        if not sep.startswith("+"):
            raise ValueError(f"Invalid FASTQ separator at line {i + 3}: {sep!r}")

        name = header[1:].split()[0]
        reads.append(FastqRead(name=name, sequence=seq))
        if max_reads is not None and len(reads) >= max_reads:
            break
        i += 4

    return reads


def run_matching(
    reads: list[FastqRead],
    genome: str,
    algorithm: str,
) -> tuple[list[ReadMatchResult], float]:
    """Match each read (forward and reverse complement) against ``genome``.

    ``algorithm`` must be ``"Naive"`` or ``"Boyer-Moore"``.
    Returns ``(results, elapsed_seconds)``.
    """
    if algorithm == "Naive":
        matcher = naive
    elif algorithm in ("Boyer-Moore", "Boyer–Moore"):
        matcher = boyer_moore
    else:
        raise ValueError(f"Unknown algorithm: {algorithm}")

    genome_upper = genome.upper()
    results: list[ReadMatchResult] = []
    start = time.perf_counter()
    for read in reads:
        seq = read.sequence.upper()
        fwd = matcher(seq, genome_upper)
        rev = matcher(revcomp(seq), genome_upper)
        results.append(
            ReadMatchResult(
                name=read.name,
                sequence=seq,
                forward_offsets=fwd,
                reverse_offsets=rev,
            )
        )
    elapsed = time.perf_counter() - start
    return results, elapsed
