"""Student-implemented global alignment, center-star MSA and conservation scores."""
from collections import Counter
from math import log2

MATCH, MISMATCH, GAP = 2, -1, -2


def pairwise_align(first: str, second: str) -> tuple[str, str]:
    """Needleman-Wunsch global alignment, with deterministic diagonal/up/left ties."""
    n, m = len(first), len(second)
    # Matrix of scores and compact traceback directions (0 diag, 1 up, 2 left).
    scores = [[0] * (m + 1) for _ in range(n + 1)]
    trace = [bytearray(m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        scores[i][0], trace[i][0] = i * GAP, 1
    for j in range(1, m + 1):
        scores[0][j], trace[0][j] = j * GAP, 2
    for i in range(1, n + 1):
        prev, row, dirs = scores[i-1], scores[i], trace[i]
        x = first[i-1]
        for j in range(1, m + 1):
            diag = prev[j-1] + (MATCH if x == second[j-1] else MISMATCH)
            up = prev[j] + GAP
            left = row[j-1] + GAP
            if diag >= up and diag >= left:
                row[j], dirs[j] = diag, 0
            elif up >= left:
                row[j], dirs[j] = up, 1
            else:
                row[j], dirs[j] = left, 2
    i, j = n, m
    out_a, out_b = [], []
    while i or j:
        direction = trace[i][j]
        if direction == 0:
            out_a.append(first[i-1]); out_b.append(second[j-1]); i -= 1; j -= 1
        elif direction == 1:
            out_a.append(first[i-1]); out_b.append('-'); i -= 1
        else:
            out_a.append('-'); out_b.append(second[j-1]); j -= 1
    return ''.join(reversed(out_a)), ''.join(reversed(out_b))


def _decompose(reference: str, aligned_ref: str, aligned_other: str):
    """Return insertion strings in each reference boundary + residue mapping."""
    assert aligned_ref.replace('-', '') == reference
    insertions = [''] * (len(reference) + 1)
    residues = [''] * len(reference)
    index = 0
    for r, o in zip(aligned_ref, aligned_other):
        if r == '-':
            insertions[index] += o
        else:
            residues[index] = o
            index += 1
    return insertions, residues


def build_msa(sequences: dict[str, str] | list[str]) -> dict[str, str]:
    """Reference-anchored centre-star MSA using own pairwise global aligner.

    Pairwise align each sequence to longest reference and reconcile all insertions
    at every reference boundary. Existing sequences get gap padding where needed.
    """
    if isinstance(sequences, dict):
        items = list(sequences.items())
    else:
        items = [(f'seq_{i+1}', seq) for i, seq in enumerate(sequences)]
    if not items or any(not seq for _, seq in items):
        raise ValueError('Supply one or more nonempty sequences')
    names = [k for k, _ in items]
    if len(names) != len(set(names)):
        raise ValueError('Sequence names must be unique')
    reference = max(items, key=lambda item: len(item[1]))[1]
    pieces = {}
    widths = [0] * (len(reference) + 1)
    for name, seq in items:
        aligned_ref, aligned_seq = pairwise_align(reference, seq)
        inserts, residues = _decompose(reference, aligned_ref, aligned_seq)
        pieces[name] = (inserts, residues)
        widths = [max(old, len(new)) for old, new in zip(widths, inserts)]
    result = {}
    for name, (inserts, residues) in pieces.items():
        result[name] = ''.join(
            inserts[i] + '-' * (widths[i] - len(inserts[i])) +
            (residues[i] if i < len(reference) else '')
            for i in range(len(reference) + 1)
        )
    assert len(set(map(len, result.values()))) == 1
    assert all(result[name].replace('-', '') == seq for name, seq in items)
    return result


def sp_score(alignment: dict[str, str] | list[str]) -> int:
    """All unordered sequence pairs, match +2, mismatch -1, single gap -2, gap-gap 0."""
    rows = list(alignment.values()) if isinstance(alignment, dict) else list(alignment)
    if len({len(row) for row in rows}) > 1:
        raise ValueError('Alignment rows must be equal length')
    total = 0
    for col in zip(*rows):
        for i in range(len(col)):
            for j in range(i+1, len(col)):
                a, b = col[i], col[j]
                if a == b == '-':
                    continue
                total += GAP if '-' in (a, b) else MATCH if a == b else MISMATCH
    return total


def column_entropy(column: list[str] | tuple[str, ...] | str) -> float:
    """Shannon entropy in bits, after dropping gaps."""
    residues = [c for c in column if c != '-']
    if not residues:
        return 0.0
    counts = Counter(residues)
    return -sum((n/len(residues))*log2(n/len(residues)) for n in counts.values())


def column_conservation(alignment: dict[str, str] | list[str]) -> list[dict]:
    rows = list(alignment.values()) if isinstance(alignment, dict) else list(alignment)
    if not rows or len({len(s) for s in rows}) != 1:
        raise ValueError('Expected nonempty, equal-length aligned rows')
    columns = []
    for position, col in enumerate(zip(*rows), start=1):
        gap_fraction = col.count('-') / len(col)
        valid = gap_fraction <= .5
        columns.append({'position': position, 'gap_fraction': gap_fraction,
                        'entropy': column_entropy(col),
                        'conservation': log2(20) - column_entropy(col) if valid else None,
                        'included': valid})
    return columns


def conservation_score(alignment: dict[str, str] | list[str]) -> float:
    values = [row['conservation'] for row in column_conservation(alignment)
              if row['included']]
    if not values:
        raise ValueError('Alignment has no columns with at most 50% gaps')
    return sum(values)/len(values)
