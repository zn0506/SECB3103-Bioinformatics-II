"""Core pairwise sequence alignment algorithms (written from scratch).

Implements
    * global alignment - Needleman-Wunsch
    * local alignment  - Smith-Waterman

Only the Python standard library is used, so the dynamic-programming
algorithm itself is fully visible: no Bio.Align, no parasail, no numpy.

Matrix convention
-----------------
    rows    -> sequence 1  (vertical, index i)
    columns -> sequence 2  (horizontal, index j)
    matrix[i][j] is the best score of aligning seq1[:i] with seq2[:j].

Pointers are stored as short strings made of "D" (diagonal), "U" (up),
"L" (left) and "X" (stop / traceback origin), e.g. "DU" means the cell is
reachable at equal cost from the diagonal and from above.
"""

from __future__ import annotations

from dataclasses import dataclass

GAP_CHAR = "-"

DIAG, UP, LEFT, STOP = "D", "U", "L", "X"
ARROWS = {DIAG: "\u2196", UP: "\u2191", LEFT: "\u2190"}
PRIORITY = (DIAG, UP, LEFT)

MODES = ("global", "local")

MODE_LABELS = {
    "global": "Global (Needleman-Wunsch)",
    "local": "Local (Smith-Waterman)",
}


@dataclass
class AlignmentResult:
    """Everything the UI needs to display one alignment."""

    mode: str
    score: int
    seq_a: str
    seq_b: str
    aligned_a: str
    aligned_b: str
    match_line: str
    matrix: list          # list[list[int]]  (m+1) x (n+1)
    pointers: list        # list[list[str]]  same shape, e.g. "DU"
    path: list            # cells on the backtrace, origin -> start
    trace: list           # cells on the backtrace, start -> origin
    start: tuple          # (i, j) where the traceback begins
    stop: tuple           # (i, j) where the traceback ends
    steps: list           # traceback moves, start -> origin
    stats: dict
    params: dict

    @property
    def rows(self) -> int:
        return len(self.matrix)

    @property
    def cols(self) -> int:
        return len(self.matrix[0]) if self.matrix else 0


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------
def _prepare(sequence, name: str) -> str:
    """Normalise an input sequence and reject pre-aligned input."""
    text = "" if sequence is None else str(sequence)
    text = "".join(text.split()).upper()
    if GAP_CHAR in text:
        raise ValueError(
            f"{name} contains gap characters ('-'). "
            "Please supply unaligned residues only."
        )
    return text


def _as_int(value, name: str) -> int:
    try:
        return int(value)
    except (TypeError, ValueError):
        raise ValueError(f"{name} must be an integer, got {value!r}.") from None


# --------------------------------------------------------------------------
# main entry point
# --------------------------------------------------------------------------
def align(
    seq_a,
    seq_b,
    match_score: int = 1,
    mismatch_score: int = -1,
    gap_score: int = -2,
    mode: str = "global",
) -> AlignmentResult:
    """Align two sequences and return the score, the matrix and the path.

    Parameters
    ----------
    seq_a, seq_b : str
        Unaligned sequences (whitespace is ignored, case is folded).
    match_score, mismatch_score, gap_score : int
        Linear (per-position) scoring scheme.
    mode : {"global", "local"}
    """
    if mode not in MODES:
        raise ValueError(f"Unknown mode {mode!r}; expected one of {MODES}.")

    a = _prepare(seq_a, "Sequence 1")
    b = _prepare(seq_b, "Sequence 2")
    if not a and not b:
        raise ValueError("Please provide at least one non-empty sequence.")

    match_score = _as_int(match_score, "Match score")
    mismatch_score = _as_int(mismatch_score, "Mismatch score")
    gap_score = _as_int(gap_score, "Gap score")

    m, n = len(a), len(b)

    matrix = [[0] * (n + 1) for _ in range(m + 1)]
    pointers = [[STOP] * (n + 1) for _ in range(m + 1)]

    # ---- boundary conditions -------------------------------------------
    if mode != "local":
        for i in range(1, m + 1):
            matrix[i][0] = i * gap_score
            pointers[i][0] = UP
        for j in range(1, n + 1):
            matrix[0][j] = j * gap_score
            pointers[0][j] = LEFT
    # local: row/column 0 stay 0 and every cell keeps its STOP marker.

    # ---- recurrence ----------------------------------------------------
    for i in range(1, m + 1):
        ai = a[i - 1]
        row, prev_row = matrix[i], matrix[i - 1]
        ptr_row = pointers[i]
        for j in range(1, n + 1):
            diagonal = prev_row[j - 1] + (
                match_score if ai == b[j - 1] else mismatch_score
            )
            up = prev_row[j] + gap_score
            left = row[j - 1] + gap_score

            best = max(diagonal, up, left)

            if mode == "local":
                if best <= 0:             # never go negative
                    row[j] = 0
                    ptr_row[j] = STOP
                    continue

            row[j] = best
            dirs = []
            if diagonal == best:
                dirs.append(DIAG)
            if up == best:
                dirs.append(UP)
            if left == best:
                dirs.append(LEFT)
            ptr_row[j] = "".join(dirs)

    # ---- where does the traceback start? -------------------------------
    if mode == "local":
        score, start = 0, (0, 0)
        for i in range(1, m + 1):
            row = matrix[i]
            for j in range(1, n + 1):
                if row[j] > score:
                    score, start = row[j], (i, j)
    else:
        score, start = matrix[m][n], (m, n)

    params = {
        "mode": mode,
        "match": match_score,
        "mismatch": mismatch_score,
        "gap": gap_score,
    }

    # ---- traceback -----------------------------------------------------
    trace = [start]
    steps = []
    i, j = start
    while True:
        p = pointers[i][j]
        if p == STOP:
            break
        step = next((d for d in PRIORITY if d in p), None)
        if step is None:
            break
        from_i, from_j = i, j
        if step == DIAG:
            i, j = i - 1, j - 1
            residues = (a[i], b[j])
            label = "diagonal (align residues)"
        elif step == UP:
            i = i - 1
            residues = (a[i], GAP_CHAR)
            label = "up (gap in sequence 2)"
        else:
            j = j - 1
            residues = (GAP_CHAR, b[j])
            label = "left (gap in sequence 1)"
        steps.append(
            {
                "from": (from_i, from_j),
                "to": (i, j),
                "dir": step,
                "residues": residues,
                "score": matrix[from_i][from_j],
                "label": label,
            }
        )
        trace.append((i, j))

    path = list(reversed(trace))

    # ---- build the aligned strings -------------------------------------
    # Global: the traceback runs from (m, n) to (0, 0), so the path already
    # contains every residue of both sequences. Local: everything outside the
    # local alignment is discarded, so the path is the whole output.
    body_a, body_b = [], []
    for step in reversed(steps):
        body_a.append(step["residues"][0])
        body_b.append(step["residues"][1])

    aligned_a = "".join(body_a)
    aligned_b = "".join(body_b)

    if len(aligned_a) != len(aligned_b):  # defensive; should never trigger
        raise RuntimeError("Internal error: alignment lengths differ.")

    match_line = "".join(
        " " if (x == GAP_CHAR or y == GAP_CHAR) else ("|" if x == y else "x")
        for x, y in zip(aligned_a, aligned_b)
    )

    identities = sum(
        1
        for x, y in zip(aligned_a, aligned_b)
        if x != GAP_CHAR and y != GAP_CHAR and x == y
    )
    mismatches = sum(
        1
        for x, y in zip(aligned_a, aligned_b)
        if x != GAP_CHAR and y != GAP_CHAR and x != y
    )
    columns = len(aligned_a)

    stats = {
        "columns": columns,
        "identities": identities,
        "mismatches": mismatches,
        "gaps_a": aligned_a.count(GAP_CHAR),
        "gaps_b": aligned_b.count(GAP_CHAR),
        "identity_pct": (identities / columns * 100.0) if columns else 0.0,
        "query_coverage_pct": (
            sum(1 for ch in aligned_a if ch != GAP_CHAR) / m * 100.0 if m else 0.0
        ),
        "target_coverage_pct": (
            sum(1 for ch in aligned_b if ch != GAP_CHAR) / n * 100.0 if n else 0.0
        ),
    }

    return AlignmentResult(
        mode=mode,
        score=int(score),
        seq_a=a,
        seq_b=b,
        aligned_a=aligned_a,
        aligned_b=aligned_b,
        match_line=match_line,
        matrix=matrix,
        pointers=pointers,
        path=path,
        trace=trace,
        start=start,
        stop=trace[-1],
        steps=steps,
        stats=stats,
        params=params,
    )


def format_alignment(result: AlignmentResult, width: int = 60,
                     name_a: str = "Seq1", name_b: str = "Seq2") -> str:
    """Render the aligned sequences as numbered, fixed-width blocks."""
    a, b, mid = result.aligned_a, result.aligned_b, result.match_line
    total = len(a)
    if total == 0:
        return "(empty alignment - no positive-scoring local alignment was found)"

    blocks = []
    for start in range(0, total, width):
        end = min(start + width, total)
        label = f"{name_a:>5} {start + 1:>5}  "
        label_b = f"{name_b:>5} {start + 1:>5}  "
        blocks.append(
            f"{label}{a[start:end]} {end}\n"
            f"{'':>5} {'':>5}  {mid[start:end]}\n"
            f"{label_b}{b[start:end]} {end}"
        )
    return "\n\n".join(blocks)
