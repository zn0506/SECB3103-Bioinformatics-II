"""Verification harness for alignment_core.align().

Not part of the submitted application: it exists to prove the hand-written
DP is correct by comparing it against Biopython's PairwiseAligner (which is
*not* used in the app itself).

Run with the Lab 1 virtual environment:
    ../01/.venv/Scripts/python test_alignment.py
"""

import random
import sys

from Bio.Align import PairwiseAligner

import alignment_core as ac

random.seed(7)


def bpy(a, b, match, mismatch, gap, mode):
    """Biopython optimum score for the same problem."""
    aligner = PairwiseAligner()
    aligner.mode = "local" if mode == "local" else "global"
    aligner.match_score = match
    aligner.mismatch_score = mismatch
    aligner.open_gap_score = gap
    aligner.extend_gap_score = 0          # linear gap: gap_score per position
    aligner.internal_insertion_score = gap
    aligner.internal_deletion_score = gap
    aligner.end_insertion_score = gap
    aligner.end_deletion_score = gap
    return aligner.score(a, b)


def check_structure(r, label):
    assert len(r.aligned_a) == len(r.aligned_b) == len(r.match_line), label
    if r.mode == "local":
        # a local alignment is a contiguous block of each sequence
        assert r.aligned_a.replace("-", "") in r.seq_a, (label, "seq1 not a block")
        assert r.aligned_b.replace("-", "") in r.seq_b, (label, "seq2 not a block")
    else:
        assert r.aligned_a.replace("-", "") == r.seq_a, (label, "seq1 not rebuilt")
        assert r.aligned_b.replace("-", "") == r.seq_b, (label, "seq2 not rebuilt")
    assert r.path[0] == r.stop and r.path[-1] == r.start, (label, "bad path")
    for (i0, j0), (i1, j1) in zip(r.path, r.path[1:]):
        assert (i1 - i0, j1 - j0) in {(1, 0), (0, 1), (1, 1)}, (label, "illegal step")
    assert r.matrix[r.start[0]][r.start[1]] == r.score, (label, "score mismatch")


def column_score(r):
    """Score of the displayed alignment, counted column by column."""
    p = r.params
    total = 0
    for x, y in zip(r.aligned_a, r.aligned_b):
        if x == "-" or y == "-":
            total += p["gap"]
        elif x == y:
            total += p["match"]
        else:
            total += p["mismatch"]
    return total


def random_case(max_len=10):
    n1 = random.randint(1, max_len)
    n2 = random.randint(1, max_len)
    alphabet = random.choice(["ACGT", "ACGT", "HEAGW"])
    a = "".join(random.choice(alphabet) for _ in range(n1))
    b = "".join(random.choice(alphabet) for _ in range(n2))
    match = random.choice([1, 2, 3])
    mismatch = random.choice([-1, -2, -3, 0])
    gap = random.choice([-1, -2, -3, -4])
    return a, b, match, mismatch, gap


def run(n=250):
    failures = []
    stats = {"global": 0, "local": 0}
    for _ in range(n):
        a, b, ma, mi, ga = random_case()
        for mode in ("global", "local"):
            r = ac.align(a, b, ma, mi, ga, mode)
            want = bpy(a, b, ma, mi, ga, mode)
            check_structure(r, (mode, a, b))
            if r.score != want or column_score(r) != r.score:
                failures.append((mode, a, b, ma, mi, ga, r.score, want,
                                 column_score(r)))
            stats[mode] += 1
    return failures, stats


if __name__ == "__main__":
    failures, stats = run()
    print("comparisons:", stats)
    if failures:
        print(f"FAILURES: {len(failures)}")
        for f in failures[:10]:
            print("  ", f)
        sys.exit(1)
    print("all scores match Biopython PairwiseAligner; structures valid")

    # a couple of readable, deterministic examples
    examples = [
        ("global", "GATTACA", "GCATGCU", 1, -1, -1),
        ("local", "HEAGAWGHEE", "PAWHEAE", 1, -1, -2),
        ("global", "GAATTCAGTTA", "GGATCGA", 1, -1, -2),
    ]
    for mode, a, b, ma, mi, ga in examples:
        r = ac.align(a, b, ma, mi, ga, mode)
        print(f"\n{mode}: score={r.score}  biopython="
              f"{bpy(a, b, ma, mi, ga, mode)}")
        print(ac.format_alignment(r, width=70))
