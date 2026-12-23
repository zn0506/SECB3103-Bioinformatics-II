"""Unit tests for Lab 3 sequence matching core functions."""

import random
import sys
from pathlib import Path
from unittest.mock import Mock, patch

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

import matching_core as mc  # noqa: E402


def test_revcomp_pdf_check():
    assert mc.revcomp("CTGTCGA") == "TCGACAG"
    assert mc.revcomp("acgtN") == "Nacgt"


def test_gc_content():
    assert mc.gc_content("GCGC") == 100.0
    assert mc.gc_content("ATAT") == 0.0
    assert mc.gc_content("ACGT") == 50.0
    assert mc.gc_content("") == 0.0


@pytest.mark.parametrize("algo", [mc.naive, mc.boyer_moore])
def test_pdf_example_match(algo):
    assert algo("GCGTA", "GTCTAAGCTAGGCGTA") == [11]


@pytest.mark.parametrize("algo", [mc.naive, mc.boyer_moore])
def test_overlapping_and_edge_cases(algo):
    assert algo("AA", "AAAA") == [0, 1, 2]
    assert algo("ABA", "ABABA") == [0, 2]
    assert algo("ABAB", "ABABAB") == [0, 2]
    assert algo("", "ACGT") == []
    assert algo("ACGTACGT", "ACGT") == []
    assert algo("TTTT", "ACGTACGT") == []


def test_naive_and_boyer_moore_agree_randomly():
    rng = random.Random(42)
    bases = "ACGT"
    for _ in range(30):
        text = "".join(rng.choice(bases) for _ in range(250))
        pattern = "".join(rng.choice(bases) for _ in range(rng.randint(2, 8)))
        assert mc.boyer_moore(pattern, text) == mc.naive(pattern, text)


def test_parse_fastq_and_run_matching():
    fastq_text = (
        "@sim00001 lambda_sample\n"
        "GCGTA\n"
        "+\n"
        "IIIII\n"
        "@sim00002 lambda_sample\n"
        "GTCGA\n"
        "+\n"
        "IIIII\n"
        "@sim00003 lambda_sample\n"
        "CCCCC\n"
        "+\n"
        "IIIII\n"
    )
    reads = mc.parse_fastq(fastq_text)
    assert [r.name for r in reads] == ["sim00001", "sim00002", "sim00003"]
    assert len(mc.parse_fastq(fastq_text, max_reads=2)) == 2

    # Genome contains GCGTA at offset 11 and revcomp(GTCGA)=TCGAC at offset 0
    genome = "TCGACAAAAAA" + "GCGTA"
    res_naive, _ = mc.run_matching(reads, genome, "Naive")
    res_bm, _ = mc.run_matching(reads, genome, "Boyer-Moore")

    assert res_naive == res_bm
    assert res_bm[0].strand == "forward"
    assert res_bm[0].forward_offsets == [11]
    assert res_bm[1].strand == "reverse"
    assert res_bm[1].reverse_offsets == [0]
    assert res_bm[2].strand == "none"
    assert not res_bm[2].matched


def test_fetch_genome_validation_and_mocked_response():
    with pytest.raises(ValueError):
        mc.fetch_genome("   ")

    mock_resp = Mock()
    mock_resp.status_code = 200
    mock_resp.text = ">NC_001416.1 Enterobacteria phage lambda\nACGT\nTGCA\n"
    with patch("matching_core.requests.get", return_value=mock_resp):
        desc, seq = mc.fetch_genome("NC_001416.1")
    assert desc == "NC_001416.1 Enterobacteria phage lambda"
    assert seq == "ACGTTGCA"

    bad_resp = Mock()
    bad_resp.status_code = 200
    bad_resp.text = "Error: accession not found"
    with patch("matching_core.requests.get", return_value=bad_resp):
        with pytest.raises(ValueError):
            mc.fetch_genome("BAD_ACC")
