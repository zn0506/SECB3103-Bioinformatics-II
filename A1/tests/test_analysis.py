import math
import pandas as pd
from A1.conservation.analysis import pairwise_align, build_msa, sp_score, column_entropy, conservation_score
from A1.conservation.network import generate_network, get_centralities


def test_lecture_sp():
    assert sp_score(['GA-TT', 'GACTT', 'GA-TA']) == 14


def test_lecture_entropy():
    assert column_entropy(['K', 'K', 'V', 'E']) == 1.5


def test_pairwise_preserves_sequences():
    a, b = pairwise_align('GATTACA', 'GATACA')
    assert a.replace('-', '') == 'GATTACA'
    assert b.replace('-', '') == 'GATACA'
    assert len(a) == len(b)


def test_msa_merges_insertions_and_preserves_input():
    seqs = {'a': 'ABCDE', 'b': 'ABXCDE', 'c': 'ABYCDE', 'd': 'ABCD'}
    msa = build_msa(seqs)
    assert len({len(v) for v in msa.values()}) == 1
    assert all(msa[k].replace('-', '') == v for k, v in seqs.items())


def test_conservation_perfect_alignment():
    assert math.isclose(conservation_score(['AA', 'AA']), math.log2(20))


def test_graph_includes_isolates_and_five_measures():
    frame = pd.DataFrame([{'preferredName_A': 'A', 'preferredName_B': 'B', 'score': .9}])
    graph = generate_network(frame, proteins=['A', 'B', 'C'])
    central = get_centralities(graph)
    assert graph.number_of_nodes() == 3
    assert graph.number_of_edges() == 1
    assert {'degree', 'betweenness', 'closeness', 'eigenvector', 'pagerank'} <= set(central.columns)
