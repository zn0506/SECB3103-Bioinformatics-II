"""PPI graph and five measures required in Appendix B."""
import networkx as nx
import pandas as pd


def generate_network(dataframe: pd.DataFrame, proteins=None) -> nx.Graph:
    graph = nx.Graph()
    if proteins is not None:
        graph.add_nodes_from(proteins)  # include proteins with no retained interactions
    for row in dataframe.itertuples(index=False):
        a, b = row.preferredName_A, row.preferredName_B
        score = float(row.score)
        if a != b and score >= .7:
            graph.add_edge(a, b, weight=score)
    return graph


def get_centralities(network_graph: nx.Graph) -> pd.DataFrame:
    graph = network_graph
    if not graph.nodes:
        return pd.DataFrame(columns=['protein', 'degree', 'betweenness', 'closeness', 'eigenvector', 'pagerank'])
    measures = {
        'degree': nx.degree_centrality(graph),
        'betweenness': nx.betweenness_centrality(graph),
        'closeness': nx.closeness_centrality(graph),
        'eigenvector': nx.eigenvector_centrality(graph, max_iter=5000),
        'pagerank': nx.pagerank(graph),
    }
    return pd.DataFrame([{'protein': n, **{k: v[n] for k, v in measures.items()}}
                         for n in graph.nodes]).sort_values('protein').reset_index(drop=True)
