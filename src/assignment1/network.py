"""Task 3: build the PPI graph and compute the five centralities (NetworkX)."""
import networkx as nx
import pandas as pd

from src.assignment1.config import CENTRALITIES


def generate_network(dataframe, nodes=None):
    """Undirected, weighted graph from a STRING interaction DataFrame."""
    G = nx.Graph()
    if nodes is not None:
        G.add_nodes_from(nodes)
    for row in dataframe.itertuples(index=False):
        a, b = row.preferredName_A, row.preferredName_B
        if a != b:
            G.add_edge(a, b, weight=float(row.score))
    return G


def get_centralities(network_graph):
    """DataFrame (index = protein) with the five centrality measures."""
    G = network_graph
    try:
        eig = nx.eigenvector_centrality(G, max_iter=2000)
    except nx.PowerIterationFailureConvergence:
        eig = nx.eigenvector_centrality_numpy(G)
    data = {
        "Degree": nx.degree_centrality(G),
        "Betweenness": nx.betweenness_centrality(G),
        "Closeness": nx.closeness_centrality(G),
        "Eigenvector": eig,
        "PageRank": nx.pagerank(G),
    }
    df = pd.DataFrame(data)[CENTRALITIES]
    df.index.name = "Protein"
    return df
