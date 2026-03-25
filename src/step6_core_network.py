from pathlib import Path
import pandas as pd
import networkx as nx


PROJECT_ROOT = Path(__file__).resolve().parents[1]

SCORED_NODES_PATH = PROJECT_ROOT / "data" / "processed" / "step4_scored_nodes.csv"
PRUNED_EDGES_PATH = PROJECT_ROOT / "data" / "processed" / "step2_pruned_edges.csv"

OUTPUT_CORE_NODES_PATH = PROJECT_ROOT / "data" / "processed" / "step6_core_network_nodes.csv"
OUTPUT_CORE_EDGES_PATH = PROJECT_ROOT / "data" / "processed" / "step6_core_network_edges.csv"
OUTPUT_CORE_GRAPHML_PATH = PROJECT_ROOT / "data" / "processed" / "step6_core_network.graphml"

INITIAL_TOP_N = 100
MIN_CORE_NODES = 50
STEP_SIZE = 25


def load_inputs() -> tuple[pd.DataFrame, pd.DataFrame]:
    scored_df = pd.read_csv(SCORED_NODES_PATH)
    edges_df = pd.read_csv(PRUNED_EDGES_PATH)

    required_scored = {"gene_id", "score"}
    required_edges = {"gene1", "gene2", "combined_score"}

    if not required_scored.issubset(scored_df.columns):
        raise ValueError(f"step4_scored_nodes.csv debe contener {required_scored}")

    if not required_edges.issubset(edges_df.columns):
        raise ValueError(f"step2_pruned_edges.csv debe contener {required_edges}")

    return scored_df, edges_df


def build_full_graph(edges_df: pd.DataFrame) -> nx.Graph:
    G = nx.Graph()
    for _, row in edges_df.iterrows():
        G.add_edge(row["gene1"], row["gene2"], weight=row["combined_score"])
    return G


def induce_core_subgraph(
    full_graph: nx.Graph,
    ranked_genes: list[str],
    initial_top_n: int = INITIAL_TOP_N,
    min_core_nodes: int = MIN_CORE_NODES,
    step_size: int = STEP_SIZE,
) -> tuple[nx.Graph, int]:
    top_n = initial_top_n

    while top_n <= len(ranked_genes):
        selected = ranked_genes[:top_n]
        subgraph = full_graph.subgraph(selected).copy()

        isolates = list(nx.isolates(subgraph))
        subgraph.remove_nodes_from(isolates)

        if subgraph.number_of_nodes() >= min_core_nodes:
            return subgraph, top_n

        top_n += step_size

    selected = ranked_genes
    subgraph = full_graph.subgraph(selected).copy()
    isolates = list(nx.isolates(subgraph))
    subgraph.remove_nodes_from(isolates)
    return subgraph, len(ranked_genes)


def export_core_network(core_graph: nx.Graph) -> tuple[pd.DataFrame, pd.DataFrame]:
    nodes_df = pd.DataFrame({"gene_id": sorted(core_graph.nodes())})

    edges = []
    for u, v, data in core_graph.edges(data=True):
        edges.append(
            {
                "gene1": u,
                "gene2": v,
                "combined_score": data.get("weight"),
            }
        )

    edges_df = pd.DataFrame(edges)
    return nodes_df, edges_df


def main() -> None:
    print("Loading scored nodes and pruned network...")
    scored_df, edges_df = load_inputs()

    print("Building full Step 2 graph...")
    full_graph = build_full_graph(edges_df)
    print(f"Full graph nodes: {full_graph.number_of_nodes()}")
    print(f"Full graph edges: {full_graph.number_of_edges()}")

    ranked_genes = scored_df.sort_values("score", ascending=False)["gene_id"].astype(str).tolist()

    print(f"Selecting top {INITIAL_TOP_N} nodes and inducing subgraph...")
    core_graph, used_top_n = induce_core_subgraph(
        full_graph=full_graph,
        ranked_genes=ranked_genes,
        initial_top_n=INITIAL_TOP_N,
        min_core_nodes=MIN_CORE_NODES,
        step_size=STEP_SIZE,
    )

    print(f"Top N actually used: {used_top_n}")
    print(f"Core network nodes: {core_graph.number_of_nodes()}")
    print(f"Core network edges: {core_graph.number_of_edges()}")

    nodes_df, core_edges_df = export_core_network(core_graph)

    OUTPUT_CORE_NODES_PATH.parent.mkdir(parents=True, exist_ok=True)
    nodes_df.to_csv(OUTPUT_CORE_NODES_PATH, index=False)
    core_edges_df.to_csv(OUTPUT_CORE_EDGES_PATH, index=False)
    nx.write_graphml(core_graph, OUTPUT_CORE_GRAPHML_PATH)

    print(f"Saved core nodes to: {OUTPUT_CORE_NODES_PATH}")
    print(f"Saved core edges to: {OUTPUT_CORE_EDGES_PATH}")
    print(f"Saved core graph to: {OUTPUT_CORE_GRAPHML_PATH}")


if __name__ == "__main__":
    main()