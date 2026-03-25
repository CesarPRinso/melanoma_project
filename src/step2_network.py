from pathlib import Path
import pandas as pd
import networkx as nx

PROJECT_ROOT = Path(__file__).resolve().parents[1]

FILTERED_GENES_PATH = PROJECT_ROOT / "data" / "processed" / "filtered_tpm_matrix.csv"
STRING_PATH = PROJECT_ROOT / "data" / "raw" / "9606.protein.links.v12.0.txt.gz"
PROTEIN_TO_GENE_PATH = PROJECT_ROOT / "data" / "raw" / "protein_to_gene.csv"

OUTPUT_EDGES_PATH = PROJECT_ROOT / "data" / "processed" / "step2_pruned_edges.csv"
OUTPUT_METRICS_PATH = PROJECT_ROOT / "data" / "processed" / "step2_node_metrics.csv"
OUTPUT_GRAPH_PATH = PROJECT_ROOT / "data" / "processed" / "step2_graph.graphml"

MIN_STRING_SCORE = 700
BETWEENNESS_K = 1000
BETWEENNESS_SEED = 42


def load_filtered_genes() -> set[str]:
    df = pd.read_csv(FILTERED_GENES_PATH)

    if "gene_id" not in df.columns:
        raise ValueError("filtered_tpm_matrix.csv debe contener la columna 'gene_id'")

    genes = set(df["gene_id"].dropna().astype(str))

    if not genes:
        raise ValueError("No se encontraron genes válidos en filtered_tpm_matrix.csv")

    return genes


def load_string_network() -> pd.DataFrame:
    df = pd.read_csv(STRING_PATH, sep=r"\s+", compression="gzip")

    required_cols = {"protein1", "protein2", "combined_score"}
    missing = required_cols - set(df.columns)
    if missing:
        raise ValueError(f"Faltan columnas en STRING: {missing}")

    df["protein1"] = df["protein1"].astype(str).str.replace("9606.", "", regex=False)
    df["protein2"] = df["protein2"].astype(str).str.replace("9606.", "", regex=False)
    df["combined_score"] = pd.to_numeric(df["combined_score"], errors="coerce")

    df = df.dropna(subset=["protein1", "protein2", "combined_score"]).copy()

    return df


def load_protein_to_gene_mapping() -> dict[str, str]:
    df = pd.read_csv(PROTEIN_TO_GENE_PATH)

    required_cols = {"protein_id", "gene_id"}
    missing = required_cols - set(df.columns)
    if missing:
        raise ValueError(f"Faltan columnas en protein_to_gene.csv: {missing}")

    df = df.dropna(subset=["protein_id", "gene_id"]).copy()
    df["protein_id"] = df["protein_id"].astype(str)
    df["gene_id"] = df["gene_id"].astype(str)

    df = df.drop_duplicates(subset=["protein_id"])

    mapping = dict(zip(df["protein_id"], df["gene_id"]))

    if not mapping:
        raise ValueError("El mapping protein_to_gene.csv está vacío")

    return mapping


def map_and_filter_edges(
    string_df: pd.DataFrame,
    mapping: dict[str, str],
    valid_genes: set[str],
    min_score: int = MIN_STRING_SCORE,
) -> pd.DataFrame:
    df = string_df.copy()

    print(f"Applying STRING score filter >= {min_score}...")
    df = df[df["combined_score"] >= min_score].copy()

    print("Mapping proteins to genes...")
    df["gene1"] = df["protein1"].map(mapping)
    df["gene2"] = df["protein2"].map(mapping)

    print("Removing rows without gene mapping...")
    df = df.dropna(subset=["gene1", "gene2"]).copy()

    print("Removing self-loops...")
    df = df[df["gene1"] != df["gene2"]].copy()

    print("Keeping only genes that survived Step 1...")
    df = df[
        df["gene1"].isin(valid_genes) &
        df["gene2"].isin(valid_genes)
    ].copy()

    print("Normalizing undirected edges and removing duplicates...")
    df["g_min"] = df[["gene1", "gene2"]].min(axis=1)
    df["g_max"] = df[["gene1", "gene2"]].max(axis=1)

    df = (
        df.sort_values("combined_score", ascending=False)
          .drop_duplicates(subset=["g_min", "g_max"])
          .copy()
    )

    df = df.rename(columns={"g_min": "gene1_final", "g_max": "gene2_final"})

    result = df[["gene1_final", "gene2_final", "combined_score"]].rename(
        columns={"gene1_final": "gene1", "gene2_final": "gene2"}
    )

    if result.empty:
        raise ValueError(
            "La red podada quedó vacía. Revisa el mapping o reduce el filtro min_score."
        )

    return result


def build_graph(edges_df: pd.DataFrame) -> nx.Graph:
    G = nx.Graph()

    for _, row in edges_df.iterrows():
        G.add_edge(
            row["gene1"],
            row["gene2"],
            weight=row["combined_score"]
        )

    return G


def compute_metrics(
    G: nx.Graph,
    betweenness_k: int = BETWEENNESS_K,
    betweenness_seed: int = BETWEENNESS_SEED,
) -> pd.DataFrame:
    print("Calculating degree...")
    degree_dict = dict(G.degree())

    print(f"Calculating betweenness centrality approximation with k={betweenness_k}...")
    bc_dict = nx.betweenness_centrality(
        G,
        k=betweenness_k,
        seed=betweenness_seed,
    )

    genes = sorted(G.nodes())

    metrics_df = pd.DataFrame({
        "gene_id": genes,
        "ND": [degree_dict[g] for g in genes],
        "BC": [bc_dict[g] for g in genes],
    })

    return metrics_df


def save_outputs(edges_df: pd.DataFrame, metrics_df: pd.DataFrame, G: nx.Graph) -> None:
    OUTPUT_EDGES_PATH.parent.mkdir(parents=True, exist_ok=True)

    print("Saving pruned edges CSV...")
    edges_df.to_csv(OUTPUT_EDGES_PATH, index=False)

    print("Saving node metrics CSV...")
    metrics_df.to_csv(OUTPUT_METRICS_PATH, index=False)

    print("Saving graph as GraphML...")
    nx.write_graphml(G, OUTPUT_GRAPH_PATH)

    print(f"Saved edges to: {OUTPUT_EDGES_PATH}")
    print(f"Saved metrics to: {OUTPUT_METRICS_PATH}")
    print(f"Saved graph to: {OUTPUT_GRAPH_PATH}")


def main() -> None:
    print("Loading filtered genes...")
    valid_genes = load_filtered_genes()
    print(f"Filtered genes: {len(valid_genes)}")

    print("Loading STRING network...")
    string_df = load_string_network()
    print(f"STRING rows: {len(string_df)}")

    print("Loading protein-to-gene mapping...")
    mapping = load_protein_to_gene_mapping()
    print(f"Mapped proteins: {len(mapping)}")

    print("Filtering STRING to keep only genes from Step 1...")
    edges_df = map_and_filter_edges(
        string_df=string_df,
        mapping=mapping,
        valid_genes=valid_genes,
        min_score=MIN_STRING_SCORE,
    )
    print(f"Pruned edges: {len(edges_df)}")

    print("Building graph...")
    G = build_graph(edges_df)
    print(f"Nodes: {G.number_of_nodes()}")
    print(f"Edges: {G.number_of_edges()}")

    print("Computing ND and BC...")
    metrics_df = compute_metrics(
        G,
        betweenness_k=BETWEENNESS_K,
        betweenness_seed=BETWEENNESS_SEED,
    )

    save_outputs(edges_df, metrics_df, G)

    print("\nSample node metrics:")
    print(metrics_df.head(10).to_string(index=False))


if __name__ == "__main__":
    main()