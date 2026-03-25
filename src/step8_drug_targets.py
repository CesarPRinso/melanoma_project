from pathlib import Path
import requests
import pandas as pd


PROJECT_ROOT = Path(__file__).resolve().parents[1]

CORE_NODES_PATH = PROJECT_ROOT / "data" / "processed" / "step6_core_network_nodes.csv"
TX2GENE_PATH = PROJECT_ROOT / "data" / "raw" / "tx2gene.csv"

OUTPUT_INTERACTIONS_PATH = PROJECT_ROOT / "data" / "processed" / "step8_drug_gene_interactions.csv"
OUTPUT_SUMMARY_PATH = PROJECT_ROOT / "data" / "processed" / "step8_druggable_genes_summary.csv"

DGIDB_GRAPHQL_URL = "https://dgidb.org/api/graphql"


QUERY = """
query Genes($names: [String!]!) {
  genes(names: $names) {
    nodes {
      name
      interactions {
        drug {
          name
          conceptId
        }
        interactionScore
        sources {
          sourceDbName
        }
      }
    }
  }
}
"""


def load_core_genes() -> list[str]:
    df = pd.read_csv(CORE_NODES_PATH)

    if "gene_id" not in df.columns:
        raise ValueError("step6_core_network_nodes.csv debe contener la columna 'gene_id'")

    return df["gene_id"].dropna().astype(str).unique().tolist()


def load_gene_symbol_mapping() -> dict[str, str]:
    df = pd.read_csv(TX2GENE_PATH)

    required = {"gene_id", "gene_name"}
    if not required.issubset(df.columns):
        raise ValueError("tx2gene.csv debe contener 'gene_id' y 'gene_name'")

    mapping_df = df[["gene_id", "gene_name"]].dropna().drop_duplicates(subset=["gene_id"]).copy()
    mapping_df["gene_id"] = mapping_df["gene_id"].astype(str)
    mapping_df["gene_name"] = mapping_df["gene_name"].astype(str)

    return dict(zip(mapping_df["gene_id"], mapping_df["gene_name"]))


def convert_genes_to_symbols(core_genes: list[str], gene_map: dict[str, str]) -> list[str]:
    symbols = []

    for gene_id in core_genes:
        symbol = gene_map.get(gene_id)
        if symbol:
            symbols.append(symbol.upper())

    symbols = sorted(set(symbols))

    if not symbols:
        raise ValueError("No se pudieron convertir ENSG a símbolos de gen")

    return symbols


def query_dgidb(gene_symbols: list[str]) -> dict:
    response = requests.post(
        DGIDB_GRAPHQL_URL,
        json={
            "query": QUERY,
            "variables": {"names": gene_symbols},
        },
        timeout=120,
    )
    response.raise_for_status()

    payload = response.json()

    if "errors" in payload:
        raise RuntimeError(f"DGIdb devolvió errores: {payload['errors']}")

    return payload.get("data", {})


def parse_dgidb_results(data: dict) -> pd.DataFrame:
    rows = []

    genes_block = data.get("genes", {})
    nodes = genes_block.get("nodes", [])

    for gene_node in nodes:
        gene_name = gene_node.get("name")
        interactions = gene_node.get("interactions", [])

        for interaction in interactions:
            drug = interaction.get("drug") or {}
            sources = interaction.get("sources") or []

            source_names = sorted(
                {
                    s.get("sourceDbName")
                    for s in sources
                    if s.get("sourceDbName")
                }
            )

            rows.append(
                {
                    "gene_symbol": gene_name,
                    "drug_name": drug.get("name"),
                    "drug_concept_id": drug.get("conceptId"),
                    "interaction_score": interaction.get("interactionScore"),
                    "sources": "; ".join(source_names),
                }
            )

    return pd.DataFrame(rows)


def build_summary(interactions_df: pd.DataFrame) -> pd.DataFrame:
    if interactions_df.empty:
        return pd.DataFrame(columns=["gene_symbol", "n_drugs", "top_drugs"])

    summary_rows = []

    for gene_symbol, group_df in interactions_df.groupby("gene_symbol"):
        unique_drugs = sorted(set(group_df["drug_name"].dropna().astype(str)))

        summary_rows.append(
            {
                "gene_symbol": gene_symbol,
                "n_drugs": len(unique_drugs),
                "top_drugs": "; ".join(unique_drugs[:10]),
            }
        )

    return pd.DataFrame(summary_rows).sort_values(
        ["n_drugs", "gene_symbol"],
        ascending=[False, True]
    )


def main() -> None:
    print("Loading core network genes...")
    core_genes = load_core_genes()

    print("Loading ENSG -> gene symbol mapping...")
    gene_map = load_gene_symbol_mapping()

    print("Converting ENSG to gene symbols...")
    gene_symbols = convert_genes_to_symbols(core_genes, gene_map)
    print(f"Gene symbols to query: {len(gene_symbols)}")

    print("Querying DGIdb...")
    data = query_dgidb(gene_symbols)

    print("Parsing DGIdb results...")
    interactions_df = parse_dgidb_results(data)
    summary_df = build_summary(interactions_df)

    OUTPUT_INTERACTIONS_PATH.parent.mkdir(parents=True, exist_ok=True)
    interactions_df.to_csv(OUTPUT_INTERACTIONS_PATH, index=False)
    summary_df.to_csv(OUTPUT_SUMMARY_PATH, index=False)

    print(f"Saved drug-gene interactions to: {OUTPUT_INTERACTIONS_PATH}")
    print(f"Saved druggable genes summary to: {OUTPUT_SUMMARY_PATH}")

    if not summary_df.empty:
        print("\nTop druggable genes:")
        print(summary_df.head(10).to_string(index=False))
    else:
        print("\nNo se encontraron interacciones drug-gene.")


if __name__ == "__main__":
    main()