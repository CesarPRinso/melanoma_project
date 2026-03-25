from pathlib import Path
import pandas as pd
import gseapy as gp


PROJECT_ROOT = Path(__file__).resolve().parents[1]

CORE_NODES_PATH = PROJECT_ROOT / "data" / "processed" / "step6_core_network_nodes.csv"
TX2GENE_PATH = PROJECT_ROOT / "data" / "raw" / "tx2gene.csv"

OUTPUT_DIR = PROJECT_ROOT / "data" / "processed" / "step7_enrichment"

GENESET_LIBRARIES = [
    "GO_Biological_Process_2023",
    "KEGG_2021_Human",
    "Reactome_2022",
]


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
        raise ValueError("No se pudieron convertir los genes ENSG a símbolos")

    return symbols


def run_enrichment(gene_symbols: list[str]) -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    for library in GENESET_LIBRARIES:
        print(f"Running enrichment for: {library}")

        enr = gp.enrichr(
            gene_list=gene_symbols,
            gene_sets=library,
            organism="human",
            outdir=None,
            cutoff=0.5,
        )

        results_df = enr.results.copy()
        output_file = OUTPUT_DIR / f"{library}.csv"
        results_df.to_csv(output_file, index=False)

        print(f"Saved enrichment results to: {output_file}")


def main() -> None:
    print("Loading core network genes...")
    core_genes = load_core_genes()
    print(f"Core ENSG genes: {len(core_genes)}")

    print("Loading ENSG -> gene symbol mapping...")
    gene_map = load_gene_symbol_mapping()

    print("Converting ENSG IDs to gene symbols...")
    gene_symbols = convert_genes_to_symbols(core_genes, gene_map)
    print(f"Mapped gene symbols: {len(gene_symbols)}")

    print("Running enrichment analysis...")
    run_enrichment(gene_symbols)

    symbols_path = OUTPUT_DIR / "step7_core_gene_symbols.csv"
    pd.DataFrame({"gene_symbol": gene_symbols}).to_csv(symbols_path, index=False)
    print(f"Saved core gene symbols to: {symbols_path}")


if __name__ == "__main__":
    main()