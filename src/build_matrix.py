from pathlib import Path
import pandas as pd


def get_group_from_sample_name(sample_name: str) -> str:
    if sample_name.endswith("R"):
        return "resistant"
    if sample_name.endswith("S"):
        return "sensitive"
    return "unknown"


def build_expression_matrices(input_dir: Path, output_dir: Path, tx2gene_path: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)

    files = sorted(input_dir.glob("*.tsv.gz"))

    if not files:
        raise FileNotFoundError(f"No se encontraron archivos .tsv.gz en {input_dir}")

    if not tx2gene_path.exists():
        raise FileNotFoundError(f"No se encontró el archivo tx2gene: {tx2gene_path}")

    tx2gene = pd.read_csv(tx2gene_path)

    required_tx2gene = {"transcript_id", "gene_id", "gene_name"}
    if not required_tx2gene.issubset(tx2gene.columns):
        raise ValueError(f"tx2gene.csv debe tener columnas: {required_tx2gene}")

    tpm_matrix = None
    counts_matrix = None
    metadata_rows = []

    for file_path in files:
        sample_name = file_path.name.replace("_abundance.tsv.gz", "")

        df = pd.read_csv(file_path, sep="\t", compression="gzip")

        required_columns = {"target_id", "tpm", "est_counts"}
        if not required_columns.issubset(df.columns):
            raise ValueError(
                f"El archivo {file_path.name} no tiene las columnas esperadas: {required_columns}"
            )

        # quitar versión del ENST
        df["transcript_id"] = df["target_id"].str.split(".").str[0]

        # unir con transcript -> gene
        df = df.merge(tx2gene, on="transcript_id", how="inner")

        # agrupar por gen
        gene_df = (
            df.groupby(["gene_id", "gene_name"], as_index=False)[["tpm", "est_counts"]]
            .sum()
        )

        sample_tpm = gene_df[["gene_id", "tpm"]].rename(columns={"tpm": sample_name})
        sample_counts = gene_df[["gene_id", "est_counts"]].rename(columns={"est_counts": sample_name})

        if tpm_matrix is None:
            tpm_matrix = sample_tpm
        else:
            tpm_matrix = tpm_matrix.merge(sample_tpm, on="gene_id", how="outer")

        if counts_matrix is None:
            counts_matrix = sample_counts
        else:
            counts_matrix = counts_matrix.merge(sample_counts, on="gene_id", how="outer")

        metadata_rows.append(
            {
                "sample": sample_name,
                "group": get_group_from_sample_name(sample_name),
                "file_name": file_path.name,
            }
        )

    metadata_df = pd.DataFrame(metadata_rows)

    tpm_matrix = tpm_matrix.fillna(0)
    counts_matrix = counts_matrix.fillna(0)

    tpm_matrix.to_csv(output_dir / "tpm_matrix.csv", index=False)
    counts_matrix.to_csv(output_dir / "counts_matrix.csv", index=False)
    metadata_df.to_csv(output_dir / "metadata.csv", index=False)

    print("Archivos generados:")
    print(output_dir / "tpm_matrix.csv")
    print(output_dir / "counts_matrix.csv")
    print(output_dir / "metadata.csv")
    print(f"Genes en TPM matrix: {len(tpm_matrix)}")
    print(f"Genes en counts matrix: {len(counts_matrix)}")


if __name__ == "__main__":
    project_root = Path(__file__).resolve().parents[1]

    input_dir = project_root / "data" / "extracted"
    output_dir = project_root / "data" / "processed"
    tx2gene_path = project_root / "data" / "raw" / "tx2gene.csv"

    build_expression_matrices(input_dir, output_dir, tx2gene_path)