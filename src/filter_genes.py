from pathlib import Path
import pandas as pd


def filter_genes_by_tpm(
    tpm_matrix_path: Path,
    output_path: Path,
    min_tpm: float = 1.0,
    min_samples: int = 3,
) -> None:
    df = pd.read_csv(tpm_matrix_path)

    if "gene_id" not in df.columns:
        raise ValueError("La matriz TPM debe tener la columna 'gene_id'.")

    expression_columns = [col for col in df.columns if col != "gene_id"]

    mask = (df[expression_columns] > min_tpm).sum(axis=1) >= min_samples
    filtered_df = df.loc[mask].copy()

    filtered_df.to_csv(output_path, index=False)

    print(f"Genes originales: {len(df)}")
    print(f"Genes filtrados: {len(filtered_df)}")
    print(f"Archivo guardado en: {output_path}")


if __name__ == "__main__":
    project_root = Path(__file__).resolve().parents[1]

    tpm_matrix_path = project_root / "data" / "processed" / "tpm_matrix.csv"
    output_path = project_root / "data" / "processed" / "filtered_tpm_matrix.csv"

    filter_genes_by_tpm(tpm_matrix_path, output_path)