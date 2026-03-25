from pathlib import Path

import numpy as np
import pandas as pd


PROJECT_ROOT = Path(__file__).resolve().parents[1]

DE_RESULTS_PATH = PROJECT_ROOT / "data" / "processed" / "step3_differential_expression.csv"
NODE_METRICS_PATH = PROJECT_ROOT / "data" / "processed" / "step2_node_metrics.csv"

OUTPUT_SCORES_PATH = PROJECT_ROOT / "data" / "processed" / "step4_scored_nodes.csv"


def load_inputs() -> tuple[pd.DataFrame, pd.DataFrame]:
    de_df = pd.read_csv(DE_RESULTS_PATH)
    metrics_df = pd.read_csv(NODE_METRICS_PATH)

    required_de = {"gene_id", "log2FC"}
    required_metrics = {"gene_id", "ND", "BC"}

    if not required_de.issubset(de_df.columns):
        raise ValueError(f"step3_differential_expression.csv debe contener {required_de}")

    if not required_metrics.issubset(metrics_df.columns):
        raise ValueError(f"step2_node_metrics.csv debe contener {required_metrics}")

    return de_df, metrics_df


def compute_scores(de_df: pd.DataFrame, metrics_df: pd.DataFrame) -> pd.DataFrame:
    df = de_df.merge(metrics_df, on="gene_id", how="inner").copy()

    if df.empty:
        raise ValueError("No hay genes en común entre Step 3 y Step 2")

    df["abs_log2FC"] = df["log2FC"].abs()

    max_abs_log2fc = df["abs_log2FC"].max()
    max_nd = df["ND"].max()
    max_bc = df["BC"].max()

    if max_abs_log2fc == 0:
        max_abs_log2fc = 1.0
    if max_nd == 0:
        max_nd = 1.0
    if max_bc == 0:
        max_bc = 1.0

    df["score"] = (
        0.5 * (df["abs_log2FC"] / max_abs_log2fc)
        + 0.25 * (df["ND"] / max_nd)
        + 0.25 * (df["BC"] / max_bc)
    )

    df = df.sort_values("score", ascending=False).reset_index(drop=True)
    return df


def main() -> None:
    print("Loading Step 3 and Step 2 results...")
    de_df, metrics_df = load_inputs()

    print("Computing node scores...")
    scored_df = compute_scores(de_df, metrics_df)

    OUTPUT_SCORES_PATH.parent.mkdir(parents=True, exist_ok=True)
    scored_df.to_csv(OUTPUT_SCORES_PATH, index=False)

    print(f"Saved scored nodes to: {OUTPUT_SCORES_PATH}")
    print("\nTop scored genes:")
    print(scored_df.head(10).to_string(index=False))


if __name__ == "__main__":
    main()