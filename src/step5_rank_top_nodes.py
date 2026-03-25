from pathlib import Path

import pandas as pd


PROJECT_ROOT = Path(__file__).resolve().parents[1]

SCORED_NODES_PATH = PROJECT_ROOT / "data" / "processed" / "step4_scored_nodes.csv"

OUTPUT_TOP100_PATH = PROJECT_ROOT / "data" / "processed" / "step5_top100_nodes.csv"


TOP_N = 100


def main() -> None:
    print("Loading scored nodes...")
    df = pd.read_csv(SCORED_NODES_PATH)

    required_cols = {"gene_id", "score"}
    if not required_cols.issubset(df.columns):
        raise ValueError(f"step4_scored_nodes.csv debe contener {required_cols}")

    df = df.sort_values("score", ascending=False).reset_index(drop=True)
    df["rank"] = range(1, len(df) + 1)

    top_df = df.head(TOP_N).copy()

    OUTPUT_TOP100_PATH.parent.mkdir(parents=True, exist_ok=True)
    top_df.to_csv(OUTPUT_TOP100_PATH, index=False)

    print(f"Saved top {TOP_N} nodes to: {OUTPUT_TOP100_PATH}")
    print("\nTop 10:")
    print(top_df.head(10).to_string(index=False))


if __name__ == "__main__":
    main()