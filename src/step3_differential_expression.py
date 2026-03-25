from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import ttest_ind
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from statsmodels.stats.multitest import multipletests

PROJECT_ROOT = Path(__file__).resolve().parents[1]

COUNTS_PATH = PROJECT_ROOT / "data" / "processed" / "counts_matrix.csv"
METADATA_PATH = PROJECT_ROOT / "data" / "processed" / "metadata.csv"
FILTERED_GENES_PATH = PROJECT_ROOT / "data" / "processed" / "filtered_tpm_matrix.csv"

OUTPUT_DE_PATH = PROJECT_ROOT / "data" / "processed" / "step3_differential_expression.csv"
OUTPUT_VOLCANO_PATH = PROJECT_ROOT / "data" / "processed" / "step3_volcano_plot.png"
OUTPUT_PCA_PATH = PROJECT_ROOT / "data" / "processed" / "step3_pca_plot.png"

REFERENCE_GROUP = "sensitive"
CASE_GROUP = "resistant"
PSEUDOCOUNT = 1.0


def load_inputs() -> tuple[pd.DataFrame, pd.DataFrame, set[str]]:
    counts_df = pd.read_csv(COUNTS_PATH)
    metadata_df = pd.read_csv(METADATA_PATH)
    filtered_genes_df = pd.read_csv(FILTERED_GENES_PATH)

    required_counts = {"gene_id"}
    required_metadata = {"sample", "group"}
    required_filtered = {"gene_id"}

    if not required_counts.issubset(counts_df.columns):
        raise ValueError("counts_matrix.csv must contain the 'gene_id' column")

    if not required_metadata.issubset(metadata_df.columns):
        raise ValueError("metadata.csv must contain 'sample' and 'group' columns")

    if not required_filtered.issubset(filtered_genes_df.columns):
        raise ValueError("filtered_tpm_matrix.csv must contain the 'gene_id' column")

    filtered_genes = set(filtered_genes_df["gene_id"].dropna().astype(str))

    return counts_df, metadata_df, filtered_genes


def select_groups(metadata_df: pd.DataFrame) -> tuple[list[str], list[str]]:
    ref_samples = metadata_df.loc[metadata_df["group"] == REFERENCE_GROUP, "sample"].tolist()
    case_samples = metadata_df.loc[metadata_df["group"] == CASE_GROUP, "sample"].tolist()

    if len(ref_samples) < 2 or len(case_samples) < 2:
        raise ValueError(
            f"At least 2 samples per group are required. "
            f"{REFERENCE_GROUP}={len(ref_samples)}, {CASE_GROUP}={len(case_samples)}"
        )

    return ref_samples, case_samples


def prepare_counts(
        counts_df: pd.DataFrame,
        filtered_genes: set[str],
        ref_samples: list[str],
        case_samples: list[str],
) -> pd.DataFrame:
    needed_cols = ["gene_id"] + ref_samples + case_samples
    missing = [c for c in needed_cols if c not in counts_df.columns]
    if missing:
        raise ValueError(f"Missing columns in counts_matrix.csv: {missing}")

    df = counts_df[counts_df["gene_id"].isin(filtered_genes)].copy()
    df = df[needed_cols].copy()

    for col in ref_samples + case_samples:
        df[col] = pd.to_numeric(df[col], errors="coerce").fillna(0.0)

    return df


def compute_differential_expression(
        counts_df: pd.DataFrame,
        ref_samples: list[str],
        case_samples: list[str],
) -> pd.DataFrame:
    results = []

    for _, row in counts_df.iterrows():
        gene_id = row["gene_id"]

        ref_values = row[ref_samples].astype(float).values
        case_values = row[case_samples].astype(float).values

        ref_log = np.log2(ref_values + PSEUDOCOUNT)
        case_log = np.log2(case_values + PSEUDOCOUNT)

        mean_ref = ref_values.mean()
        mean_case = case_values.mean()

        log2_fc = np.log2((mean_case + PSEUDOCOUNT) / (mean_ref + PSEUDOCOUNT))

        stat, p_value = ttest_ind(case_log, ref_log, equal_var=False, nan_policy="omit")

        if np.isnan(p_value):
            p_value = 1.0

        results.append(
            {
                "gene_id": gene_id,
                "mean_counts_sensitive": mean_ref,
                "mean_counts_resistant": mean_case,
                "log2FC": log2_fc,
                "p_value": p_value,
            }
        )

    results_df = pd.DataFrame(results)

    _, padj, _, _ = multipletests(results_df["p_value"], method="fdr_bh")
    results_df["padj"] = padj

    results_df["neg_log10_padj"] = -np.log10(results_df["padj"].clip(lower=1e-300))

    return results_df.sort_values(["padj", "p_value", "log2FC"], ascending=[True, True, False])


def plot_volcano(results_df: pd.DataFrame) -> None:
    df = results_df.copy()

    significant_up = (df["padj"] < 0.05) & (df["log2FC"] > 1)
    significant_down = (df["padj"] < 0.05) & (df["log2FC"] < -1)
    nonsig = ~(significant_up | significant_down)

    plt.figure(figsize=(10, 7))
    plt.scatter(df.loc[nonsig, "log2FC"], df.loc[nonsig, "neg_log10_padj"], s=10, alpha=0.5, label="Not significant")
    plt.scatter(df.loc[significant_up, "log2FC"], df.loc[significant_up, "neg_log10_padj"], s=14, alpha=0.8, label="Up")
    plt.scatter(df.loc[significant_down, "log2FC"], df.loc[significant_down, "neg_log10_padj"], s=14, alpha=0.8,
                label="Down")

    plt.axvline(1, linestyle="--", linewidth=1)
    plt.axvline(-1, linestyle="--", linewidth=1)
    plt.axhline(-np.log10(0.05), linestyle="--", linewidth=1)

    plt.xlabel("log2 Fold Change (resistant vs sensitive)")
    plt.ylabel("-log10 adjusted p-value")
    plt.title("Volcano plot")
    plt.legend()
    plt.tight_layout()
    plt.savefig(OUTPUT_VOLCANO_PATH, dpi=300)
    plt.close()


def plot_pca(counts_df: pd.DataFrame, metadata_df: pd.DataFrame, ref_samples: list[str],
             case_samples: list[str]) -> None:
    sample_cols = ref_samples + case_samples

    matrix = counts_df.set_index("gene_id")[sample_cols].T
    matrix = np.log2(matrix + PSEUDOCOUNT)

    scaled = StandardScaler().fit_transform(matrix)
    pca = PCA(n_components=2)
    pcs = pca.fit_transform(scaled)

    pca_df = pd.DataFrame(
        {
            "sample": sample_cols,
            "PC1": pcs[:, 0],
            "PC2": pcs[:, 1],
        }
    ).merge(metadata_df[["sample", "group"]], on="sample", how="left")

    plt.figure(figsize=(9, 7))
    for group_name, group_df in pca_df.groupby("group"):
        plt.scatter(group_df["PC1"], group_df["PC2"], s=60, label=group_name)

        for _, row in group_df.iterrows():
            plt.annotate(row["sample"], (row["PC1"], row["PC2"]), fontsize=8, alpha=0.8)

    plt.xlabel(f"PC1 ({pca.explained_variance_ratio_[0] * 100:.2f}%)")
    plt.ylabel(f"PC2 ({pca.explained_variance_ratio_[1] * 100:.2f}%)")
    plt.title("PCA on log2(counts + 1)")
    plt.legend()
    plt.tight_layout()
    plt.savefig(OUTPUT_PCA_PATH, dpi=300)
    plt.close()


def main() -> None:
    print("Loading inputs...")
    counts_df, metadata_df, filtered_genes = load_inputs()

    print("Selecting groups...")
    ref_samples, case_samples = select_groups(metadata_df)
    print(f"{REFERENCE_GROUP}: {len(ref_samples)} samples")
    print(f"{CASE_GROUP}: {len(case_samples)} samples")

    print("Preparing filtered counts...")
    filtered_counts_df = prepare_counts(counts_df, filtered_genes, ref_samples, case_samples)
    print(f"Genes entering differential expression: {len(filtered_counts_df)}")

    print("Computing differential expression...")
    results_df = compute_differential_expression(filtered_counts_df, ref_samples, case_samples)

    OUTPUT_DE_PATH.parent.mkdir(parents=True, exist_ok=True)

    print("Saving differential expression table...")
    results_df.to_csv(OUTPUT_DE_PATH, index=False)

    print("Generating volcano plot...")
    plot_volcano(results_df)

    print("Generating PCA plot...")
    plot_pca(filtered_counts_df, metadata_df, ref_samples, case_samples)

    print(f"Saved DE results to: {OUTPUT_DE_PATH}")
    print(f"Saved volcano plot to: {OUTPUT_VOLCANO_PATH}")
    print(f"Saved PCA plot to: {OUTPUT_PCA_PATH}")

    print("\nTop results:")
    print(results_df.head(10).to_string(index=False))


if __name__ == "__main__":
    main()
