from pathlib import Path
import subprocess
import sys


PROJECT_ROOT = Path(__file__).resolve().parents[1]


def run_script(script_name: str) -> None:
    script_path = PROJECT_ROOT / "src" / script_name

    if not script_path.exists():
        raise FileNotFoundError(f"Script not found: {script_path}")

    print(f"\n=== Running {script_name} ===")
    result = subprocess.run([sys.executable, str(script_path)], cwd=PROJECT_ROOT)

    if result.returncode != 0:
        raise RuntimeError(f"Error while executing {script_name}")

    print(f"=== {script_name} completed ===")


if __name__ == "__main__":
    print("Starting Step 1 pipeline...\n")

    scripts = [
        "extract_data.py",
        "generate_tx2gene.py",
        "build_matrix.py",
        "filter_genes.py",
    ]

    for script in scripts:
        run_script(script)

    print("\nStep 1 completed successfully.")
    print("Generated files in data/processed/:")
    print("- metadata.csv")
    print("- tpm_matrix.csv")
    print("- counts_matrix.csv")
    print("- filtered_tpm_matrix.csv")