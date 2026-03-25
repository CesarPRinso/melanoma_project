from pathlib import Path
import csv
import re


def parse_gtf_attributes(attr_string: str) -> dict:
    pattern = r'(\S+)\s+"([^"]+)"'
    return dict(re.findall(pattern, attr_string))


def generate_tx2gene(gtf_path: Path, output_path: Path) -> None:
    rows = []

    with gtf_path.open("r", encoding="utf-8") as f:
        for line in f:
            if line.startswith("#"):
                continue

            parts = line.strip().split("\t")
            if len(parts) < 9:
                continue

            feature_type = parts[2]
            attributes = parts[8]

            if feature_type != "transcript":
                continue

            attr = parse_gtf_attributes(attributes)

            transcript_id = attr.get("transcript_id")
            gene_id = attr.get("gene_id")
            gene_name = attr.get("gene_name", gene_id)

            if transcript_id and gene_id:
                rows.append(
                    {
                        "transcript_id": transcript_id,
                        "gene_id": gene_id,
                        "gene_name": gene_name,
                    }
                )

    output_path.parent.mkdir(parents=True, exist_ok=True)

    with output_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=["transcript_id", "gene_id", "gene_name"]
        )
        writer.writeheader()
        writer.writerows(rows)

    print(f"Archivo generado: {output_path}")
    print(f"Total transcriptos mapeados: {len(rows)}")


if __name__ == "__main__":
    project_root = Path(__file__).resolve().parents[1]

    gtf_path = project_root / "data" / "raw" / "Homo_sapiens.GRCh38.115.gtf"
    output_path = project_root / "data" / "raw" / "tx2gene.csv"

    if not gtf_path.exists():
        raise FileNotFoundError(f"No se encontró el GTF: {gtf_path}")

    generate_tx2gene(gtf_path, output_path)