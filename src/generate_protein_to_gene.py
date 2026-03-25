from pathlib import Path
import csv
import gzip
import re
import shutil


def parse_gtf_attributes(attr_string: str) -> dict[str, str]:
    pattern = r'(\S+)\s+"([^"]+)"'
    return dict(re.findall(pattern, attr_string))


def ensure_gtf_available(gtf_path: Path, gtf_gz_path: Path) -> Path:
    """
    Devuelve la ruta al .gtf listo para leer.
    Si no existe el .gtf pero sí el .gtf.gz, lo descomprime.
    """
    if gtf_path.exists():
        print(f"GTF encontrado: {gtf_path}")
        return gtf_path

    if gtf_gz_path.exists():
        print(f"GTF comprimido encontrado: {gtf_gz_path}")
        print("Descomprimiendo archivo .gz...")

        with gzip.open(gtf_gz_path, "rb") as f_in, gtf_path.open("wb") as f_out:
            shutil.copyfileobj(f_in, f_out)

        print(f"GTF descomprimido: {gtf_path}")
        return gtf_path

    raise FileNotFoundError(
        f"No se encontró ni {gtf_path.name} ni {gtf_gz_path.name} en {gtf_path.parent}"
    )


def generate_protein_to_gene(gtf_path: Path, output_path: Path) -> None:
    """
    Genera un CSV con el mapping:
    protein_id -> gene_id
    leyendo líneas CDS del GTF.
    """
    mappings: set[tuple[str, str]] = set()
    total_lines = 0
    cds_lines = 0
    mapped_lines = 0

    with gtf_path.open("r", encoding="utf-8") as f:
        for line in f:
            total_lines += 1

            if line.startswith("#"):
                continue

            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue

            feature_type = parts[2]
            attributes = parts[8]

            if feature_type != "CDS":
                continue

            cds_lines += 1
            attr = parse_gtf_attributes(attributes)

            protein_id = attr.get("protein_id")
            gene_id = attr.get("gene_id")

            if protein_id and gene_id:
                mappings.add((protein_id, gene_id))
                mapped_lines += 1

    output_path.parent.mkdir(parents=True, exist_ok=True)

    with output_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["protein_id", "gene_id"])

        for protein_id, gene_id in sorted(mappings):
            writer.writerow([protein_id, gene_id])

    print("\nProceso completado")
    print(f"Líneas totales leídas: {total_lines}")
    print(f"Líneas CDS revisadas: {cds_lines}")
    print(f"Líneas con protein_id y gene_id: {mapped_lines}")
    print(f"Mappings únicos generados: {len(mappings)}")
    print(f"Archivo generado: {output_path}")


if __name__ == "__main__":
    project_root = Path(__file__).resolve().parents[1]

    raw_dir = project_root / "data" / "raw"
    gtf_path = raw_dir / "Homo_sapiens.GRCh38.115.gtf"
    gtf_gz_path = raw_dir / "Homo_sapiens.GRCh38.115.gtf.gz"
    output_path = raw_dir / "protein_to_gene.csv"

    ready_gtf_path = ensure_gtf_available(gtf_path, gtf_gz_path)
    generate_protein_to_gene(ready_gtf_path, output_path)