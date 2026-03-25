from pathlib import Path
import tarfile


def extract_tar_file(tar_path: Path, output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)

    with tarfile.open(tar_path, "r") as tar:
        tar.extractall(path=output_dir)

    print(f"Extracción completada en: {output_dir}")


if __name__ == "__main__":
    project_root = Path(__file__).resolve().parents[1]

    tar_path = project_root / "data" / "raw" / "GSE162187_RAW.tar"
    output_dir = project_root / "data" / "extracted"

    if not tar_path.exists():
        raise FileNotFoundError(f"No se encontró el archivo: {tar_path}")

    extract_tar_file(tar_path, output_dir)