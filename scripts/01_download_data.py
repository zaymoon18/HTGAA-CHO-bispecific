"""Download every primary dataset used by this project.

Each download is from the original public repository (Europe PMC, NCBI GEO,
NCBI Gene, GitHub release of the data-generating laboratory). Nothing here is
re-hosted or mirrored, so the provenance of every file is the source archive.

Run:  python scripts/01_download_data.py
"""
from __future__ import annotations

import io
import sys
import time
import tarfile
import zipfile
from pathlib import Path

import requests

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.paths import RAW, ensure_dirs  # noqa: E402

TIMEOUT = 300

# ---------------------------------------------------------------------------
# Source registry. Every entry is a primary archive, not a secondary summary.
# ---------------------------------------------------------------------------

EUROPE_PMC_SUPP = (
    "https://www.ebi.ac.uk/europepmc/webservices/rest/"
    "PMC9700384/supplementaryFiles"
)

GDPA4_RAW = (
    "https://raw.githubusercontent.com/ginkgobioworks/"
    "gdpa4_bispecifics_developability/HEAD/"
)
GDPA4_FILES = {
    "GDPa4_N3_N4_Summary_tall.csv": "data/raw/GDPa4_N3_N4_Summary_tall.csv",
    "GDPa4_production_bispecific.xlsx":
        "data/raw/production/Data_Summary_U594PPMRG0_03032026%20%281%29.xlsx",
    "GDPa4_production_monospecific.xlsx":
        "data/raw/production/N4_U126M421G0_AntibodyList_reformatted.xlsx",
}

GEO_BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}/{gse}/suppl/{f}"
GSE326386_FILES = [f"GSE326386_Molecule{m}_raw_counts.txt.gz" for m in (1, 2, 3)]

GENE_INFO = (
    "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/"
    "Mammalia/All_Mammalia.gene_info.gz"
)
CRICETULUS_GRISEUS_TAXID = "10029"


def _get(url: str, attempts: int = 4) -> bytes:
    """Fetch a URL, retrying transient server errors.

    The Europe PMC supplementary-files endpoint intermittently returns 500,
    so a few spaced retries make the pipeline reproducible rather than
    dependent on the moment it happens to be run.
    """
    last = None
    for attempt in range(attempts):
        try:
            resp = requests.get(url, timeout=TIMEOUT)
            resp.raise_for_status()
            return resp.content
        except requests.HTTPError as exc:
            last = exc
            if exc.response is None or exc.response.status_code < 500:
                raise
        except requests.RequestException as exc:
            last = exc
        wait = 5 * (attempt + 1)
        print(f"    retrying in {wait}s ({attempt + 1}/{attempts - 1}): {last}")
        time.sleep(wait)
    raise RuntimeError(f"Could not download {url}: {last}")


def _save(path: Path, payload: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(payload)
    print(f"  wrote {path.relative_to(RAW.parent.parent)} "
          f"({len(payload) / 1024:.0f} KB)")


def download_bauer_screen() -> None:
    """Bauer et al. 2022 arrayed CRISPR knockout screen (PMC9700384).

    Supplementary tables hold the per-gene normalised titre of the screen and
    the glycan product-quality panel; these are the supervised labels of this
    project.
    """
    print("Bauer et al. 2022 arrayed CRISPR screen (Europe PMC PMC9700384)")
    dest_check = RAW / "bauer2022" / "Table S1.xlsx"
    if dest_check.exists():
        print("  already present, skipping")
        return
    outer = zipfile.ZipFile(io.BytesIO(_get(EUROPE_PMC_SUPP)))
    # Europe PMC wraps the publisher's own zip inside its response zip.
    inner_name = next(n for n in outer.namelist() if n.endswith(".zip"))
    inner = zipfile.ZipFile(io.BytesIO(outer.read(inner_name)))
    dest = RAW / "bauer2022"
    for name in inner.namelist():
        if name.lower().endswith((".xlsx", ".docx")):
            _save(dest / Path(name).name, inner.read(name))


def download_gdpa4() -> None:
    """GDPa4 bispecific developability release (Ginkgo Datapoints).

    Used as the product-quality objective. It carries no CHO perturbation
    information, so it is never joined to the CHO data at sample level.
    """
    print("GDPa4 bispecific developability (ginkgobioworks GitHub)")
    dest = RAW / "gdpa4"
    if (dest / "GDPa4_N3_N4_Summary_tall.csv").exists():
        print("  already present, skipping")
        return
    for local, remote in GDPA4_FILES.items():
        _save(dest / local, _get(GDPA4_RAW + remote))


def download_gse326386() -> None:
    """High- vs low-producing CHO clones for three antibody molecules."""
    print("GEO GSE326386 (high/low producer CHO clones, 3 molecules)")
    dest = RAW / "GSE326386"
    if all((dest / f).exists() for f in GSE326386_FILES):
        print("  already present, skipping")
        return
    for f in GSE326386_FILES:
        _save(dest / f, _get(GEO_BASE.format(stub="GSE326nnn", gse="GSE326386", f=f)))


def download_gse217637() -> None:
    """Fed-batch time course of a CHO host and two producer cell lines.

    This is the dataset that defines the growth-phase to production-phase axis
    used for the cell-state features.
    """
    print("GEO GSE217637 (CHO fed-batch time course: host, IgG1, EPO-Fc)")
    dest = RAW / "GSE217637"
    dest.mkdir(parents=True, exist_ok=True)
    if len(list(dest.glob("*.txt.gz"))) >= 35:
        print("  already present, skipping")
        return
    payload = _get(GEO_BASE.format(stub="GSE217nnn", gse="GSE217637",
                                   f="GSE217637_RAW.tar"))
    with tarfile.open(fileobj=io.BytesIO(payload)) as tar:
        members = [m for m in tar.getmembers() if m.name.endswith(".txt.gz")]
        for m in members:
            _save(dest / Path(m.name).name, tar.extractfile(m).read())
    print(f"  extracted {len(members)} per-sample count files")


def download_gene_info() -> None:
    """NCBI Gene symbols for Cricetulus griseus (taxid 10029).

    GSE217637 is indexed by Entrez GeneID while the screen and GSE326386 use
    symbols, so an authoritative mapping is required to join them.
    """
    print("NCBI Gene info, filtered to Cricetulus griseus (taxid 10029)")
    if (RAW / "ncbi" / "cricetulus_griseus_gene_info.tsv").exists():
        print("  already present, skipping")
        return
    import gzip
    raw = gzip.decompress(_get(GENE_INFO)).decode("utf-8", errors="replace")
    # gene_info columns: 0 tax_id, 1 GeneID, 2 Symbol, 4 Synonyms,
    # 8 description, 9 type_of_gene.
    rows = ["gene_id\tsymbol\tsynonyms\tdescription\tgene_type"]
    for line in raw.splitlines():
        if line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) > 9 and parts[0] == CRICETULUS_GRISEUS_TAXID:
            rows.append("\t".join(
                (parts[1], parts[2], parts[4], parts[8], parts[9])))
    _save(RAW / "ncbi" / "cricetulus_griseus_gene_info.tsv",
          "\n".join(rows).encode("utf-8"))
    print(f"  {len(rows) - 1} Chinese hamster genes")


def main() -> None:
    ensure_dirs()
    download_bauer_screen()
    download_gdpa4()
    download_gse326386()
    download_gse217637()
    download_gene_info()
    print("\nAll primary datasets downloaded to data/raw/")


if __name__ == "__main__":
    main()
