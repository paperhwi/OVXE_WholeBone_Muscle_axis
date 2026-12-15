"""Retrieve public processed datasets and metadata from GEO with retry."""
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import os
import sys
import time

import requests

BASE = Path(__file__).resolve().parents[1] / "inputs"
SUPPLEMENTS = {
    "GSE143437": ["DeMicheli_MuSCatlas_metadata.txt.gz", "DeMicheli_MuSCatlas_rawdata.txt.gz"],
    "GSE84133": ["RAW.tar"],
    "GSE143318": ["Rawcount.txt.gz"],
    "GSE230665": ["RAW.tar"],
    "GSE226151": ["SKELETAL_MUSCLE_READ_COUNT.txt.gz"],
    "GSE111016": ["allSamplesCounts_htseqcov1_sss_forGEO.csv.gz"],
    "GSE86469": ["GEO.islet.single.cell.processed.data.RSEM.raw.expected.counts.csv.gz"],
    "GSE81608": ["human_islets_rpkm.txt.gz"],
}
SERIES_MATRICES = {"GSE230665","GSE226151","GSE111016","GSE86469","GSE81608"}
PUBLIC_FILES = [
    ("https://datasets.cellxgene.cziscience.com/9f2152ad-e7fe-4ba3-b584-fa6d3be4fde2.h5ad", "Emont_mouse_wat.h5ad"),
    ("https://datasets.cellxgene.cziscience.com/dba721a5-b215-450a-bda5-0ad3ff5f9665.h5ad", "Emont_human_wat.h5ad"),
    ("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE143318&targ=all&form=text&view=full","GSE143318.soft"),
    ("https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Rattus_norvegicus.gene_info.gz","Rattus_norvegicus.gene_info.gz"),
]

def download(url, name):
    target = BASE / name
    if target.exists():
        return name, target.stat().st_size
    alt = (url, url.replace("https:", "http:"))
    if "/suppl/" in url:
        gse = name.split("_")[0]
        geo = f"https://www.ncbi.nlm.nih.gov/geo/download/?acc={gse}&format=file&file="
        alt += (geo + name.replace("_", "%5F").replace(".", "%2E"), geo + name)
    for attempt, candidate in enumerate(alt * 3):
        try:
            with requests.get(candidate, timeout=(12,45), stream=True) as res:
                res.raise_for_status()
                with target.with_suffix(target.suffix + f".{os.getpid()}.part").open("wb") as out:
                    for chunk in res.iter_content(1024 * 1024):
                        out.write(chunk)
                    written = out.tell()
                if res.headers.get("Content-Length") and int(res.headers["Content-Length"]) != written:
                    raise IOError(f"incomplete file {name}")
            os.replace(target.with_suffix(target.suffix + f".{os.getpid()}.part"), target)
            return name, written
        except (requests.RequestException, IOError) as e:
            error = str(e)
            time.sleep(0.5)
    return name, error

if __name__ == "__main__":
    jobs = PUBLIC_FILES.copy()
    for study, files in SUPPLEMENTS.items():
        base = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{study[:-3]}nnn/{study}"
        jobs += [(f"{base}/suppl/{study}_{s}",f"{study}_{s}") for s in files]
        if study in SERIES_MATRICES:
            jobs.append((f"{base}/matrix/{study}_series_matrix.txt.gz", f"{study}_series_matrix.txt.gz"))
    failed = []
    with ThreadPoolExecutor(max_workers=12) as pool:
        for job in as_completed([pool.submit(download, *args) for args in jobs]):
            name, outcome = job.result()
            print(name, outcome, flush=True)
            if not isinstance(outcome,int):
                failed.append(name)
    if failed:
        sys.exit(f"Inputs still unavailable: {failed}")


