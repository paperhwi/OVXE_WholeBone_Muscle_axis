"""
01_download_bone_scrna_refs.py
Downloads curated Rodent (Rat-primary + Mouse whole-bone crushed/pulverized)
single-cell / single-nucleus RNA-seq reference matrices from NCBI GEO HTTPS:

1. RAT (Rattus norvegicus) Whole-Bone Minced & Enzymatically Dissociated:
   - GSE280407 (GSM8596995_NC): Intact normal rat femoral head (cartilage + subchondral/trabecular bone + stroma + marrow/immune/osteoclasts, cut up & digested without flushing)
   - GSE341138 (GSM9900725): Sprague-Dawley rat Sham & mCTA humeral head cartilage + subchondral bone (MEX + cell_metadata.tsv.gz; Sham internal controls A952 & A955)
   - GSE343407 (GSM9950919_H0, GSM9950920_H1, GSM9950921_H4): Female SD rat proximal femur cut into 5mm fragments & trypsin + collagenase II digested (pre-OVX H0, 4wk OVX H1, 16wk OVX H4)

2. MOUSE (Mus musculus) Crushed & Liquid-Nitrogen Pulverized Long-Bone Atlases (Femur + Tibia):
   - GSE128423 (Baryawno et al., Cell 2019; GSM3674224-GSM3674227 std1-std4 + GSM3674242-GSM3674243 crushed-bone-only b4/b5): Crushed & STEMxyme1/Dispase-digested femur+tibia (including epiphysis) + marrow stroma
   - GSE325591 (Chrm_519): Liquid-nitrogen pulverized femur+tibia snRNA-seq with high-yield Sost+ cortical osteocytes (26 MB .h5 + cell_metadata.csv.gz)
"""
import urllib.request
import re
from pathlib import Path

RAW_DIR = Path(r"D:\HN00222960\outputs\WholeBone_scRNAseq_CellOrigin_2026-11-19\data_raw")
RAW_DIR.mkdir(parents=True, exist_ok=True)


def download_file(url: str, dest: Path) -> None:
    url = url.replace("ftp://ftp.ncbi.nlm.nih.gov/", "https://ftp.ncbi.nlm.nih.gov/")
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 100:
        print(f"  [SKIP] {dest.name} ({dest.stat().st_size / 1e6:.2f} MB)")
        return
    print(f"  [GET]  {url} -> {dest.name}")
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=120) as resp, open(dest, "wb") as out:
        while True:
            chunk = resp.read(1024 * 256)
            if not chunk:
                break
            out.write(chunk)
    print(f"         Done ({dest.stat().st_size / 1e6:.2f} MB)")


FILES = [
    # 1A. Rat Normal Whole Femoral Head (cut up & enzymatically dissociated, GSE280407 GSM8596995_NC)
    ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8596nnn/GSM8596995/suppl/GSM8596995_NC_barcodes.tsv.gz", RAW_DIR / "rat_GSE280407_NC" / "barcodes.tsv.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8596nnn/GSM8596995/suppl/GSM8596995_NC_features.tsv.gz", RAW_DIR / "rat_GSE280407_NC" / "features.tsv.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8596nnn/GSM8596995/suppl/GSM8596995_NC_matrix.mtx.gz", RAW_DIR / "rat_GSE280407_NC" / "matrix.mtx.gz"),

    # 1B. Rat Sham Cartilage + Subchondral Bone (GSE341138 GSM9900725 MEX + metadata)
    ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9900nnn/GSM9900725/suppl/GSM9900725_rat_shoulder_mCTA_sham_scRNAseq_target_cells_cell_metadata.tsv.gz", RAW_DIR / "rat_GSE341138_subchondral" / "cell_metadata.tsv.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9900nnn/GSM9900725/suppl/GSM9900725_rat_shoulder_mCTA_sham_scRNAseq_target_cells_filtered_gene_expression_MEX.tar.gz", RAW_DIR / "rat_GSE341138_subchondral" / "filtered_MEX.tar.gz"),

    # 1C. Rat Proximal Femur Fragmented + Trypsin/Collagenase II Digested (GSE343407: H0 pre-OVX, H1 4wk OVX, H4 16wk OVX)
    ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9950nnn/GSM9950919/suppl/GSM9950919_H0_barcodes.tsv.gz", RAW_DIR / "rat_GSE343407_femur" / "H0_barcodes.tsv.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9950nnn/GSM9950919/suppl/GSM9950919_H0_features.tsv.gz", RAW_DIR / "rat_GSE343407_femur" / "H0_features.tsv.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9950nnn/GSM9950919/suppl/GSM9950919_H0_matrix.mtx.gz", RAW_DIR / "rat_GSE343407_femur" / "H0_matrix.mtx.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9950nnn/GSM9950920/suppl/GSM9950920_H1_barcodes.tsv.gz", RAW_DIR / "rat_GSE343407_femur" / "H1_barcodes.tsv.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9950nnn/GSM9950920/suppl/GSM9950920_H1_features.tsv.gz", RAW_DIR / "rat_GSE343407_femur" / "H1_features.tsv.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9950nnn/GSM9950920/suppl/GSM9950920_H1_matrix.mtx.gz", RAW_DIR / "rat_GSE343407_femur" / "H1_matrix.mtx.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9950nnn/GSM9950921/suppl/GSM9950921_H4_barcodes.tsv.gz", RAW_DIR / "rat_GSE343407_femur" / "H4_barcodes.tsv.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9950nnn/GSM9950921/suppl/GSM9950921_H4_features.tsv.gz", RAW_DIR / "rat_GSE343407_femur" / "H4_features.tsv.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9950nnn/GSM9950921/suppl/GSM9950921_H4_matrix.mtx.gz", RAW_DIR / "rat_GSE343407_femur" / "H4_matrix.mtx.gz"),

    # 2A. Mouse Crushed Femur+Tibia (including epiphysis) + Digested Marrow Stroma (GSE128423 Baryawno et al., Cell 2019: std1-std3 + crushed bone fraction b4)
    ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3674nnn/GSM3674224/suppl/GSM3674224_std1.barcodes.tsv.gz", RAW_DIR / "mouse_GSE128423_crushed_stroma" / "std1_barcodes.tsv.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3674nnn/GSM3674224/suppl/GSM3674224_std1.genes.tsv.gz", RAW_DIR / "mouse_GSE128423_crushed_stroma" / "std1_genes.tsv.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3674nnn/GSM3674224/suppl/GSM3674224_std1.matrix.mtx.gz", RAW_DIR / "mouse_GSE128423_crushed_stroma" / "std1_matrix.mtx.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3674nnn/GSM3674225/suppl/GSM3674225_std2.barcodes.tsv.gz", RAW_DIR / "mouse_GSE128423_crushed_stroma" / "std2_barcodes.tsv.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3674nnn/GSM3674225/suppl/GSM3674225_std2.genes.tsv.gz", RAW_DIR / "mouse_GSE128423_crushed_stroma" / "std2_genes.tsv.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3674nnn/GSM3674225/suppl/GSM3674225_std2.matrix.mtx.gz", RAW_DIR / "mouse_GSE128423_crushed_stroma" / "std2_matrix.mtx.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3674nnn/GSM3674226/suppl/GSM3674226_std3.barcodes.tsv.gz", RAW_DIR / "mouse_GSE128423_crushed_stroma" / "std3_barcodes.tsv.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3674nnn/GSM3674226/suppl/GSM3674226_std3.genes.tsv.gz", RAW_DIR / "mouse_GSE128423_crushed_stroma" / "std3_genes.tsv.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3674nnn/GSM3674226/suppl/GSM3674226_std3.matrix.mtx.gz", RAW_DIR / "mouse_GSE128423_crushed_stroma" / "std3_matrix.mtx.gz"),

    # 2B. Also check GSM3674242 (crushed bone-only fraction b4 in GSE128423) via dynamic listing
    # 2C. Mouse Liquid-Nitrogen Pulverized Long-Bone snRNA-seq with 18.5% Sost+ Osteocytes (GSE325591 Chrm_519)
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE325nnn/GSE325591/suppl/GSE325591_Chrm_519_cell_metadata.csv.gz", RAW_DIR / "mouse_GSE325591_osteocyte_snrna" / "Chrm_519_cell_metadata.csv.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE325nnn/GSE325591/suppl/GSE325591_Chrm_519_filtered_feature_bc_matrix.h5", RAW_DIR / "mouse_GSE325591_osteocyte_snrna" / "Chrm_519_filtered_feature_bc_matrix.h5"),
]

# Also grab GSM3674242 (crushed bone-only fraction in GSE128423) by checking its suppl directory
try:
    b4_dir = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3674nnn/GSM3674242/suppl/"
    html = urllib.request.urlopen(urllib.request.Request(b4_dir, headers={"User-Agent": "Mozilla/5.0"}), timeout=20).read().decode()
    for fn in re.findall(r'href="(GSM3674242[^"]+)"', html):
        FILES.append((b4_dir + fn, RAW_DIR / "mouse_GSE128423_crushed_stroma" / fn.replace("GSM3674242_", "")))
except Exception as e:
    print("Note GSM3674242 listing:", e)

for url, dest in FILES:
    try:
        download_file(url, dest)
    except Exception as e:
        print(f"  [ERR] {url}: {e}")

print("All downloads complete!")
