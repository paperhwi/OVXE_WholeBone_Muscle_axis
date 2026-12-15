"""Reproduce descriptive public-data benchmarks for the Fig. 8 hypotheses."""

import csv
import gzip
from pathlib import Path
import re

import numpy as np
import pandas as pd
from openpyxl import load_workbook
from scipy.stats import spearmanr


ROOT = Path(__file__).resolve().parent
SOURCES = ROOT / "sources"
TARGETS = ("Gpt", "Gls2", "Ass1", "Asl", "Sds", "Gpt2", "Cps1", "Otc", "Arg1")
CORE = TARGETS[:4]
PORTAL = ("Aldh1b1", "Srd5a1", "Hsd17b13", "Agxt", "Orm1", "Uroc1")
CENTRAL = ("Glul", "Slc22a1", "Fmo1", "Oat", "Cyp7a1", "Cyp27a1", "Sult1e1", "Cyp1a2")
ANALYTES = ("alanine", "glutamine", "glutamate", "asparagine", "citrulline", "proline")
BEDS = ("leg", "portal", "liver", "kidney")


def export(frame, name):
    frame.to_csv(ROOT / name, index=False, float_format="%.5f")


def read_slices():
    result = []
    for slide in ("a1", "b1"):
        meta = pd.read_table(SOURCES / f"rat_{slide}_meta.tsv").set_index("Cell", verify_integrity=True)
        matrix = pd.read_table(SOURCES / f"rat_{slide}_exprMatrix.tsv.gz", index_col=0)
        genes = list(TARGETS + PORTAL + CENTRAL)
        assert matrix.index.is_unique and not set(genes).difference(matrix.index)
        counts = matrix.loc[genes].T
        assert set(counts.index) == set(meta.index)
        meta = meta.loc[counts.index]
        # Count-like portal exports are already processed and sum differently from the raw metadata totals.
        library = matrix.sum(axis=0)
        assert (library > 0).all() and (counts.sum(axis=1) <= library).all()
        logcounts = np.log1p(counts.div(library, axis=0) * 1e4)
        anchors = logcounts.loc[:, list(PORTAL + CENTRAL)]
        anchors = (anchors - anchors.mean()) / anchors.std(ddof=0)
        direction = anchors.loc[:, list(PORTAL)].mean(axis=1) - anchors.loc[:, list(CENTRAL)].mean(axis=1)
        pc_alignment = {pc: spearmanr(direction, meta[f"Zonation score ({pc})"]).statistic for pc in ("PC1", "PC2")}
        for fraction in (0.20, 0.25, 0.33):
            n = int(len(meta) * fraction)
            ordered = direction.sort_values(kind="mergesort")
            indices = {"portal_like": ordered.index[-n:], "central_like": ordered.index[:n]}
            datasets = {group: counts.loc[index] for group, index in indices.items()}
            sums = {group: data.sum() for group, data in datasets.items()}
            totals = {group: library.loc[index].sum() for group, index in indices.items()}
            for gene in TARGETS + ("Glul", "Oat", "Aldh1b1", "Srd5a1"):
                portal, central = (sums[group][gene] / totals[group] * 1e6 for group in indices)
                result.append({"section": slide.upper(), "reference_species": "healthy Wistar rat",
                               "all_spots": len(meta), "tail_fraction": fraction, "spots_per_tail": n,
                               "gene": gene, "role": "target" if gene in TARGETS else "score_anchor_QC",
                               "portal_CPM": portal, "central_CPM": central,
                               "portal_central_log2_ratio": np.log2(portal / central) if min(portal, central) > 0 else np.nan,
                               "portal_detection_fraction": (datasets["portal_like"][gene] > 0).mean(),
                               "central_detection_fraction": (datasets["central_like"][gene] > 0).mean(),
                               "score_vs_author_PC1_spearman": pc_alignment["PC1"],
                               "score_vs_author_PC2_spearman": pc_alignment["PC2"]})
    result = pd.DataFrame(result)
    export(result, "01_rat_spatial_zonation.csv")
    return result


def read_pigs():
    book = load_workbook(SOURCES / "pig_av_correction.xlsx", read_only=True, data_only=True)
    output = []
    groups = {}
    seen = set()
    for row in book["V to A ratio"].values:
        name = str(row[0]).strip().lower()
        if name == "metabolite":
            groups = {bed: [i for i, value in enumerate(row) if value == bed] for bed in BEDS if bed in row}
        if name not in ANALYTES:
            continue
        for bed, columns in groups.items():
            assert (name, bed) not in seen
            seen.add((name, bed))
            values = np.array([row[i] for i in columns], dtype=float)
            assert np.all(np.isfinite(values)) and (values > 0).all() and len(values) == 10, (name, bed)
            output.append({"metabolite": name, "vascular_bed": bed, "pigs_in_study": 5,
                           "blood_draws": len(values), "draws_above_1": (values > 1).sum(),
                           "draws_below_1": (values < 1).sum(), "median_ratio": np.median(values),
                           "ratio_min": values.min(), "ratio_max": values.max(),
                           "median_log2_ratio": np.median(np.log2(values)),
                           "denominator": "22% arterial + 78% portal concentration" if bed == "liver" else "arterial concentration"})
    book.close()
    assert len(output) == len(ANALYTES) * len(BEDS)
    result = pd.DataFrame(output)
    export(result, "02_pig_arteriovenous_gradients.csv")
    return result


def read_geo_matrix(path):
    metadata = {}
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        for row in csv.reader(stream, delimiter="\t"):
            if not row:
                continue
            if row[0] == "!series_matrix_table_begin":
                raw = pd.read_table(stream, index_col=0, comment="!")
                break
            if row[0] in ("!Sample_geo_accession", "!Sample_title"):
                metadata[row[0].removeprefix("!Sample_")] = row[1:]
            if row[0] == "!Sample_characteristics_ch1":
                key, _ = row[1].split(": ", 1)
                metadata[key] = [value.split(": ", 1)[1] for value in row[1:]]
    return raw, pd.DataFrame(metadata).set_index("geo_accession", verify_integrity=True)


def read_ethanol():
    with gzip.open(SOURCES / "GPL6247.annot.gz", "rt", encoding="utf-8") as stream:
        records = csv.reader(stream, delimiter="\t")
        header = next(row for row in records if row and row[0] == "ID")
        sym = header.index("Gene symbol")
        rows = [(row[0], row[sym]) for row in records if len(row) > sym and row[sym] in TARGETS]
    features = pd.DataFrame(rows, columns=["ID", "Gene symbol"]).set_index("Gene symbol", verify_integrity=True)
    assert set(TARGETS) == set(features.index)
    raw, meta = read_geo_matrix(SOURCES / "GSE33785_series_matrix.txt.gz")
    corrected = pd.read_table(SOURCES / "GSE33785_batch_corrected.txt.gz", skiprows=5, index_col=0)
    # The deposited corrected matrix labels columns by animal number and tissue timepoint.
    states = {"Ethanol": "EtOH", "Carbohydrate": "CHO", "High fat": "HF"}
    selected = meta.loc[(meta["hepatectomy"] == "no") & (meta["timepoint"] == "0 (control)")].copy()
    assert selected.groupby("diet").size().to_dict() == {diet: 12 for diet in states}
    assert selected["animal id"].is_unique
    corrected_keys = {}
    for sample, row in selected.iterrows():
        suffix = re.sub(r"\D", "", row["animal id"])
        key = states[row["diet"]] + "_" + suffix + "ctrl"
        if key not in corrected.columns:
            normalized = re.sub(r"[^A-Za-z0-9]", "", key).casefold()
            matches = [name for name in corrected if re.sub(r"[^A-Za-z0-9]", "", name).casefold() == normalized]
            assert len(matches) == 1, (sample, key, [name for name in corrected if name.endswith("ctrl")])
            key = matches[0]
        corrected_keys[key] = sample
    assert len(corrected_keys) == len(selected)
    corrected = corrected.rename(columns=corrected_keys).loc[:, selected.index]
    outputs = []
    for layer, matrix in (("deposited_RMA", raw), ("author_batch_corrected_RMA", corrected)):
        for filter_name, subset in (("all_t0", selected), ("excluding_author_flagged", selected.loc[selected.outlier.eq("no")])):
            for control in ("Carbohydrate", "High fat"):
                exposed = subset.index[subset.diet.eq("Ethanol")]
                control_ids = subset.index[subset.diet.eq(control)]
                for symbol in TARGETS:
                    idx = int(features.at[symbol, "ID"])
                    ethanol_mean = matrix.loc[idx, exposed].mean()
                    control_mean = matrix.loc[idx, control_ids].mean()
                    outputs.append({"gene": symbol, "probe_id": idx, "layer": layer, "filter": filter_name,
                                    "control": control, "n_ethanol": len(exposed), "n_control": len(control_ids),
                                    "ethanol_mean_log2_RMA": ethanol_mean, "control_mean_log2_RMA": control_mean,
                                    "ethanol_minus_control_log2_RMA": ethanol_mean - control_mean})
    result = pd.DataFrame(outputs)
    export(result, "03_rat_ethanol_baseline_GSE33785.csv")
    return result


def read_internal():
    directory = ROOT.parents[1] / "MultiOrgan_LogicBridge_DeepAnalysis_2026-12-14" / "tables"
    key = ["Gene_Symbol", "OVXE_vs_SC_lfc", "OVXE_vs_OVXC_lfc", "SE_vs_SC_lfc", "OVXC_vs_SC_lfc"]
    input_table = pd.read_csv(directory / "01_Full4Organ_DESeq2_edgeR_Liver.csv.gz", usecols=key)
    rows = input_table.loc[input_table.Gene_Symbol.isin(TARGETS), key]
    assert set(rows.Gene_Symbol) == set(TARGETS) and rows.Gene_Symbol.is_unique
    export(rows, "04_internal_liver_contrast_context.csv")
    selected = {"Fasn", "Scd", "Scd2", "Elovl6", "Srebf1", "Mfap4", "Serpine2", "Ctgf", "Dio2"}
    comparison = []
    for tissue in ("vWAT", "Liver"):
        data = input_table if tissue == "Liver" else pd.read_csv(directory / "01_Full4Organ_DESeq2_edgeR_vWAT.csv.gz", usecols=key)
        matches = data.loc[data.Gene_Symbol.isin(selected), key].copy()
        assert matches.Gene_Symbol.is_unique
        matches = matches.set_index("Gene_Symbol").reindex(sorted(selected)).reset_index()
        matches.insert(0, "tissue", tissue)
        comparison.append(matches)
    export(pd.concat(comparison, ignore_index=True), "07_internal_fat_liver_matching_contrasts.csv")
    return rows


def read_female_comparator():
    book = load_workbook(SOURCES / "female_multiomics.xlsx", read_only=True, data_only=True)
    targeted = set(TARGETS + ("Postn", "Pappa2", "Sfrp2", "Col6a6", "Pla2g2c", "Fasn", "Elovl6", "Scd", "Scd1", "Scd2", "Srebf1"))
    rows = []
    for sheet_name, assay in (("Fig2A-B", "RNA"), ("Fig3A-B", "protein")):
        sheet = book[sheet_name]
        for row in sheet.iter_rows(min_row=3, values_only=True):
            for offset, organ in ((0, "liver"), (6, "plantarflexor muscle")):
                identifier, gene, effect = row[offset:offset + 3]
                if gene in targeted and isinstance(effect, (int, float)):
                    rows.append({"assay": assay, "tissue": organ, "gene": gene, "feature_id": identifier,
                                 "published_Alcohol_vs_Control_log2FC": effect})
    metabolites = []
    kegg = {"C00041": "alanine", "C00064": "glutamine", "C00025": "glutamate", "C00152": "asparagine",
            "C00327": "citrulline", "C00148": "proline", "C00086": "urea"}
    sheet = book["Fig5A-B"]
    for row in sheet.iter_rows(min_row=3, values_only=True):
        for offset, organ in ((0, "liver"), (11, "plantarflexor muscle")):
            code, amide, amide_level, _, c18, c18_level, _, effect = row[offset:offset + 8]
            if code in kegg and isinstance(effect, (int, float)):
                metabolites.append({"tissue": organ, "metabolite": kegg[code], "KEGG_ID": code, "amide_annotation": amide,
                                    "amide_ID_confidence": amide_level, "C18_annotation": c18, "C18_ID_confidence": c18_level,
                                    "published_Alcohol_vs_Control_log2FC": effect})
    book.close()
    rna = pd.DataFrame(rows)
    assert set(CORE).issubset(rna.loc[rna.tissue.eq("liver") & rna.assay.eq("RNA"), "gene"])
    export(rna, "05_female_mouse_ethanol_transcript_and_protein_effects.csv")
    export(pd.DataFrame(metabolites), "06_female_mouse_ethanol_metabolite_effects.csv")
    return rna, pd.DataFrame(metabolites)


if __name__ == "__main__":
    pig = read_pigs()
    spatial = read_slices()
    ethanol = read_ethanol()
    internal = read_internal()
    female, mouse_metabolites = read_female_comparator()
    print("Rat spatial (log2 ratio):")
    print(spatial.loc[spatial.tail_fraction.eq(0.25) & spatial.gene.isin(TARGETS)].pivot(index="gene", columns="section", values="portal_central_log2_ratio").round(3).to_string())
    print("Pig ratios (median):")
    print(pig.pivot(index="metabolite", columns="vascular_bed", values="median_ratio").round(3).to_string())
    print("Rat ethanol minus carbohydrate (log2 RMA):")
    print(ethanol.loc[ethanol.control.eq("Carbohydrate")].pivot(index="gene", columns=["layer", "filter"], values="ethanol_minus_control_log2_RMA").round(3).to_string())
    print("Internal rat liver contrasts (log2 fold change):")
    print(internal.set_index("Gene_Symbol").round(3).to_string())
    print("Female mouse liver effects:")
    print(female.loc[female.tissue.eq("liver") & female.gene.isin(TARGETS)].round(3).to_string(index=False))
    print("Female mouse metabolites:")
    print(mouse_metabolites.round(3).to_string(index=False))
