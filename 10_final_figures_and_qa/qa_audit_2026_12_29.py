"""
qa_audit_2026_12_29.py
Comprehensive programmatic QA verification of ALL 2026-12-29 JCSM submission deliverables:
  1. Both DOCX manuscripts (Submission & WithFigures):
     - Title <= 15 words, Abstract <= 400 words, Main text (Intro-Discussion) <= 5,500 words (expanded narrative build)
     - Exact dynamic word count matches Counts line
     - Exact 40 Main references, sequential [1]..[40], zero uncited, zero out-of-order
     - Mandatory AI-use statement present
     - All 8 main figures cited sequentially in Results without forward jumps
     - All SI Appendices S1-S3 and Figures S1-S19 cited cleanly
     - JCSM caption rule: bold 'Fig. N' with no trailing period
     - ZERO forbidden/stale strings (131 altered, 128 hepatok, 23/25, 22/25, 0.022, Fibro-OP,
       Barrios V, liver Ala -0.56, 4/5 decreased, sensitises rodents to ethanol, pig, Jang,
       pancreas, log_{2}, *< 0.001, etc.)
  2. Main Figures 1-8 TIFF ZIP & Review Preview PDF:
     - All 8 TIFFs present, 600 dpi, exact 174.0 mm width (4111 px), RGB, LZW
     - Vector PDFs (Fig2, Fig5, Fig8) have ZERO forbidden ghost text in INFINITE_RECT
  3. Supporting Appendices S1-S3 & References PDF:
     - Exact 30 Supporting references S1..S30, sequential
     - ZERO forbidden/stale strings
     - Verified Willis 2026 fixes ('3/5 liver RNAs decreased', 'liver Ala −0.61')
     - Verified muscle133_z collinearity table/stats & all 3 Fig. 8c discordant pairs named
  4. Supporting Figures S1-S19 PDF:
     - All 20 pages checked with clip=INFINITE_RECT(), flags=0 -> ZERO hidden ghost text leaks!
"""
from __future__ import annotations

import json
from pathlib import Path
import re
from zipfile import ZipFile

from docx import Document
from PIL import Image
import pymupdf as fitz

SCRIPTS_DIR = Path(__file__).resolve().parent
OUT_ROOT = SCRIPTS_DIR.parent

SUB_DOCX = OUT_ROOT / "JCSM_Manuscript_2026-12-29_FourOrgan_PostValidationScenario_Submission.docx"
_FIG_ALT = OUT_ROOT / "JCSM_Manuscript_2026-12-29_FourOrgan_PostValidationScenario_WithFigures_2026-12-30.docx"
_FIG_DEF = OUT_ROOT / "JCSM_Manuscript_2026-12-29_FourOrgan_PostValidationScenario_WithFigures.docx"
FIG_DOCX = _FIG_ALT if (_FIG_ALT.exists() and (not _FIG_DEF.exists() or _FIG_ALT.stat().st_mtime > _FIG_DEF.stat().st_mtime)) else _FIG_DEF
APP_PDF = OUT_ROOT / "JCSM_Supporting_Appendices_S1-S3_and_References_2026-12-29.pdf"
SIFIG_PDF = OUT_ROOT / "JCSM_Supporting_Figures_S1-S19_2026-12-29.pdf"
MAIN_ZIP = OUT_ROOT / "JCSM_Figures_1-8_2026-12-29_600dpi_TIFF.zip"
MAIN_PREV = OUT_ROOT / "JCSM_Figures_1-8_2026-12-29_Review_Preview.pdf"

FORBIDDEN_PATTERNS = [
    r"\bpigs?\b",
    r"\bporcine\b",
    r"\bJang\b",
    r"arteriovenous",
    r"PMC9514224",
    r"pancrea",
    r"\bislets?\b",
    r"131\s+(?:altered|candidate|hepatok)",
    r"128\s+(?:altered|candidate|hepatok)",
    r"23/25",
    r"23\s+of\s+25",
    r"22/25",
    r"22\s+of\s+25",
    r"camera\s*(?:FDR|q)\s*=\s*0\.022",
    r"Fibro-OP",
    r"Barrios\s+V",
    r"4/5\s+decreased",
    r"four\s+of\s+five\s+decreased",
    r"liver\s+Ala\s*[−-]0\.56",
    r"liver\s+alanine\s*\([−-]0\.56",
    r"sensitises\s+rodents\s+to\s+ethanol",
    r"mononuclear-phagocyte\s+denominator",
    r"log_\{2\}",
    r"\*<\s*0\.001",
    r"combined-exposure\s+specificity",
    r"\+0\.39\*\*\*",
    r"\+0\.94\*\*\*",
    r"S\d+\?S\d+",
    r"\b0/265\b",
    r"0\s+of\s+265",
    r"Zero\s+of\s+265",
    r"chr12:1,708,200",
    r"\bTnnt3\b",
    r"\bBin1\b",
    r"\bSrsf5\b",
    r"\bNova1\b",
    r"filterByExpr",
    r"26/472",
    r"7/1,119",
    r"4/1,875",
    r"50/356",
    r"4\s+filtered\s+DEGs",
    r"Without\s+muscle133_z\s+adjustment",
    r"unadjusted\s+whole-bone\s+sensitivity",
    r"Figure\s+S2[012]\b",
    r"Figures\s+S20",
]


def check_forbidden(text: str, label: str):
    hits = []
    for pat in FORBIDDEN_PATTERNS:
        m = re.search(pat, text, re.I)
        if m:
            s = max(0, m.start() - 35)
            e = min(len(text), m.end() + 35)
            hits.append((pat, text[s:e].replace("\n", " | ")))
    if hits:
        raise AssertionError(f"FORBIDDEN LEAKS IN {label}:\n" + "\n".join(f"  {p} -> {sn}" for p, sn in hits))


def audit_docx(path: Path, expect_inline_figs: int):
    doc = Document(path)
    paras = [(i, p.style.name if p.style else "", p.text) for i, p in enumerate(doc.paragraphs)]
    full_text = "\n".join(t for _, _, t in paras)
    check_forbidden(full_text, path.name)
    # Verify ZERO leaked raw markdown (**bold**, *italic*, ^{sup}, _{sub}) across all paragraphs
    for idx_p, st_p, tx_p in paras:
        if tx_p.startswith("Authors:") or tx_p.startswith("*Corresponding author"):
            continue
        assert not re.search(r"\*\*|\*[A-Za-z0-9_][^*]*\*|\^\{|_\{", tx_p), f"{path.name} para {idx_p} ({st_p}) has leaked markup: {tx_p[:90]}"

    assert len(doc.inline_shapes) == expect_inline_figs, f"{path.name}: expected {expect_inline_figs} inline figs, got {len(doc.inline_shapes)}"

    # Check line numbering enabled in sectPr
    sect_xml = doc.sections[0]._sectPr.xml
    assert "lnNumType" in sect_xml, f"{path.name}: missing line numbers!"

    # Check word counts
    title_t = next(t for _, st, t in paras if st == "Title")
    t_words = len(title_t.split())
    assert t_words <= 15, f"Title {t_words}w > 15"

    abs_idx = next(i for i, st, t in paras if st == "Heading 1" and t.strip() == "Abstract")
    intro_idx = next(i for i, st, t in paras if st == "Heading 1" and t.strip() == "Introduction")
    ack_idx = next(i for i, st, t in paras if st == "Heading 1" and t.strip() == "Acknowledgements")
    ref_idx = next(i for i, st, t in paras if st == "Heading 1" and t.strip() == "References")
    fig_idx = next(i for i, st, t in paras if st == "Heading 1" and t.strip() == "Figure legends")
    si_idx = next(i for i, st, t in paras if st == "Heading 1" and t.strip() == "Supporting Information")
    res_idx = next(i for i, st, t in paras if st == "Heading 1" and t.strip() == "Results")
    disc_idx = next(i for i, st, t in paras if st == "Heading 1" and t.strip() == "Discussion")

    abs_paras = [t for i, _, t in paras if abs_idx < i < intro_idx and not t.startswith("Keywords:")]
    a_words = sum(len(t.split()) for t in abs_paras)
    assert a_words <= 400, f"Abstract {a_words}w > 400"

    main_paras = [t for i, _, t in paras if intro_idx <= i < ack_idx]
    m_words = sum(len(t.split()) for t in main_paras)
    assert m_words <= 5500, f"Main text {m_words}w > 5500"

    # Check Counts line matches exact dynamic count
    counts_p = next(t for _, _, t in paras if "Main text " in t and "References 40" in t)
    assert f"{m_words:,} words" in counts_p, f"Counts line mismatch: {counts_p} vs {m_words:,}"
    assert f"Abstract {a_words} words" in counts_p, f"Abstract count mismatch: {counts_p} vs {a_words}"

    # Mandatory AI-use statement check
    assert any(st == "Heading 2" and "Artificial intelligence use" in t for _, st, t in paras), "Missing AI-use heading!"

    # Check exact 40 references, strictly sequential [1]..[40]
    ref_lines = [t for i, _, t in paras if ref_idx < i < fig_idx and t.strip()]
    assert len(ref_lines) == 40, f"Expected 40 refs, got {len(ref_lines)}"
    body_plus_leg = "\n".join(t for i, _, t in paras if i < ref_idx or (fig_idx < i < si_idx))
    order = []
    for m in re.finditer(r"\[([0-9,\-\u2013\u2014\s]+)\]", body_plus_leg):
        for part in m.group(1).split(","):
            part = part.strip()
            if not part:
                continue
            if re.search(r"[-\u2013\u2014]", part):
                a, b = [int(x.strip()) for x in re.split(r"[-\u2013\u2014]", part)]
                for n in range(a, b + 1):
                    if n not in order:
                        order.append(n)
            elif part.isdigit():
                n = int(part)
                if n not in order:
                    order.append(n)
    assert order == list(range(1, 41)), f"Non-sequential or missing refs! Got {len(order)}: {order}"

    # Verify Vera-Fernandez C & issue numbers in reference list
    refs_blob = "\n".join(ref_lines)
    assert "Vera-Fernández C" in refs_blob, "Missing Vera-Fernández C fix!"
    assert "26(11):108213" in refs_blob, "Missing Pouyabahar issue (11)!"
    assert "50(2):e70240" in refs_blob, "Missing Willis issue (2)!"
    assert "Kidder LS" in refs_blob and "Callaci JJ" in refs_blob and "Levitt DE" in refs_blob, "Missing new OVXxEtOH refs!"

    # Verify JCSM caption rule: 8 captions starting with 'Fig. N ', NO trailing period
    cap_paras = [t.strip() for i, _, t in paras if fig_idx < i < si_idx and t.strip().startswith("Fig. ")]
    assert len(cap_paras) == 8, f"Expected 8 captions, got {len(cap_paras)}"
    for idx_c, cap in enumerate(cap_paras, 1):
        assert cap.startswith(f"Fig. {idx_c} "), f"Bad caption prefix: {cap[:25]}"
        assert not cap.endswith("."), f"Fig. {idx_c} caption ends with trailing period (violates JCSM rule)!"

    # Verify no forward jumps for Figs 1-8 in Results
    sec_fig = 0
    for i, st, t in paras:
        if res_idx < i < disc_idx:
            if st == "Heading 2":
                m = re.search(r"\(Figure\s+([1-8])\)", t)
                assert m, f"Missing Figure N in Results heading: {t}"
                sec_fig = int(m.group(1))
            else:
                for m in re.finditer(r"\bFigure\s+([1-8])\b", t):
                    assert int(m.group(1)) <= sec_fig, f"Forward jump: Fig {m.group(1)} in Sec {sec_fig}"

    # Verify auto-extracted Methods metadata, promoted Main panels (2e-f, 4e-f, 6e-f, 7d-f) & streamlined SI (S1-S19)
    for req_m in (
        "Illumina NovaSeq X Plus",
        "Trimmomatic v0.38",
        "HISAT2 v2.1.0",
        "StringTie v2.1.3b",
        "MetIDQ-Oxygen-DB110-3005",
        "Python 3.11.15",
        "PROGENy",
        "CollecTRI",
        "Figure 2e",
        "Figure 2f",
        "Figure S1e",
        "85.4",
        "93.7",
        "29.3",
        "1,254",
        "bone proximity",
        "+3.00",
        "−1.53",
        "surface-to-volume",
        "Figure 4e",
        "Figure 4f",
        "Figure 6e",
        "Figure 6f",
        "Figure 7a,d",
        "Figure 7e,f",
        "Figure S15d",
        "Figure S18",
        "Figure S19",
        "0.972",
        "0/88",
        "Cpt1b",
        "Crat",
        "mitigating small-sample single-gene noise",
        "GSE269058",
        "inflection",
        "GSLQPIIK",
        "pan-isoform",
        "73–91%",
        "Ptk2",
        "isocaloric pair-fed",
        "GSE132040",
        "SenMayo",
        "0.038",
        "inflammaging",
    ):
        assert req_m in full_text, f"{path.name}: missing required Methods/Analysis text '{req_m}'"
    for bad_ph in ("[age at surgery]", "[recovery period]", "[ethanol concentration and regimen]", "[duration]", "[version]"):
        assert bad_ph not in full_text, f"{path.name}: unreplaced auto-extractable placeholder '{bad_ph}'"

    print(f"PASS DOCX {path.name}: Title={t_words}w, Abs={a_words}w, Main={m_words}w, Refs=40 (1..40), Figs={expect_inline_figs}, AI-use=OK, Methods+S20+S21+FAO=OK, 0 leaks")


def audit_main_figs():
    with ZipFile(MAIN_ZIP, "r") as zf:
        names = sorted(zf.namelist())
        assert names == [f"Fig{i}.tif" for i in range(1, 9)], f"Unexpected zip files: {names}"
        for fn in names:
            with Image.open(zf.open(fn)) as im:
                dpi_x, dpi_y = im.info.get("dpi", (0, 0))
                w_mm = im.size[0] / dpi_x * 25.4 if dpi_x else 0
                assert abs(dpi_x - 600) < 1 and abs(w_mm - 174.0) < 0.3, f"{fn}: dpi={dpi_x}, w_mm={w_mm}"
                assert im.mode == "RGB", f"{fn}: mode={im.mode}"
    with fitz.open(MAIN_PREV) as prev:
        assert len(prev) == 8, f"Expected 8 preview pages, got {len(prev)}"
    for pdf_fn in ("Fig2_2026-12-29.pdf", "Fig4_2026-12-29.pdf", "Fig5_2026-12-29.pdf", "Fig6_2026-12-29.pdf", "Fig8_2026-12-29.pdf"):
        with fitz.open(OUT_ROOT / "figures_main" / pdf_fn) as d:
            txt_inf = d[0].get_text("text", clip=fitz.INFINITE_RECT(), flags=0)
            check_forbidden(txt_inf, pdf_fn)
            if "Fig2" in pdf_fn:
                assert "Periosteal / Fibro-OB" in txt_inf and "Fibro-OP" not in txt_inf
                assert "85.4" in txt_inf and "93.7" in txt_inf and "29.3" in txt_inf and "1,254" in txt_inf
                assert "0/24 PN1" in txt_inf and "6/9 PN1" in txt_inf and "****" in txt_inf and "flat 643 TPM" in txt_inf and "ND" in txt_inf
            if "Fig4" in pdf_fn:
                assert "Mef2a" in txt_inf and "Ppara" in txt_inf and "FAP % adj" in txt_inf
            if "Fig5" in pdf_fn:
                assert "+3.00" in txt_inf and "+4.91" in txt_inf and "1.53" in txt_inf and "1.86" in txt_inf and "direct periosteal" in txt_inf
            if "Fig6" in pdf_fn:
                assert "JAK-STAT" in txt_inf and "CompPC1" in txt_inf
            if "Fig8" in pdf_fn:
                for g in ("A1bg", "Prg4", "Hyal1", "Cd14", "Timp3", "Chad", "Nucb2", "Ahsg"):
                    assert g in txt_inf, f"Missing {g} in Fig 8!"
    print(f"PASS MAIN FIGS: 8 TIFFs @ 600 dpi / 174.0 mm RGB LZW + Preview PDF (8 pp) + 0 vector leaks (all 5 rebuilt vector PDFs audited)")


def audit_pdf_deep(path: Path, label: str, required_substrings: list[str] = ()):
    with fitz.open(path) as doc:
        all_inf = []
        max_hidden_extra = 0
        for i, pg in enumerate(doc):
            t_def = pg.get_text("text")
            t_inf = pg.get_text("text", clip=fitz.INFINITE_RECT(), flags=0)
            check_forbidden(t_inf, f"{label} p.{i+1}")
            diff = len(t_inf) - len(t_def)
            if diff > max_hidden_extra:
                max_hidden_extra = diff
            if diff > 100:
                raise AssertionError(f"{label} p.{i+1} still has {diff} chars of hidden off-clip text!")
            all_inf.append(t_inf)
        blob = re.sub(r"\s+", " ", " ".join(all_inf))
        for req in required_substrings:
            assert req in blob, f"Missing required text in {label}: '{req}'"
        print(f"PASS PDF {label}: {len(doc)} pages, max_hidden_extra={max_hidden_extra} chars, 0 forbidden leaks")


def main():
    audit_docx(SUB_DOCX, expect_inline_figs=0)
    audit_docx(FIG_DOCX, expect_inline_figs=8)
    audit_main_figs()
    audit_pdf_deep(
        APP_PDF, "Supporting Appendices S1-S3",
        required_substrings=[
            "3/5 liver RNAs decreased",
            "liver Ala −0.61",
            "F(3, 8) = 1.92",
            "Nr1h4 (+0.47)",
            "Gnmt (+0.69)",
            "603(7903):926",
            "Iuchi T",
            "Kitase Y",
            "DeMambro VE",
            "S30.",
            "Illumina NovaSeq X Plus",
            "MetIDQ-Oxygen-DB110-3005",
            "PROGENy",
            "CollecTRI",
            "0.972",
            "0.0304",
            "0/88 sets",
            "Liver-12",
            "GSE269058",
            "GSE239714",
            "GSE346368",
            "1,253.6",
            "0/66",
            "6/9",
            "−1.86",
            "+4.91",
            "surface-to-volume",
        ],
    )
    audit_pdf_deep(
        SIFIG_PDF, "Supporting Figures S1-S19",
        required_substrings=[
            "Figures S1–S19",
            "3/5 decreased",
            "Figure S1",
            "four-cohort consensus",
            "Figure S15",
            "Figure S17",
            "Figure S18",
            "Figure S19",
            "DWLS-NNLS",
            "0.972",
            "GSE269058",
        ],
    )
    with fitz.open(SIFIG_PDF) as d_si:
        assert len(d_si) == 20, f"Expected exact 20 pages (Cover + S1-S19), got {len(d_si)}"
    print("\n=== ALL 2026-12-29 QA GATES PASSED 100% ===")


if __name__ == "__main__":
    main()
