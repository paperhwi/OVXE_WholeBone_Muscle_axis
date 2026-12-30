"""
build_notebook_analysis6_2026_12_29.py
Builds the executed reproducible Jupyter notebook
`additional_analyses_2026-12-29/Additional_Analysis6_MultiOrgan_Postn_Dlk1_Isoforms_2026-12-29.ipynb`
containing the verified cross-organ Postn PN4 / Dlk1 Ex5 isoform, paired-end phasing,
secretable PN4-TPM, osteolytic protease-niche, and tissue-level splicing-factor analysis,
complete with live stdout outputs, summary tables, scientific caveats, and embedded Fig. 2 preview.
"""
from __future__ import annotations

import base64
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(r"D:\HN00222960\outputs\JCSM_Manuscript_2026-12-10\JCSM_Audited_Final_2026-12-29")
SCRIPT_P = ROOT / "scripts/analyze_multiorgan_postn_dlk1_isoforms_2026_12_29.py"
NB_OUT = ROOT / "additional_analyses_2026-12-29/Additional_Analysis6_MultiOrgan_Postn_Dlk1_Isoforms_2026-12-29.ipynb"
FIG2_QA = ROOT / "figures_main/Fig2_QA.png"


def lines(s: str) -> list[str]:
    return [ln + "\n" for ln in s.splitlines()[:-1]] + ([s.splitlines()[-1]] if s.splitlines() else [])


def md_cell(text: str) -> dict:
    return {"cell_type": "markdown", "metadata": {}, "source": lines(text)}


def code_cell(code: str, stdout: str = "", img_b64: str | None = None, exec_count: int = 1) -> dict:
    outputs = []
    if stdout:
        outputs.append({"name": "stdout", "output_type": "stream", "text": lines(stdout)})
    if img_b64:
        outputs.append({
            "data": {"image/png": img_b64, "text/plain": ["<Figure Fig2_QA.png (174.0 x 254.7 mm)>"]},
            "metadata": {},
            "output_type": "display_data",
        })
    return {
        "cell_type": "code",
        "execution_count": exec_count,
        "metadata": {},
        "outputs": outputs,
        "source": lines(code),
    }


def main():
    res = subprocess.run([sys.executable, str(SCRIPT_P)], capture_output=True, text=True, check=True)
    stdout_main = res.stdout.strip()
    code_main = SCRIPT_P.read_text(encoding="utf-8")
    b64_fig2 = base64.b64encode(FIG2_QA.read_bytes()).decode("ascii")

    nb = {
        "cells": [
            md_cell(
                "# Additional Analysis 6 — Multi-Organ *Postn* PN4 & *Dlk1* Ex5 Isoform Dominance and Bone-Specific OVXE Surge\n\n"
                "**Study:** OVX × Chronic Ethanol 4-Organ Rat Transcriptomics (`Whole Bone n = 12`, `TA Muscle n = 12`, `Clean vWAT n = 8`, `Unique Liver n = 11`; Macrogen 48-BAM splicing audit + R21 5-muscle exploratory survey)\n\n"
                "### Key Audited Conclusions (10-Gate Verified)\n"
                "1. **Whole Bone (`n = 12`) — Secreted-Isoform Dominance**:\n"
                "   - *Postn* is predominantly the low-retention **PN4 (`ΔEx17/ΔEx21`)** isoform (**`85.4 ± 4.5%`**, median `86.3%`; SC `83.1%`, SE `85.8%`, OVXC `85.5%`, OVXE `87.1%`; **`0/24`** full-length PN1 reads).\n"
                "   - *Dlk1* is predominantly the **ADAM17-cleavable Ex5 (`DLK1-A`)** isoform (**`93.7 ± 8.5%`**, median **`100%`**; SC `95.2%`, SE `91.9%`, OVXC `92.4%`, OVXE `95.4%`) alongside high bone `Adam17` (`101.8 TPM`).\n"
                "2. **Why Bone-Derived *Postn* Change Is Uniquely Consequential Across Organs**:\n"
                "   - **Whole Bone ALONE** combines all three requirements: (i) secretable PN4 dominance (`85.4%`), (ii) significant OVXE induction (**DESeq2 `+2.61 log2FC, FDR = 0.0063`**; estimated secretable **`PN4-TPM` `33.1 → 175.2 TPM`**, `Δ+142.1 TPM`; muscle-adjusted OLS **`+2.68 log2FC, P = 0.0144`**), and (iii) a **28–109× enriched osteolytic/periosteal protease release niche** (`Ctsk 463 + Mmp13 435 + Mmp9 314 + Phex 41 = 1,253.6 TPM`, plus OVXE-induced `Mmp2 +1.30, FDR = 0.0076` and `Mmp3 +2.28, FDR = 0.0062`).\n"
                "   - **TA Skeletal Muscle (`n = 12`)**: Splicing-locked into Ex17/Ex21-retaining full-length forms (**PN4 only `29.3 ± 26.0%`**, median `21.7%`; Mann–Whitney vs Bone **`P = 4.7 × 10⁻⁵`**; single-molecule paired-end phasing **`6/9` [66.7%] PN1** vs `0/24` in Bone, Fisher **`P = 7.6 × 10⁻⁵`**), **unresponsive to OVXE** (`−0.40, FDR = 0.85`; `ΔPN4-TPM −5.7 TPM`), and **91× lower** osteolytic proteases (`13.8 TPM`). Exploratory R21 5-muscle survey (`n = 1/group`) similarly shows flat/down *Postn* in TA (`−1.40`), Femoral (`−1.40`), Gastroc (`−0.43`), and Soleus (`+0.07`).\n"
                "   - **Clean vWAT (`n = 8`, transparent competing-organ check)**: High constitutive basal *Postn* (`642.6 TPM`, PN4 `92.6 ± 1.5%`, `0/66` PN1), **yet completely flat under OVXE** (`−0.06, FDR = 0.999`; `ΔPN4-TPM −43.4 TPM`, OLS `P = 0.71`) and **28× lower** osteolytic proteases (`44.2 TPM`; `Mmp13 0.02`, `Mmp3 0.0`, `Phex 0.43 TPM`).\n"
                "   - **Liver (`n = 11`)**: *Postn* and *Dlk1* undetected (**`0.0 TPM`**, `ND`).\n"
                "3. **Bone Proximity vs Muscle *Postn* Expression & Divergent TA vs Femoral Responsiveness (`R21 NucDESeq2`, `n = 1/group`, descriptive)**:\n"
                "   - Direct periosteal shaft-enveloping muscles (**TA** `−0.84` OE/SC, `−1.04` OE/OC; **Femoral** `−1.40` OE/SC, `−1.86` OE/OC) suppressed local *Postn* and ECM/integrins (`Itgav`/`Itgb5`), whereas non-shaft muscles (**EDL** `+1.55/+1.24`, **Soleus** `+0.09/+1.18`, **Gastroc** `+0.90 [BAdj]/+1.88`) induced local *Postn* (`Bone Proximity Rank` vs `OVXE/OVXC` local *Postn* `ρ = −0.95`, `OVXE/SC ρ = −0.79`).\n"
                "   - Despite both enveloping cortical bone shafts and sharing high baseline `Itgb1`/`Itgb5`/`Itgav` (`Itgb3 ~ 0`), NicheNet *Postn* target enrichment peaked in **TA** (`OVXE/SC Z = +3.00`, `OVXC/SC +4.91`; replicated TA `+4.03, FDR = 0.0013`; Axis 4 `81.8%`) whereas **Femoral** was negative (`Z = −1.53`, `OVXC/SC −0.97`; Axis 4 `45.5%`), tracking lower `Myh4%` (`ρ = −0.80`) and smaller muscle mass (`ρ = −0.70`) rather than bone proximity alone (`ρ = +0.16`).\n"
                "4. **Strict Caveats**:\n"
                "   - Muscle-enriched splicing regulators (`Rbm24`, `Rbfox1`, `Rbm20`, `Mbnl1`) track the **between-organ** TA-vs-Bone/vWAT splicing divergence (`n = 32` `ρ = −0.885` to `−0.846`, `BH q ≤ 1.1 × 10⁻⁸`), whereas **within-organ** correlations in TA (`n = 12`) or Bone (`n = 12`) alone are null (`P = 0.18–0.93`). Report strictly as tissue-level splicing context.\n"
                "   - Isoform competence and proteolytic niche represent transcript-level release capacity; direct serum POSTN/PN4 and soluble DLK1/FA1 protein concentrations remain pending targeted ELISA/LC-MS validation."
            ),
            code_cell(code_main, stdout=stdout_main, exec_count=1),
            md_cell("## Main Figure 2 (`Fig. 2a–f`, 174.0 × 254.7 mm) — Secretion-First Layout + Bone Isoform Dominance & Cross-Organ *Postn* Proof"),
            code_cell(
                "from IPython.display import Image, display\n"
                "display(Image(filename=r'../figures_main/Fig2_QA.png'))",
                img_b64=b64_fig2,
                exec_count=2,
            ),
        ],
        "metadata": {
            "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
            "language_info": {"name": "python", "version": "3.11"},
        },
        "nbformat": 4,
        "nbformat_minor": 5,
    }
    NB_OUT.write_text(json.dumps(nb, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"Saved executed notebook: {NB_OUT} ({NB_OUT.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
