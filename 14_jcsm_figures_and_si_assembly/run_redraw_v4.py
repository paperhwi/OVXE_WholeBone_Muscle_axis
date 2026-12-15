"""Windows-native JCSM 174 mm v4 figure builder.
Exports all JCSM deliverables into figures/:
  - figures/source_pdf/Fig{1..8}.pdf (vector PDF, Type 42 TrueType fonts)
  - figures/preview_png/Fig{1..8}.png (300 dpi RGB PNG for .docx embedding & visual QA)
  - figures/Fig{1..8}.tif (600 dpi LZW-compressed RGB TIFF, 4110 px wide at 174 mm)
  - figures/Fig{1..8}.eps (vector EPS, Type 42 TrueType fonts)
"""
import sys, importlib, json, io, os
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.text import Text
from PIL import Image

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import jcsm_compact_v3 as jc
from fig_configs_v4 import CONFIG

FIG_DIR = Path(r"D:\HN00222960\outputs\JCSM_Manuscript_2026-12-10\figures")
PDF_DIR = FIG_DIR / "source_pdf"
PNG_DIR = FIG_DIR / "preview_png"
TMP_RENDER = HERE / "_tmp_orig_render"
for d in (FIG_DIR, PDF_DIR, PNG_DIR, TMP_RENDER):
    d.mkdir(parents=True, exist_ok=True)

matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42

SRC = {
    1: ("m01", "make_fig1"),
    2: ("m04", "build_fig2"),
    3: ("m04", "build_fig3"),
    4: ("m01", "make_fig4"),
    5: ("m04", "build_fig5"),
    6: ("m02", "make_fig6"),
    7: ("m10", "build_upgraded_fig7"),
    8: ("m04", "build_fig8"),
}

PATH_SWAPS = [
    (r"/home/user/redraw/work", str(HERE).replace("\\", "/")),
    (r"/mnt/user-data/uploads/HN00222960/outputs", "D:/HN00222960/outputs"),
    (r"/mnt/user-data/uploads/HN00222960", "D:/HN00222960"),
    (r"/home/user/redraw/out/_orig_render", str(TMP_RENDER).replace("\\", "/")),
]

targets = [int(a) for a in sys.argv[1:]] or list(range(1, 9))
audit = {}

for n in targets:
    modname, fn = SRC[n]
    cfg = CONFIG.get(n, {})
    src = (HERE / f"{modname}.py").read_text(encoding="utf-8")
    for a, b in cfg.get("edits", []):
        assert a in src, f"Fig{n}: edit anchor not found:\n{a[:120]}"
        src = src.replace(a, b)
    for old_p, new_p in PATH_SWAPS:
        src = src.replace(old_p, new_p)

    pm = f"_v4_{modname}_f{n}"
    pm_path = HERE / f"{pm}.py"
    pm_path.write_text(src, encoding="utf-8")
    importlib.invalidate_caches()
    if pm in sys.modules:
        del sys.modules[pm]
    mod = importlib.import_module(pm)

    def patched_finalize(fig, out_prefix, formats=("png", "pdf"), dpi=300, pad_inches=0.04, close=True, _n=n, _cfg=cfg):
        pre = _cfg.get("pre")
        if pre:
            pre(fig)
        jc.compact(fig, _cfg.get("height", 8.0), title_edits=_cfg.get("titles"), **_cfg.get("kw", {}))
        if _cfg.get("letters", False):
            jc.place_panel_letters(fig)
        else:
            for t in getattr(fig, "_jcsm_letters", []):
                t.set_visible(True)
        post = _cfg.get("post")
        if post:
            post(fig)

        pdf_out = PDF_DIR / f"Fig{_n}.pdf"
        png_out = PNG_DIR / f"Fig{_n}.png"
        eps_out = FIG_DIR / f"Fig{_n}.eps"
        tif_out = FIG_DIR / f"Fig{_n}.tif"

        fig.savefig(pdf_out, facecolor="white")
        fig.savefig(png_out, dpi=300, facecolor="white")
        fig.savefig(eps_out, facecolor="white")

        # 600-dpi RGB LZW TIFF at exact 174 mm print width
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=600, facecolor="white")
        buf.seek(0)
        im = Image.open(buf).convert("RGB")
        im.save(tif_out, format="TIFF", compression="tiff_lzw", dpi=(600, 600))

        fig.canvas.draw()
        small = sorted({
            (round(t.get_fontsize(), 1), t.get_text()[:30])
            for t in fig.findobj(Text)
            if t.get_text() and t.get_visible() and t.get_fontsize() < 7.95
        })
        audit[_n] = dict(
            small_text=small,
            size_in=[round(x, 2) for x in fig.get_size_inches()],
            tif_px=list(im.size),
            font_sizes_pt=jc.font_audit(fig),
        )

        p = Path(out_prefix)
        p.parent.mkdir(parents=True, exist_ok=True)
        for ext in formats:
            src_f = pdf_out if ext.endswith("pdf") else png_out
            Path(str(p.with_suffix("")) + "." + ext.lstrip(".")).write_bytes(src_f.read_bytes())

        if close:
            plt.close(fig)
        return [pdf_out]

    mod.finalize_figure = patched_finalize
    getattr(mod, fn)()
    pm_path.unlink(missing_ok=True)
    print(f"Rendered Fig{n}:", audit.get(n))

(FIG_DIR / "font_audit_v4.json").write_text(json.dumps(audit, indent=2), encoding="utf-8")
print("Saved font_audit_v4.json")
