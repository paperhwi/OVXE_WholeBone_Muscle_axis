"""Redraw main Figs 1-8 at JCSM final size by re-running the original plotting code
and re-laying it out with jcsm_compact.compact(). Usage: python run_redraw.py 2 3 ...
"""
import sys, importlib, json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, str(Path(__file__).parent))
import jcsm_compact_v3 as jc
from matplotlib.text import Text
import os
CONFIG = __import__(os.environ.get("JCSM_CFG", "fig_configs")).CONFIG

OUT = Path(os.environ.get("JCSM_OUT", "/home/user/redraw/out")); OUT.mkdir(parents=True, exist_ok=True)
SRC = {1: ("m01", "make_fig1"), 2: ("m04", "build_fig2"), 3: ("m04", "build_fig3"), 4: ("m01", "make_fig4"),
       5: ("m04", "build_fig5"), 6: ("m02", "make_fig6"), 7: ("m10", "build_upgraded_fig7"), 8: ("m04", "build_fig8")}
audit = {}
for n in [int(a) for a in sys.argv[1:]] or range(1, 9):
    modname, fn = SRC[n]
    cfg = CONFIG.get(n, {})
    src = Path(f"{modname}.py").read_text()
    for a, b in cfg.get("edits", []):
        assert a in src, f"Fig{n}: edit anchor not found: {a[:60]}"
        src = src.replace(a, b)
    pm = f"_{modname}_f{n}"
    Path(f"{pm}.py").write_text(src)
    importlib.invalidate_caches()
    mod = importlib.import_module(pm)
    def patched_finalize(fig, out_prefix, formats=("png", "pdf"), dpi=300, pad_inches=0.04, close=True, _n=n, _cfg=cfg):
        pre = _cfg.get("pre")
        if pre: pre(fig)
        jc.compact(fig, _cfg.get("height", 8.0), title_edits=_cfg.get("titles"), **_cfg.get("kw", {}))
        if _cfg.get("letters", False): jc.place_panel_letters(fig)
        else:
            for t in getattr(fig, "_jcsm_letters", []): t.set_visible(True)
        post = _cfg.get("post")
        if post: post(fig)
        base = OUT / f"Fig{_n}"
        fig.savefig(base.with_suffix(".pdf"), facecolor="white")
        fig.savefig(base.with_suffix(".png"), dpi=200, facecolor="white")
        fig.canvas.draw()
        small = sorted({(round(t.get_fontsize(), 1), t.get_text()[:30]) for t in fig.findobj(Text) if t.get_text() and t.get_visible() and t.get_fontsize() < 7.95})
        audit[_n] = dict(small_text=small, size_in=[round(x, 2) for x in fig.get_size_inches()], font_sizes_pt=jc.font_audit(fig))
        # keep original-name copies so downstream copy calls inside legacy code succeed
        p = Path(out_prefix); p.parent.mkdir(parents=True, exist_ok=True)
        for ext in formats:
            Path(str(p.with_suffix("")) + "." + ext.lstrip(".")).write_bytes(base.with_suffix(".pdf" if ext.endswith("pdf") else ".png").read_bytes())
        if close: plt.close(fig)
        return [base.with_suffix(".pdf")]
    mod.finalize_figure = patched_finalize
    getattr(mod, fn)()
    print(n, audit.get(n))
prev = OUT / "font_audit.json"
old = json.loads(prev.read_text()) if prev.exists() else {}
old.update({str(k): v for k, v in audit.items()}); prev.write_text(json.dumps(old, indent=1))
