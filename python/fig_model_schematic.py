# Candidate model figure, schematic type (for comparison with the causal loop diagram in sd_diagram.py; 25 Nov 2026).
# Shows the micro-level rule of the model in the style of adaptive-network schematics (rewiring drawings such as
# Gross et al. 2006), using the rule of 30_model.tex, lines 103-112: each encounter comes from the neighbors (psi),
# the neighbors of neighbors (xi) or the rest of the population; within the group the partner is chosen by risk
# perception with probability omega, else at random; selective agents always choose by risk perception during an
# outbreak; among neighbors this picks the most dissimilar agent first (the encounter can end a tie), elsewhere the most
# similar (the encounter can create a tie). Utility decides whether a tie is cut (unilaterally) or formed (both agree).
# The example network and risk-perception values are illustrative, not simulated.
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Circle

NAVY, GREY, GREEN, LIGHT = "#1b2a4a", "#8a8a8a", "#2e8b57", "#c9c9c9"
CMAP = LinearSegmentedColormap.from_list("risk", ["#f3f6fb", "#9fb7d9", "#1f3f73"])
# key: (x, y, risk perception, group)
NODES = {
    "i":  (0.00, 0.00, 0.80, "focal"),
    "Na": (0.05, 1.00, 0.75, "nb"), "Nb": (-1.05, 0.05, 0.15, "nb"), "Nc": (0.35, -0.95, 0.55, "nb"), "Nd": (0.95, 0.35, 0.30, "nb"),
    "Sa": (-1.15, 1.00, 0.85, "nb2"), "Sb": (-1.35, -1.05, 0.10, "nb2"), "Sc": (1.20, -1.15, 0.45, "nb2"),
    "Ra": (2.55, 0.85, 0.90, "rest"), "Rb": (2.55, -0.05, 0.20, "rest"), "Rc": (2.55, -0.95, 0.50, "rest"),
}
TIES = [("i", "Na"), ("i", "Nb"), ("i", "Nc"), ("i", "Nd"), ("Na", "Nd"), ("Na", "Sa"), ("Nb", "Sb"), ("Nc", "Sc")]
# per panel: encounters (partner), tie cut, tie formed
PANELS = {
    "random":    {"enc": ["Nc", "Rb"], "cut": ("i", "Nc"), "new": ("i", "Rb")},
    "selective": {"enc": ["Nb", "Sa"], "cut": ("i", "Nb"), "new": ("i", "Sa")},
}
R_NODE = 0.17


def _xy(k):
    return np.array(NODES[k][:2])


def _edge(ax, a, b, **kw):
    p, q = _xy(a), _xy(b); d = (q - p) / np.linalg.norm(q - p)
    p, q = p + d * R_NODE, q - d * R_NODE
    ax.plot([p[0], q[0]], [p[1], q[1]], solid_capstyle="round", **kw)
    return p, q


def _network(ax, panel=None, fs=6):
    cut, new = (PANELS[panel]["cut"], PANELS[panel]["new"]) if panel else (None, None)
    for a, b in TIES:
        if (a, b) == cut:
            p, q = _edge(ax, a, b, color=LIGHT, lw=1.0, ls=(0, (2.2, 1.6)), zorder=1)
            m = (p + q) / 2
            ax.text(m[0], m[1], "\u00d7", ha="center", va="center", fontsize=fs + 3, color="#b23a3a", fontweight="bold", zorder=4)
        else:
            _edge(ax, a, b, color=GREY, lw=1.0, zorder=1)
    if new:
        _edge(ax, *new, color=GREEN, lw=2.0, zorder=2)
    if panel:
        for k in PANELS[panel]["enc"]:
            p, q = _xy("i"), _xy(k); d = (q - p) / np.linalg.norm(q - p); nrm = np.array([-d[1], d[0]])
            off = 0.13 * nrm
            ax.add_patch(FancyArrowPatch(p + d * (R_NODE + 0.03) + off, q - d * (R_NODE + 0.05) + off,
                                         arrowstyle="-|>", mutation_scale=6, lw=0.8, ls=(0, (1, 1.2)), color=NAVY,
                                         connectionstyle="arc3,rad=0", zorder=3))
    for k, (x, y, r, g) in NODES.items():
        ax.add_patch(Circle((x, y), R_NODE, fc=CMAP(r), ec=NAVY, lw=1.1 if k == "i" else 0.7, zorder=5))
    ax.text(0, 0, "$i$", ha="center", va="center", fontsize=fs + 0.5, color="white", zorder=6)


def draw(out_base, width_mm=140, fs=6):
    """Two panels: (a) the groups an agent meets; (b) choice by risk perception. Random choice is left to the caption."""
    mpl.rcParams.update({"font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans"})
    xl = {None: (-1.80, 1.60), "selective": (-2.90, 1.42)}            # data widths of the two panels
    ylo, yhi = -1.45, 1.60
    tot = sum(b - a for a, b in xl.values())
    unit = 0.98 * width_mm / tot                                     # mm per data unit when both panels fill the width
    ax_h = unit * (yhi - ylo); top_mm, bot_mm = 7.0, 7.5              # room for titles and the legend
    H_mm = ax_h + top_mm + bot_mm
    W = width_mm / 25.4; H = H_mm / 25.4
    fig = plt.figure(figsize=(W, H))
    titles = [("a", "Whom agent $i$ can meet", None),
              ("b", "Choice by risk perception", "selective")]
    axes = []
    x0 = 0.01
    for j, (letter, t, panel) in enumerate(titles):
        wfrac = 0.98 * (xl[panel][1] - xl[panel][0]) / tot             # axes width proportional to data width: same scale
        ax = fig.add_axes([x0, bot_mm / H_mm, wfrac, ax_h / H_mm]); axes.append(ax)
        ax.set_xlim(*xl[panel]); ax.set_ylim(ylo, yhi); ax.set_aspect("equal"); ax.axis("off")
        ax.set_anchor("W")   # both panels span 4.7 units: same scale
        fig.text(x0 + 0.005, 0.975, letter, fontsize=fs + 1.5, fontweight="bold", color=NAVY, va="top")
        fig.text(x0 + 0.03, 0.975, t, fontsize=fs + 1, fontweight="bold", color=NAVY, va="top")
        x0 += wfrac
    ax = axes[0]
    keep = {k for k, v in NODES.items() if v[3] != "rest"}   # the rest of the population is named in the caption
    saved = dict(NODES)
    try:
        for k in list(NODES):
            if k not in keep: NODES.pop(k)
        _network(ax, None, fs)
    finally:
        NODES.clear(); NODES.update(saved)
    ax.add_patch(Circle((0, 0), 1.30, fc="none", ec=NAVY, lw=0.6, ls=(0, (3, 2)), zorder=0))
    ax.text(0.0, -1.36, "neighbors ($\\psi$)", ha="center", va="top", fontsize=fs - 0.5, color=NAVY)
    ax.text(-1.72, 1.55, "neighbors of\nneighbors ($\\xi$)", ha="left", va="top", fontsize=fs - 0.5, color=NAVY, linespacing=1.0)
    ax = axes[1]
    keep = {k for k, v in NODES.items() if v[3] != "rest"}
    saved = dict(NODES)
    try:
        for k in list(NODES):
            if k not in keep: NODES.pop(k)
        _network(ax, "selective", fs)
    finally:
        NODES.clear(); NODES.update(saved)
    ax.text(-1.42, -0.12, "most dissimilar\nneighbor first", ha="right", va="top", fontsize=fs - 0.5, color="#b23a3a", linespacing=1.0)
    ax.text(-1.42, 1.00, "most similar\nnon-neighbor first", ha="right", va="center", fontsize=fs - 0.5, color=GREEN, linespacing=1.0)
    lg = fig.add_axes([0.0, 0.0, 1.0, bot_mm / H_mm]); lg.set_xlim(0, 100); lg.set_ylim(0, 10); lg.axis("off")
    lg.text(1.6, 5.0, "risk perception:", ha="left", va="center", fontsize=fs - 0.5, color=NAVY)
    lg.text(14.8, 5.0, "low", ha="left", va="center", fontsize=fs - 0.5, color=NAVY)
    for k, v in enumerate(np.linspace(0.05, 0.95, 5)):
        lg.add_patch(Circle((19.5 + k * 2.4, 5.0), 0.95, fc=CMAP(v), ec=NAVY, lw=0.6))
    lg.text(30.8, 5.0, "high", ha="left", va="center", fontsize=fs - 0.5, color=NAVY)
    items = [("tie", dict(color=GREY, lw=1.0)), ("encounter", dict(color=NAVY, lw=0.8, ls=(0, (1, 1.2)))),
             ("tie cut", dict(color=LIGHT, lw=1.0, ls=(0, (2.2, 1.6)))), ("new tie", dict(color=GREEN, lw=2.0))]
    x0 = 44
    for lab, kw in items:
        lg.plot([x0, x0 + 4], [5.0, 5.0], **kw)
        if lab == "tie cut":
            lg.text(x0 + 2, 5.0, "\u00d7", ha="center", va="center", fontsize=fs + 2, color="#b23a3a", fontweight="bold")
        lg.text(x0 + 5, 5.0, lab, ha="left", va="center", fontsize=fs - 0.5, color=NAVY); x0 += 13
    with mpl.rc_context({"savefig.bbox": "standard", "pdf.fonttype": 42}):   # exact width; TrueType fonts in the PDF
        for ext in ("pdf", "png"):
            fig.savefig(f"{out_base}.{ext}", dpi=400 if ext == "png" else None)
    return fig


if __name__ == "__main__":   # A34: run by the target export_fig_model_schematic (R/18_model_figures.R)
    import sys
    if len(sys.argv) != 2:
        sys.exit("usage: python fig_model_schematic.py <output base, e.g. plots/print/fig_model_schematic>")
    draw(sys.argv[1])
