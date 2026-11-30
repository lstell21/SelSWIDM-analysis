# Draft of a system dynamics diagram (causal loop diagram) of the SelCoR model, as a candidate Figure 1.
# Conventions after Sterman (2000): variables as words, arrows from cause to
# effect, link polarity + (same direction) or - (opposite direction), loops labelled R (reinforcing, even number of
# negative links) or B (balancing, odd number). Parameters that no loop changes are set in grey.
# The loop polarities are checked in code (check_loops) against the edge list before drawing.
import itertools
import networkx as nx
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

W, H = 7.48, 4.35                       # layout frame (inches at 190 mm); draw() scales it to width_mm (140 mm = text width)
NAVY, GREY, RED, BLUE = "#1f2d4d", "#7a7a7a", "#c0392b", "#1f5fa6"
MUTED, MUTED_BLUE, MUTED_RED = "#8a93a6", "#8fa9cc", "#d9a39c"   # muted elements
EMPHASIS_LOOPS = ("R2", "B4")   # with emphasis="selective": the loops through tie changes chosen by risk perception, where the conditions differ
EMPHASIS_EXTRA_EDGES = [("formed", "choice")]   # new ties chosen by risk perception belong to the same mechanism
REGION_FILL = {"disease": "#f3f5f8", "behavior": "#f7f4ef", "network": "#eef4f1"}

PROPOSED = {("lowrisk", "transmission"), ("bridges", "transmission")}   # links we propose and did not show: drawn dashed

NODES = {   # key: (x, y, label, kind)
    "infected":     (0.95, 3.15, "Infected\nagents", "endo"),
    "transmission": (1.45, 1.40, "Transmission", "endo"),
    "susceptible":  (0.50, 0.50, "Susceptible\nagents", "muted"),   # standard SIR depletion, drawn muted
    "gamma":        (1.80, 0.42, "Infectivity ($\\gamma$)", "exo"),
    "perceived":    (3.05, 3.20, "Perceived\ninfection risk", "endo"),
    "r":            (3.05, 3.78, "Risk perception ($r_i$)", "exo"),
    "dissolved":    (4.40, 3.20, "Ties\ndissolved", "endo"),
    "contacts":     (3.02, 1.95, "Ties per agent", "endo"),
    "formed":       (4.62, 1.95, "Ties\nformed", "endo"),
    "choice":       (5.80, 3.20, "Tie changes chosen\nby risk perception", "endo"),
    "s":            (5.80, 3.80, "Selective contact reduction ($s$)", "exo"),
    "omega":        (6.58, 2.62, "Likelihood of choosing\nby risk perception ($\\omega$)", "exo"),
    "homophily":    (5.80, 1.95, "Health behavior\nhomophily ($H_G$)", "endo"),
    "lowrisk":      (5.15, 0.98, "Ties among agents with\nlow risk perception", "endo"),
    "bridges":      (6.70, 1.05, "Ties between\nagents who differ\nin risk perception", "endo"),
}

EDGES = [   # (from, to, polarity, curvature)
    ("infected", "transmission", "+", 0.30), ("transmission", "infected", "+", 0.30),
    
    ("gamma", "transmission", "+", 0.0),
    ("infected", "perceived", "+", -0.12), ("r", "perceived", "+", 0.0),
    ("perceived", "dissolved", "+", 0.0), ("dissolved", "contacts", "-", 0.0),
    ("contacts", "transmission", "+", 0.0),
    ("susceptible", "transmission", "+", -0.5), ("transmission", "susceptible", "-", -0.5),
    ("contacts", "formed", "-", 0.28), ("formed", "contacts", "+", 0.28),
    ("dissolved", "choice", "+", 0.0), ("formed", "choice", "+", 0.20),
    ("s", "choice", "+", 0.0), ("omega", "choice", "+", 0.0),
    ("choice", "homophily", "+", 0.0),
    ("homophily", "lowrisk", "+", 0.0), ("homophily", "bridges", "-", 0.0),
    ("lowrisk", "transmission", "+", -0.03), ("bridges", "transmission", "+", -0.30),
]

LOOPS = [   # (x, y, id, name, member nodes in order)
    (0.975, 0.93, "B1", "depletion", ["transmission", "susceptible"]),
    (0.60, 2.32, "R1", "contagion", ["infected", "transmission"]),
    (2.15, 2.62, "B2", "contact\nreduction", ["infected", "perceived", "dissolved", "contacts", "transmission"]),
    (3.84, 1.42, "B3", "tie\nreplacement", ["contacts", "formed"]),
    (3.30, 0.80, "R2", "low-risk clusters", ["infected", "perceived", "dissolved", "choice", "homophily", "lowrisk", "transmission"]),
    (6.62, 1.72, "B4", "separated\ngroups", ["infected", "perceived", "dissolved", "choice", "homophily", "bridges", "transmission"]),
]

SIDE = {("dissolved", "contacts"): -1, ("gamma", "transmission"): -1}   # polarity sign right of travel where the left side is crowded
SIGN_POS = {("formed", "contacts"): 0.45, ("gamma", "transmission"): 0.5}   # position of the sign along the arrow where the default (near the head) is crowded
SIGN_OFF, SIGN_OFF_EXO = 0.085, 0.12   # distance of the sign from its arrow (parameter arrows are short and the sign sits near the head)

REGIONS = [("disease", 0.05, 2.30, "Disease dynamics"), ("behavior", 2.38, 4.95, "Contact behavior"),
           ("network", 5.03, 7.43, "Network composition")]


def check_loops():
    """Every labelled loop is a cycle of the edge list with the polarity its letter claims."""
    sign = {(a, b): p for a, b, p, _ in EDGES}
    for _, _, lid, _, members in LOOPS:
        cyc = list(zip(members, members[1:] + members[:1]))
        assert all(e in sign for e in cyc), (lid, [e for e in cyc if e not in sign])
        neg = sum(sign[e] == "-" for e in cyc)
        kind = "B" if neg % 2 else "R"
        assert lid.startswith(kind), (lid, neg)
    g = nx.DiGraph([(a, b) for a, b, _, _ in EDGES])
    return len(list(nx.simple_cycles(g)))


def _bezier(p0, p2, rad, t):
    p0, p2 = np.asarray(p0), np.asarray(p2)
    mid = (p0 + p2) / 2; d = p2 - p0
    c = mid + rad * np.array([d[1], -d[0]])
    return (1 - t) ** 2 * p0 + 2 * (1 - t) * t * c + t ** 2 * p2, c


def draw(out_base, sizes=(7, 6.5, 6), width_mm=140, emphasis="selective"):   # Leonard, 25 Nov: variant 2
    """emphasis="b1": only the depletion loop B1 is muted; "selective": every loop that both conditions share is muted
    and only EMPHASIS_LOOPS keep full colour."""
    base, mid, small = sizes
    n_cycles = check_loops()
    if emphasis == "selective":
        hi_edges = set(EMPHASIS_EXTRA_EDGES)
        for _, _, lid, _, members in LOOPS:
            if lid in EMPHASIS_LOOPS:
                hi_edges |= set(zip(members, members[1:] + members[:1]))
        hi_nodes = {n for e in hi_edges for n in e}
        node_kind = {k: (v[3] if v[3] == "exo" or k in hi_nodes else "muted") for k, v in NODES.items()}
        edge_muted = lambda a, b: (a, b) not in hi_edges
        loop_muted = lambda lid, members: lid not in EMPHASIS_LOOPS
    else:
        node_kind = {k: v[3] for k, v in NODES.items()}
        edge_muted = lambda a, b: "muted" in (NODES[a][3], NODES[b][3])
        loop_muted = lambda lid, members: any(NODES[m][3] == "muted" for m in members)
    fig = plt.figure(figsize=(width_mm / 25.4, width_mm / 25.4 * H / W))   # layout frame stays W x H
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.set_aspect("equal"); ax.axis("off")
    for key, x0, x1, title in REGIONS:
        ax.add_patch(FancyBboxPatch((x0, 0.08), x1 - x0, 3.92, boxstyle="round,pad=0,rounding_size=0.08",
                                    fc=REGION_FILL[key], ec="none", zorder=0))
        ax.text(x0 + 0.10, 4.20, title, ha="left", va="center", fontsize=base, fontweight="bold", color=NAVY)
    txt = {}
    for k, (x, y, lab, _) in NODES.items():
        kind = node_kind[k]
        t = ax.text(x, y, lab, ha="center", va="center", fontsize=mid if kind == "exo" else base,
                    color={"endo": NAVY, "muted": MUTED}.get(kind, GREY), style="italic" if kind == "exo" else "normal",
                    linespacing=1.1, zorder=3,
                    bbox=dict(boxstyle="round,pad=0.18", fc="none", ec="none"))
        txt[k] = t
    fig.canvas.draw()
    from matplotlib.path import Path
    rend = fig.canvas.get_renderer(); inv = ax.transData.inverted()
    def box(k):
        bb = txt[k].get_window_extent(rend).expanded(1.06, 1.18)
        return inv.transform([[bb.x0, bb.y0], [bb.x1, bb.y1]])
    inside = lambda p, bb: bb[0][0] <= p[0] <= bb[1][0] and bb[0][1] <= p[1] <= bb[1][1]
    for a, b, pol, rad in EDGES:
        exo = NODES[a][3] == "exo"
        ts = np.linspace(0, 1, 500)
        pts = np.array([_bezier(NODES[a][:2], NODES[b][:2], rad, t)[0] for t in ts])
        ba, bb_ = box(a), box(b)
        i0_ = next(i for i, p in enumerate(pts) if not inside(p, ba))
        i1_ = max(i for i, p in enumerate(pts) if not inside(p, bb_))
        seg = pts[i0_:i1_ + 1]
        muted = edge_muted(a, b)
        col = GREY if exo else (MUTED if muted else NAVY)
        ls = (0, (3.2, 1.8)) if (a, b) in PROPOSED else "solid"
        ax.add_patch(FancyArrowPatch(path=Path(seg), arrowstyle="-|>", mutation_scale=7, lw=0.8, color=col, linestyle=ls,
                                     zorder=2))
        n_ = len(seg)
        i_s = int(n_ * SIGN_POS.get((a, b), 0.80 if n_ > 120 else 0.62))
        d = seg[min(i_s + 3, n_ - 1)] - seg[max(i_s - 3, 0)]; d = d / (np.linalg.norm(d) + 1e-9)
        q = seg[i_s] + np.array([-d[1], d[0]]) * (SIGN_OFF_EXO if exo else SIGN_OFF) * SIDE.get((a, b), 1)
        ax.text(q[0], q[1], "+" if pol == "+" else "\u2212", ha="center", va="center", fontsize=mid,
                fontweight="bold", color=col, zorder=4)
    for x, y, lid, name, members in LOOPS:
        col = RED if lid.startswith("R") else BLUE
        if loop_muted(lid, members):
            col = MUTED_RED if lid.startswith("R") else MUTED_BLUE
        ax.text(x, y + 0.07, "\u21bb " + lid, ha="center", va="bottom", fontsize=mid, fontweight="bold", color=col, zorder=4)
        ax.text(x, y + 0.03, name, ha="center", va="top", fontsize=small, color=col, linespacing=1.0, zorder=4)
    kx, ky = 5.95, 0.30   # key: model rule or result (solid), proposed link (dashed, as PROPOSED)
    for dy, ls, label in ((0.13, "solid", "model rule or result"), (0.0, (0, (3.2, 1.8)), "proposed link")):
        ax.plot([kx, kx + 0.30], [ky + dy, ky + dy], color=NAVY, lw=0.8, linestyle=ls, zorder=4)
        ax.text(kx + 0.36, ky + dy, label, ha="left", va="center", fontsize=small, color=NAVY, zorder=4)
    with mpl.rc_context({"savefig.bbox": "standard", "pdf.fonttype": 42}):   # exact width; TrueType fonts in the PDF
        for ext in ("pdf", "png"):
            fig.savefig(f"{out_base}.{ext}", dpi=400 if ext == "png" else None)
    return fig, n_cycles


if __name__ == "__main__":   # A34: run by the target export_fig_model_cld (R/18_model_figures.R)
    import sys
    if len(sys.argv) != 2:
        sys.exit("usage: python fig_model_cld.py <output base, e.g. plots/print/fig_model_cld>")
    try:
        n_cycles = check_loops()
    except AssertionError as e:
        sys.exit(f"fig_model_cld.py: a loop's polarity does not match its label: {e}")
    draw(sys.argv[1])
    print(f"loop check: {n_cycles} cycles in the edge list, {len(LOOPS)} labelled loops, polarities as labelled")
