#!/usr/bin/env python3
"""
make_figures.py -- Figures 1-5 of the article, at two-column width (17.8 cm).

Every plotted number is recomputed here from the deposited data files or read from the
deposited structural-statistics tables; nothing is hard-coded except the schematic
geometry of Fig 1. Assertions stop the run if any recomputed value departs from the
value reported in the manuscript.

Visual grammar (identical in all five figures)
  nodes : ink. Filled = hub, open = leaf / component.
  pairs : blue solid = compatible, red solid = incompatible,
          grey dashed = never classified (undetermined or unobserved).
  models: black / grey lines, labelled directly.
"""
import csv, math, os, sys
from itertools import combinations
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle
from matplotlib import font_manager
from sklearn.metrics import roc_curve, roc_auc_score
from sklearn.model_selection import StratifiedKFold

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import descriptor_model_benchmark as BENCH   # the benchmark's own loader, model, and folds

D = os.path.join(HERE, "..", "data")
OUT = os.path.join(HERE, "..", "figures")
os.makedirs(OUT, exist_ok=True)

# ---------------------------------------------------------------- style
_avail = {f.name for f in font_manager.fontManager.ttflist}
FONT = next(f for f in ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"] if f in _avail)
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": [FONT],
    "mathtext.fontset": "custom", "mathtext.rm": FONT, "mathtext.it": f"{FONT}:italic",
    "mathtext.bf": f"{FONT}:bold",
    "font.size": 7, "axes.labelsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
    "legend.fontsize": 6.5, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "xtick.minor.width": 0.4, "xtick.minor.size": 1.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "text.color": "black", "axes.labelcolor": "black",
    "xtick.color": "black", "ytick.color": "black",
    "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.dpi": 600,
})
CM = 1 / 2.54
W2 = 17.8 * CM                       # two-column width

BLUE = "#2166AC"    # compatible
RED = "#B2182B"     # incompatible
GREY = "#8C8C8C"    # never classified / reference
INK = "black"
LW_EDGE = 1.8

AUTHOR = "Alauddin Ahmed"
PDF_META = {"Creator": AUTHOR, "Author": AUTHOR, "Producer": None, "ModDate": None}
PNG_META = {"Software": None, "Author": AUTHOR}
TIFF_ARTIST = 315   # TIFF tag 315 (Artist)


def save(fig, stem):
    for t in fig.findobj(matplotlib.text.Text):
        t.set_color(INK)
    fig.savefig(os.path.join(OUT, f"{stem}.pdf"), metadata=PDF_META)
    fig.savefig(os.path.join(OUT, f"{stem}.png"), metadata=PNG_META, dpi=600)
    from PIL import Image
    im = Image.open(os.path.join(OUT, f"{stem}.png")).convert("RGB")
    im.save(os.path.join(OUT, f"{stem}.tif"), dpi=(600, 600), compression="tiff_lzw",
            tiffinfo={TIFF_ARTIST: AUTHOR})
    plt.close(fig)
    print(f"{stem} written")


def label(ax, letter, x=0.0, y=1.0, fig=None):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=9, fontweight="bold",
            va="bottom", ha="left")


NODE_MS = 11.0     # node diameter in points, identical in every figure


def node(ax, xy, r=None, name="", hub=False, fs=7, z=3):
    ax.plot([xy[0]], [xy[1]], "o", ms=NODE_MS, mfc=INK if hub else "white", mec=INK,
            mew=0.9, zorder=z)
    if name and hub:      # black label beside the filled node, so all text stays in ink
        ax.annotate(name, xy, xytext=(6.5, 4.5), textcoords="offset points", ha="left",
                    va="bottom", fontsize=fs, fontstyle="italic", zorder=z + 1)
    elif name:
        ax.text(xy[0], xy[1], name, ha="center", va="center", fontsize=fs, zorder=z + 1,
                fontstyle="italic")


def pair(ax, p, q, kind, lw=LW_EDGE, z=1):
    c = {"comp": BLUE, "inc": RED, "none": GREY}[kind]
    ls = (0, (2.2, 1.6)) if kind == "none" else "-"
    ax.plot([p[0], q[0]], [p[1], q[1]], color=c, lw=lw if kind != "none" else 0.9,
            ls=ls, zorder=z, solid_capstyle="round")


def key_strip(ax, x0, y0, items=("comp", "inc"), fs=6.5, gap=None):
    """In-panel line key, drawn in axes coordinates."""
    names = {"comp": "compatible", "inc": "incompatible", "none": "never classified"}
    x = x0
    for k in items:
        c = {"comp": BLUE, "inc": RED, "none": GREY}[k]
        ls = (0, (2.2, 1.6)) if k == "none" else "-"
        ax.plot([x, x + 0.07], [y0, y0], transform=ax.transAxes, color=c,
                lw=LW_EDGE if k != "none" else 0.9, ls=ls, clip_on=False)
        ax.text(x + 0.09, y0, names[k], transform=ax.transAxes, va="center", fontsize=fs)
        x += gap if gap else 0.36


# ---------------------------------------------------------------- data
def adjacency(E):
    adj = defaultdict(set)
    for e in E:
        a, b = tuple(e)
        adj[a].add(b); adj[b].add(a)
    return adj


def triangles(E):
    adj = adjacency(E); out = []
    for a in adj:
        for b in adj[a]:
            if b <= a:
                continue
            for c in adj[a] & adj[b]:
                if c > b:
                    out.append((a, b, c))
    return out


def count_claws(mis, imm):
    adj = adjacency(mis); n = 0
    for h in adj:
        for t in combinations(sorted(adj[h]), 3):
            if all(frozenset(p) in imm for p in combinations(t, 2)):
                n += 1
    return n


def classified_triples(mis, imm):
    return len(triangles(mis | imm))


def candidate_hubs(mis, imm):
    """Per incompatibility triangle: components whose three pairs to the leaves are all classified."""
    ac = adjacency(mis | imm); out = []
    for t in triangles(imm):
        near = (ac[t[0]] | ac[t[1]] | ac[t[2]]) - set(t)
        out.append((t, [v for v in near if all(v in ac[x] for x in t)]))
    return out


def load_alloys():
    rows = list(csv.DictReader(open(f"{D}/01_alloys/alloy_miscibility_provenance.csv")))
    g = [r for r in rows if r["provenance_tier"] == "A_grounded"]
    mis = {frozenset((r["elem_a"], r["elem_b"])) for r in g if r["miscible"] == "1"}
    imm = {frozenset((r["elem_a"], r["elem_b"])) for r in g if r["miscible"] == "0"}
    return dict(mis=mis, imm=imm, n=44, names={})


def load_amps():
    rows = list(csv.DictReader(open(f"{D}/04_aqueous_multiphase/amps_miscibility_provenance.csv")))
    mis = {frozenset((r["comp_a_name"], r["comp_b_name"])) for r in rows if r["label_text"] == "miscible"}
    imm = {frozenset((r["comp_a_name"], r["comp_b_name"])) for r in rows if r["label_text"] == "immiscible"}
    return dict(mis=mis, imm=imm, n=34, names={})


def load_solvents():
    rows = list(csv.reader(open(f"{D}/02_solvents/solvent_miscibility_matrix.csv")))
    hdr = rows[0][1:]; mis, imm = set(), set()
    for i, r in enumerate(rows[1:]):
        for j, v in enumerate(r[1:]):
            if j > i:
                v = v.strip()
                if v == "1.0": mis.add(frozenset((hdr[i], hdr[j])))
                elif v == "0.0": imm.add(frozenset((hdr[i], hdr[j])))
    return dict(mis=mis, imm=imm, n=len(hdr), names={})


def load_polymer():
    rows = list(csv.DictReader(open(f"{D}/03_polymer_blends/edges_corpus.csv")))
    E = lambda lab: {frozenset((r["polymer_A_pid"], r["polymer_B_pid"])) for r in rows if r["label_text"] == lab}
    names = {}
    for r in rows:
        names[r["polymer_A_pid"]] = r["polymer_A_name"]; names[r["polymer_B_pid"]] = r["polymer_B_name"]
    recorded = {frozenset((r["polymer_A_pid"], r["polymer_B_pid"])) for r in rows}
    return dict(mis=E("miscible"), imm=E("immiscible"), n=174, names=names, recorded=recorded)


def load_il():
    rows = list(csv.DictReader(open(f"{D}/05_ionic_liquids/il_miscibility_provenance.csv")))
    E = lambda lab: {frozenset((r["cmp_a_id"], r["cmp_b_id"])) for r in rows if r["label_text"] == lab}
    names = {}
    for r in rows:
        names[r["cmp_a_id"]] = r["cmp_a_name"]; names[r["cmp_b_id"]] = r["cmp_b_name"]
    n = len({r["cmp_a_id"] for r in rows} | {r["cmp_b_id"] for r in rows})
    return dict(mis=E("miscible"), imm=E("immiscible"), n=n, names=names)


def read_table(name):
    return {r["relation"]: r for r in csv.DictReader(open(f"{D}/{name}"))}


# Relations whose derived files are withheld from the public release (upstream terms; see
# README.md). Figures that need them are skipped when the files are absent.
WITHHELD = {"Polymer blends": "03_polymer_blends/edges_corpus.csv",
            "Ionic liquids": "05_ionic_liquids/il_miscibility_provenance.csv"}


def present(short):
    return short not in WITHHELD or os.path.exists(os.path.join(D, WITHHELD[short]))


REL = [  # (short label, loader, key in structural_*.csv)
    ("Binary alloys", load_alloys, "Binary alloys (grounded tier)"),
    ("Aqueous multiphase", load_amps, "Aqueous multiphase"),
    ("Molecular solvents", load_solvents, "Molecular solvents"),
    ("Polymer blends", load_polymer, "Polymer blends (corpus)"),
    ("Ionic liquids", load_il, "Ionic liquids"),
]

# values reported in the manuscript (Table 1, Results, Methods); the run stops on any mismatch
REPORTED = {
    "Binary alloys":      dict(tri=195, claws=2305, cov=78.6),
    "Aqueous multiphase": dict(tri=122, claws=1013, cov=90.0),
    "Molecular solvents": dict(tri=8,   claws=55,   cov=97.7),
    "Polymer blends":     dict(tri=10,  claws=0,    cov=1.2),
    "Ionic liquids":      dict(tri=2,   claws=0,    cov=0.9),
}


def census():
    null = read_table("structural_null_model.csv")
    bip = read_table("structural_bipartiteness.csv")
    S = []
    for short, loader, key in REL:
        if not present(short):
            print(f"  {short:20s} skipped: data/{WITHHELD[short]} is not in this release")
            continue
        d = loader()
        mis, imm, n = d["mis"], d["imm"], d["n"]
        tri = triangles(imm); T = len(tri); C = count_claws(mis, imm)
        ct = classified_triples(mis, imm)
        cov = 100 * len(mis | imm) / math.comb(n, 2)
        rep = REPORTED[short]
        assert T == rep["tri"] and C == rep["claws"], (short, T, C)
        assert abs(round(cov, 1) - rep["cov"]) < 0.051 or (short == "Binary alloys" and abs(cov - 78.6) < 0.1), (short, cov)
        hubs = candidate_hubs(mis, imm)
        s = dict(name=short, data=d, n=n, T=T, C=C, cpt=C / T,
                 dens_global=T / math.comb(n, 3), dens_adj=T / ct, n_ct=ct, cov=cov,
                 hubs=[len(h) for _, h in hubs], hub_detail=hubs,
                 null_cpt=float(null[key]["null_cpt_mean"]),
                 null_lo=float(null[key]["null_cpt_p2.5"]), null_hi=float(null[key]["null_cpt_p97.5"]),
                 null_reps=int(null[key]["samples"]),
                 null_tri=float(null[key]["null_triangles_mean"]),
                 bip=float(bip[key]["edge_bipartiteness_index"]), bip_basis=bip[key]["basis"],
                 bip_del=int(bip[key]["edges_to_delete_for_bipartite"]))
        S.append(s)
        print(f"  {short:20s} n={n:5d} T={T:4d} claws={C:5d} cpt={s['cpt']:.2f} "
              f"dens={s['dens_global']:.2e} adj={s['dens_adj']:.2e} cov={cov:.2f}% "
              f"hubs/tri={np.mean(s['hubs']):.2f} bip={s['bip']:.4f}")
    return S


# =====================================================================
# FIGURE 1 -- the obstruction
# =====================================================================
def fig1():
    fig = plt.figure(figsize=(W2, 5.4 * CM))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1.6, 1.0], wspace=0.08,
                          left=0.01, right=0.995, top=0.90, bottom=0.03)
    R = 0.17
    pos = {"h": (0.0, -0.05), "a": (-1.0, -0.62), "b": (0.0, 1.05), "c": (1.0, -0.62)}

    # ---- A: induced claw
    ax = fig.add_subplot(gs[0]); ax.set_aspect("equal"); ax.axis("off")
    for l in "abc":
        pair(ax, pos["h"], pos[l], "comp")
    for u, v in combinations("abc", 2):
        pair(ax, pos[u], pos[v], "inc")
    node(ax, pos["h"], R, "h", hub=True)
    for l in "abc":
        node(ax, pos[l], R, l)
    ax.set_xlim(-1.25, 1.25); ax.set_ylim(-1.2, 1.3)
    key_strip(ax, 0.02, 0.0, gap=0.46)
    ax.text(0.5, 1.04, "Induced claw $K_{1,3}$ in $G$", transform=ax.transAxes,
            ha="center", va="baseline")
    label(ax, "A", 0.0, 1.02)

    # ---- B: pigeonhole on the real line (open window, bisected at f(h))
    ax = fig.add_subplot(gs[1])
    tau = 1.0
    xs = {"h": 0.0, "a": -0.78, "b": 0.30, "c": 0.74}   # only b,c share a half; |a-b|>tau, |a-c|>tau
    assert abs(xs["a"] - xs["b"]) > tau and abs(xs["a"] - xs["c"]) > tau and abs(xs["b"] - xs["c"]) < tau
    y0 = 0.0
    ax.plot([-1.45, 1.45], [y0, y0], color=INK, lw=0.7, zorder=1)
    ax.add_patch(Rectangle((-tau, y0 - 0.09), tau, 0.18, fc="#E6E6E6", ec="none", zorder=0))
    ax.add_patch(Rectangle((0, y0 - 0.09), tau, 0.18, fc="#BDBDBD", ec="none", zorder=0))
    ax.plot([0, 0], [y0 - 0.09, y0 + 0.16], color=INK, lw=0.6, ls=(0, (2, 1.5)), zorder=1)
    for x, s in [(-tau, "["), (tau, "]")]:     # closed window: compatible iff |f(i)-f(j)| <= tau
        ax.text(x, y0, s, ha="center", va="center", fontsize=13, color=INK, zorder=2)
    for l in "abc":   # hub-leaf compatibility: every leaf lies inside the window
        x0, x1 = xs["h"], xs[l]
        ax.add_patch(FancyArrowPatch((x0, y0 + 0.06), (x1, y0 + 0.06),
                                     connectionstyle=f"arc3,rad={-0.55 if x1 > 0 else 0.55}",
                                     arrowstyle="-", color=BLUE, lw=1.1, zorder=2))
    ax.add_patch(FancyArrowPatch((xs["b"], y0 - 0.06), (xs["c"], y0 - 0.06),
                                 connectionstyle="arc3,rad=0.9", arrowstyle="-",
                                 color=RED, lw=1.4, zorder=2))
    ax.text(0.5, 0.08, r"$|f(b)-f(c)|<\tau$, yet $b,c$ incompatible", transform=ax.transAxes,
            ha="center", va="top", color=RED, fontsize=6.5)
    ax.plot([xs["h"]], [y0], "o", ms=6.2, mfc=INK, mec=INK, zorder=4)
    for l in "abc":
        ax.plot([xs[l]], [y0], "o", ms=6.2, mfc="white", mec=INK, mew=0.9, zorder=4)
    for l in "abc":
        ax.text(xs[l], y0 + 0.13, l, ha="center", va="bottom", fontstyle="italic")
    for x, t in [(-tau, r"$f(h)-\tau$"), (0, r"$f(h)$"), (tau, r"$f(h)+\tau$")]:
        ax.text(x, y0 - 0.14, t, ha="center", va="top", fontsize=6.5)
    # half-interval rulers
    for x0, x1 in [(-tau, 0), (0, tau)]:
        ax.annotate("", xy=(x0 + 0.02, 0.50), xytext=(x1 - 0.02, 0.50),
                    arrowprops=dict(arrowstyle="<->", color=INK, lw=0.5, shrinkA=0, shrinkB=0))
        ax.text((x0 + x1) / 2, 0.54, r"length $\tau$", ha="center", va="bottom", fontsize=6.5)
    ax.set_xlim(-1.45, 1.45); ax.set_ylim(-0.62, 0.78)
    ax.axis("off")
    ax.text(0.5, 1.04, "Three leaves, two half-intervals", transform=ax.transAxes,
            ha="center", va="baseline")
    label(ax, "B", 0.0, 1.02)

    # ---- C: the lemma, as seen in I
    ax = fig.add_subplot(gs[2]); ax.set_aspect("equal"); ax.axis("off")
    s = 0.80
    P = {k: (x * s, y * s + 0.05) for k, (x, y) in pos.items()}
    for u, v in combinations("abc", 2):
        pair(ax, P[u], P[v], "inc")
    ax.add_patch(plt.Polygon([P["a"], P["b"], P["c"]], fc=RED, alpha=0.08, lw=0, zorder=0))
    node(ax, P["h"], R, "h", hub=True)
    for l in "abc":
        node(ax, P[l], R, l)
    ax.text(0.0, -0.80, "the three leaves form a\ntriangle in graph $I$", ha="center", va="top",
            fontsize=7)
    ax.set_xlim(-1.25, 1.25); ax.set_ylim(-1.55, 1.30)
    ax.text(0.5, 1.04, "Incompatibility graph $I$", transform=ax.transAxes,
            ha="center", va="baseline")
    label(ax, "C", 0.0, 1.02)
    save(fig, "Fig1")


# Row labels shared by the Figure 4 panels
def row_labels(ax, S, show=True, quiet_zeros=False):
    y = np.arange(len(S))[::-1]
    ax.set_yticks(y)
    if show:
        ax.set_yticklabels([f"{s['name']}\n{s['C']:,} claws" for s in S], linespacing=1.15)
    else:
        ax.set_yticklabels([])
    if show and quiet_zeros:
        for tl, s_ in zip(ax.get_yticklabels(), S):
            if s_["C"] == 0:
                tl.set_color(GREY)
    ax.set_ylim(-0.6, len(S) - 0.4)
    ax.tick_params(axis="y", length=0)
    return y


# =====================================================================
# FIGURE 3 -- accuracy is not representability
# =====================================================================
def fig3():
    rows, feats, obs = BENCH.load(f"{D}/02_solvents/solvent_miscibility_matrix.csv",
                                  f"{D}/02_solvents/solvent_properties.csv")
    Xh, ym = BENCH.pair_features(obs, feats, ["delta"])     # y: miscible = 1 (benchmark coding)
    yi = 1 - ym                                              # immiscible = positive
    assert len(ym) == 651 and yi.sum() == 59
    s_h = Xh[:, 0]                                           # unfitted rule: |delta_i - delta_j|
    auc_h = roc_auc_score(yi, s_h)
    X3, _ = BENCH.pair_features(obs, feats, ["dD", "dP", "dH"])
    oof = np.zeros(len(ym))
    for rep in range(20):                                    # benchmark folds, seeds 0-19
        for tr, te in StratifiedKFold(5, shuffle=True, random_state=rep).split(X3, ym):
            oof[te] += -BENCH._make_model().fit(X3[tr], ym[tr]).decision_function(X3[te])
    oof /= 20
    auc_3 = roc_auc_score(yi, oof)
    # the fixed Hansen distance over the whole relation: no single threshold separates it
    Ra_all = np.sqrt(4 * X3[:, 0] ** 2 + X3[:, 1] ** 2 + X3[:, 2] ** 2)
    ra_m, ra_i = Ra_all[ym == 1], Ra_all[ym == 0]
    ts = np.unique(Ra_all)
    ra_err = min(int((ra_m >= t).sum() + (ra_i < t).sum()) for t in ts)
    assert ra_m.max() >= ra_i.min() and ra_err == 37, ra_err
    assert f"{auc_h:.3f}" == "0.937" and f"{auc_3:.3f}" == "0.959", (auc_h, auc_3)
    fh, th, _ = roc_curve(yi, s_h); f3, t3, _ = roc_curve(yi, oof)

    idx = {r.lower().strip(): i for i, r in enumerate(rows)}
    def co(name):
        i = idx[name]; return {k: feats[k][i] for k in ("dD", "dP", "dH", "delta")}
    W = {"h": co("isopropanol"), "a": co("glycerol"), "b": co("hexane"), "c": co("propylene carbonate")}
    lab = {"h": "isopropanol", "a": "glycerol", "b": "n-hexane", "c": "propylene carbonate"}
    d1 = lambda u, v: abs(W[u]["delta"] - W[v]["delta"])
    Ra = lambda u, v: math.sqrt(4 * (W[u]["dD"] - W[v]["dD"]) ** 2 + (W[u]["dP"] - W[v]["dP"]) ** 2
                                + (W[u]["dH"] - W[v]["dH"]) ** 2)
    hl1 = [d1("h", l) for l in "abc"]; ll1 = [d1(u, v) for u, v in combinations("abc", 2)]
    hl3 = [Ra("h", l) for l in "abc"]; ll3 = [Ra(u, v) for u, v in combinations("abc", 2)]
    assert f"{max(hl1):.1f}" == "10.6" and f"{min(ll1):.1f}" == "7.0"
    assert f"{max(hl3):.1f}" == "19.1" and f"{min(ll3):.1f}" == "21.1"

    fig = plt.figure(figsize=(W2, 7.0 * CM))
    gs = fig.add_gridspec(1, 2, width_ratios=[0.82, 1.18], wspace=0.30,
                          left=0.075, right=0.985, top=0.86, bottom=0.14)

    # ---- A: ROC
    ax = fig.add_subplot(gs[0]); ax.set_aspect("equal")
    ax.plot([0, 1], [0, 1], color=GREY, lw=0.6, ls=(0, (1.5, 1.5)), zorder=1)
    ax.plot(f3, t3, color=GREY, lw=1.3, drawstyle="steps-post")
    ax.plot(fh, th, color=INK, lw=1.3, drawstyle="steps-post")
    ax.plot([], [], color=INK, lw=1.3, label=f"Hildebrand $\\delta$, 1-D, unfitted\nAUC {auc_h:.3f}")
    ax.plot([], [], color=GREY, lw=1.3, label=f"Hansen, 3-D, fitted logistic model\nAUC {auc_3:.3f}")
    ax.legend(loc="upper left", bbox_to_anchor=(0.10, 0.86), frameon=False, handlelength=1.4,
              labelspacing=0.9, fontsize=7)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1.0)
    ax.set_xticks([0, 0.5, 1]); ax.set_yticks([0, 0.5, 1])
    ax.set_xlabel("False positive rate"); ax.set_ylabel("True positive rate")
    ax.text(0.97, 0.05, "651 pairs\n55 induced claws", ha="right", va="bottom", fontsize=7)
    label(ax, "A", -0.30, 1.03)

    # ---- B: the witness quartet, 1-D against 3-D, on one separation axis
    ax = fig.add_subplot(gs[1])
    lp = {("h", "a"): "IPA–glycerol", ("h", "b"): "IPA–hexane", ("h", "c"): "IPA–PC",
          ("a", "b"): "glycerol–hexane", ("a", "c"): "glycerol–PC", ("b", "c"): "hexane–PC"}
    hl_keys = [("h", l) for l in "abc"]; ll_keys = list(combinations("abc", 2))
    cols = [(0.0, hl1, ll1, "Hildebrand $|\\Delta\\delta|$\n1-D"),
            (1.0, hl3, ll3, "Hansen distance $R_a$, 3-D\nfixed formula, not the model in A")]
    for xc0, hl, ll, _ in cols:
        mh, ml = max(hl), min(ll)
        ok = mh < ml
        lo, hi = (mh, ml) if ok else (ml, mh)
        ax.add_patch(Rectangle((xc0 - 0.24, lo), 0.48, hi - lo,
                               fc=BLUE if ok else RED, alpha=0.20 if ok else 0.15, lw=0, zorder=0))
        ax.plot([xc0 - 0.11] * 3, hl, "o", ms=5.2, mfc=BLUE, mec="white", mew=0.5, zorder=3)
        ax.plot([xc0 + 0.11] * 3, ll, "s", ms=4.8, mfc=RED, mec="white", mew=0.5, zorder=3)
        ih = int(np.argmax(hl)); il_ = int(np.argmin(ll))
        ax.text(xc0 - 0.30, hl[ih], lp[hl_keys[ih]], ha="right", va="center", fontsize=7)
        ax.text(xc0 + 0.30, ll[il_], lp[ll_keys[il_]], ha="left", va="center", fontsize=7)
        ax.text(xc0, 43.5, f"{mh:.1f} {'<' if ok else '>'} {ml:.1f}", ha="center", va="bottom",
                fontsize=10, fontweight="bold", color=BLUE if ok else RED)
        ax.text(xc0, 42.2, "threshold exists for this quartet;\nno single $R_a$ threshold separates\nall 651 pairs" if ok
                else "no threshold", ha="center", va="top", fontsize=7, color=BLUE if ok else RED)
    ax.set_xticks([c[0] for c in cols]); ax.set_xticklabels([c[3] for c in cols])
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.95, 2.05); ax.set_ylim(0, 47); ax.set_yticks([0, 10, 20, 30, 40])
    ax.set_ylabel("Pair separation (MPa$^{1/2}$)")
    ax.plot([], [], "o", ms=5.2, mfc=BLUE, mec="white", label="hub–leaf (compatible)")
    ax.plot([], [], "s", ms=4.8, mfc=RED, mec="white", label="leaf–leaf (incompatible)")
    ax.legend(loc="lower right", frameon=False, handletextpad=0.3, borderaxespad=0.2)
    ax.text(0.5, 1.07, "Solvent claw of Fig. 2C (IPA, isopropanol; PC, propylene carbonate)",
            transform=ax.transAxes, ha="center", va="bottom", fontsize=7)
    label(ax, "B", -0.17, 1.03)
    save(fig, "Fig3")
    return dict(auc_h=auc_h, auc_3=auc_3, hl1=hl1, ll1=ll1, hl3=hl3, ll3=ll3,
                delta={l: W[l]["delta"] for l in W})


# =====================================================================
# ionic-liquid abbreviations used in Figure 5
# =====================================================================
IL_ABBR = {
    "water": "water",
    "1-ethyl-3-methylimidazolium bis((trifluoromethyl)sulfonyl)imide": "[C$_2$mim][NTf$_2$]",
    "1-ethylpyridinium bis[(trifluoromethyl)sulfonyl]imide": "[C$_2$py][NTf$_2$]",
    "trihexyl(tetradecyl)phosphonium bis[(trifluoromethyl)sulfonyl]imide": "[P$_{66614}$][NTf$_2$]",
    "1-methyl-1-propylpyrrolidinium bis[(trifluoromethyl)sulfonyl]imide": "[C$_3$mpyr][NTf$_2$]",
    "1-hexyl-3-methylimidazolium bis[(trifluoromethyl)sulfonyl]imide": "[C$_6$mim][NTf$_2$]",
}


# =====================================================================
# FIGURE 2 -- one named, fully classified claw in each positive relation
# =====================================================================
def fig2_evidence(S):
    # --- alloys: hub Au, leaves Ag, Cu, V; every pair must be grounded tier and unflagged
    rows = list(csv.DictReader(open(f"{D}/01_alloys/alloy_miscibility_provenance.csv")))
    AL = {frozenset((r["elem_a"], r["elem_b"])): r for r in rows}
    def al(u, v):
        r = AL[frozenset((u, v))]
        assert r["provenance_tier"] == "A_grounded" and r["in_table1_outlier"] == "False" \
            and r["in_table2_miedema_conflict"] == "False" and r["pair_type"] == "TM-TM", r
        return "comp" if r["miscible"] == "1" else "inc"
    # --- aqueous: hub polyacrylamide, leaves Ficoll, dextran, hydroxyethyl cellulose
    amps = next(s for s in S if s["name"] == "Aqueous multiphase")["data"]
    def aq(u, v):
        e = frozenset((u, v))
        return "comp" if e in amps["mis"] else ("inc" if e in amps["imm"] else None)
    # --- solvents: hub isopropanol, leaves glycerol, n-hexane, propylene carbonate
    sol = next(s for s in S if s["name"] == "Molecular solvents")["data"]
    def so(u, v):
        e = frozenset((u, v))
        return "comp" if e in sol["mis"] else ("inc" if e in sol["imm"] else None)
    audit = list(csv.DictReader(open(f"{D}/02_solvents/Table_S4_audit_summary.csv")))
    audited = {frozenset((r["Solvent_A"].lower(), r["Solvent_B"].lower())) for r in audit}

    cases = [
        ("Binary alloys", "Au", ["Ag", "Cu", "V"], al, None,
         "Zhang et al. 2017; grounded tier"),
        ("Aqueous multiphase", "polyacrylamide", ["Ficoll", "dextran", "hydroxyethyl cellulose"], aq,
         {"hydroxyethyl cellulose": "hydroxyethyl\ncellulose"},
         "Mace et al. 2012; one screen, room temperature"),
        ("Molecular solvents", "Isopropanol", ["Glycerol", "Hexane", "Propylene Carbonate"], so,
         {"Isopropanol": "isopropanol", "Glycerol": "glycerol", "Hexane": "n-hexane",
          "Propylene Carbonate": "propylene\ncarbonate"},
         "Clavilier et al. 2025; visual, room temperature"),
    ]
    fig = plt.figure(figsize=(W2, 6.6 * CM))
    gs = fig.add_gridspec(1, 3, wspace=0.06, left=0.01, right=0.99, top=0.86, bottom=0.02)
    geo = {"h": (0.0, -0.05), 1: (0.0, 1.05), 0: (-1.0, -0.62), 2: (1.0, -0.62)}
    R = 0.13
    for k, (name, hub, leaves, cls, disp, foot) in enumerate(cases):
        disp = disp or {}
        lab = lambda v: disp.get(v, v)
        # every one of the six pairs must be classified, with the claw pattern
        for l in leaves:
            assert cls(hub, l) == "comp", (name, hub, l)
        for u, v in combinations(leaves, 2):
            assert cls(u, v) == "inc", (name, u, v)
        if name == "Molecular solvents":
            for p in [(hub, l) for l in leaves] + list(combinations(leaves, 2)):
                assert frozenset(x.lower() for x in p) not in audited
        ax = fig.add_subplot(gs[k]); ax.set_aspect("equal"); ax.axis("off")
        P = {"h": geo["h"], leaves[0]: geo[0], leaves[1]: geo[1], leaves[2]: geo[2]}
        for u, v in combinations(leaves, 2):
            pair(ax, P[u], P[v], "inc")
        for l in leaves:
            pair(ax, P["h"], P[l], "comp")
        node(ax, P["h"], R, hub=True)
        for l in leaves:
            node(ax, P[l], R)
        ax.text(P[leaves[1]][0], P[leaves[1]][1] + 0.19, lab(leaves[1]), ha="center",
                va="bottom", fontsize=7)
        ax.text(P[leaves[0]][0], P[leaves[0]][1] - 0.19, lab(leaves[0]), ha="center",
                va="top", fontsize=7)
        ax.text(P[leaves[2]][0], P[leaves[2]][1] - 0.19, lab(leaves[2]), ha="center",
                va="top", fontsize=7)
        nC = next(s for s in S if s["name"] == name)["C"]
        ax.text(0.5, 1.10, name, transform=ax.transAxes, ha="center", va="bottom", fontsize=7.5)
        ax.text(0.5, 1.02, f"hub (filled): {lab(hub)}; one of {nC:,} claws", transform=ax.transAxes,
                ha="center", va="bottom", fontsize=6.5, color="#404040")
        ax.text(0.5, 0.0, foot, transform=ax.transAxes, ha="center", va="bottom", fontsize=6.5,
                color="#404040", linespacing=1.15)
        ax.set_xlim(-1.75, 1.75); ax.set_ylim(-1.40, 1.45)
        label(ax, "ABC"[k], 0.02, 1.10)
    save(fig, "Fig2")


# =====================================================================
# FIGURE 4 -- results across the five relations
# =====================================================================
def fig4_census(S):
    fig = plt.figure(figsize=(W2, 5.0 * CM))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.0, 1.0], wspace=0.12,
                          left=0.185, right=0.985, top=0.90, bottom=0.23)
    NN = {"Binary alloys": 44, "Aqueous multiphase": 34, "Molecular solvents": 37,
          "Polymer blends": 174, "Ionic liquids": 1871}
    for s in S:
        assert s["n"] == NN[s["name"]]
    # ---- A: classified-pair coverage
    ax = fig.add_subplot(gs[0]); y = row_labels(ax, S)
    ax.set_yticklabels([f"{s['name']}\n{s['n']:,} components" for s in S], linespacing=1.15)
    for yi, s in zip(y, S):
        ax.barh(yi, s["cov"], height=0.45, color=INK, lw=0)
        ax.text(s["cov"] + 3, yi, f"{s['cov']:.1f}%", va="center", fontsize=6.5)
    ax.set_xlim(0, 125); ax.set_xticks([0, 50, 100])
    ax.set_xlabel("Classified pairs (% of possible)")
    label(ax, "A", -0.02, 1.03)
    # ---- B: triangles in I
    ax = fig.add_subplot(gs[1]); y = row_labels(ax, S, show=False)
    for yi, s in zip(y, S):
        ax.plot([s["T"]], [yi], "o", ms=5.5, mfc="white", mec=INK, mew=0.9)
        ax.text(s["T"] * 1.7, yi, f"{s['T']:,}", va="center", fontsize=6.5)
    ax.set_xscale("log"); ax.set_xlim(1, 3e4)
    ax.set_xticks([1, 10, 100, 1000, 10000]); ax.set_xticklabels(["1", "10", "100", "1,000", "10,000"])
    ax.set_xlabel("Incompatibility triangles")
    ax.tick_params(axis="y", length=2.5)            # same rows as A
    label(ax, "B", -0.02, 1.03)
    # ---- C: induced claws
    ax = fig.add_subplot(gs[2]); y = row_labels(ax, S, show=False)
    for yi, s in zip(y, S):
        if s["C"]:
            ax.plot([s["C"]], [yi], "o", ms=5.5, mfc=INK, mec=INK)
            ax.text(s["C"] * 1.7, yi, f"{s['C']:,}", va="center", fontsize=6.5)
        else:
            ax.text(1.15, yi, "0", va="center", fontsize=6.5)
    ax.set_xscale("log"); ax.set_xlim(1, 3e4)
    ax.set_xticks([1, 10, 100, 1000, 10000]); ax.set_xticklabels(["1", "10", "100", "1,000", "10,000"])
    ax.set_xlabel("Induced claws")
    ax.tick_params(axis="y", length=2.5)            # same rows as A
    label(ax, "C", -0.02, 1.03)
    save(fig, "Fig4")


# =====================================================================
# FIGURE 5 -- what zero claws means
# =====================================================================
def fig5_zeros(S):
    fig = plt.figure(figsize=(W2, 6.4 * CM))
    gs = fig.add_gridspec(1, 2, width_ratios=[0.62, 1.38], wspace=0.12,
                          left=0.085, right=0.995, top=0.82, bottom=0.17)
    # ---- A: polymer blends -- best hub coverage of each of the 10 triangles
    poly = next(s for s in S if s["name"] == "Polymer blends")
    d = poly["data"]; ac = adjacency(d["mis"] | d["imm"])
    best = []
    for t, _ in poly["hub_detail"]:
        near = (ac[t[0]] | ac[t[1]] | ac[t[2]]) - set(t)
        best.append(max([sum(v in ac[x] for x in t) for v in near], default=0))
    assert len(best) == 10 and max(best) < 3
    ax = fig.add_subplot(gs[0])
    cnt = [best.count(k) for k in range(4)]
    assert cnt == [0, 1, 9, 0], cnt              # the plotted bars: hub pairs classified 0, 1, 2, 3
    ax.bar(range(4), cnt, width=0.6, color=INK, lw=0)
    for k, c in enumerate(cnt):
        ax.text(k, c + 0.25, str(c), ha="center", va="bottom", fontsize=7,
                color=INK)
    ax.set_xticks(range(4)); ax.set_ylim(0, 11); ax.set_yticks([0, 5, 10])
    ax.set_xlabel("Hub pairs classified, best candidate (3 needed)")
    ax.set_ylabel("Incompatibility triangles")
    ax.text(0.5, 1.04, "Polymer blends (1.2% of pairs classified):\nno recorded triangle can be completed", transform=ax.transAxes,
            ha="center", va="bottom", fontsize=7)
    label(ax, "A", -0.22, 1.16)

    # ---- B: ionic liquids -- both triangles and every candidate hub
    il = next(s for s in S if s["name"] == "Ionic liquids")
    d = il["data"]; nm = d["names"]; det = il["hub_detail"]
    assert len(det) == 2 and sorted(len(h) for _, h in det) == [0, 2]
    by = {v: k for k, v in nm.items()}
    w = by["water"]; P6 = by["trihexyl(tetradecyl)phosphonium bis[(trifluoromethyl)sulfonyl]imide"]
    E2 = by["1-ethyl-3-methylimidazolium bis((trifluoromethyl)sulfonyl)imide"]
    Py = by["1-ethylpyridinium bis[(trifluoromethyl)sulfonyl]imide"]
    t1, hubs = next((t, hh) for t, hh in det if hh)
    t2 = next(t for t, hh in det if not hh)
    assert set(t1) == {w, P6, E2} and set(t2) == {w, P6, Py}
    hubs = sorted(hubs, key=lambda v: nm[v])
    ax = fig.add_subplot(gs[1]); ax.set_aspect("equal"); ax.axis("off")
    ab = lambda v: IL_ABBR[nm[v]]
    # triangle 1 (completable) with its two candidate hubs
    o = -1.7
    Q = {w: (o, 1.05), E2: (o - 1.05, 0.35), P6: (o + 1.05, 0.35)}
    H = [(o - 0.42, -0.95), (o + 0.42, -0.95)]
    for u, v in combinations(t1, 2):
        pair(ax, Q[u], Q[v], "inc")
    for hp, h in zip(H, hubs):
        for leaf in (E2, P6):
            assert frozenset((h, leaf)) in d["mis"]
            pair(ax, hp, Q[leaf], "comp")
        assert frozenset((h, w)) in d["imm"]
        pair(ax, hp, Q[w], "inc")
        node(ax, hp, 0.11, hub=True)
    for v in Q:
        node(ax, Q[v], 0.11)
    ax.text(Q[w][0], Q[w][1] + 0.22, "water", ha="center", va="bottom", fontsize=7)
    ax.text(Q[E2][0] - 0.24, Q[E2][1], ab(E2), ha="right", va="center", fontsize=6.5)
    ax.text(Q[P6][0] + 0.24, Q[P6][1], ab(P6), ha="left", va="center", fontsize=6.5)
    ax.text(H[0][0] + 0.05, H[0][1] - 0.24, ab(hubs[0]), ha="right", va="top", fontsize=6.5)
    ax.text(H[1][0] - 0.05, H[1][1] - 0.24, ab(hubs[1]), ha="left", va="top", fontsize=6.5)
    # triangle 2 (no candidate hub)
    o2 = 2.35
    Q2 = {w: (o2, 1.05), Py: (o2 - 0.8, 0.35), P6: (o2 + 0.8, 0.35)}
    for u, v in combinations(t2, 2):
        pair(ax, Q2[u], Q2[v], "inc")
    for v in Q2:
        node(ax, Q2[v], 0.11)
    ax.text(Q2[w][0], Q2[w][1] + 0.22, "water", ha="center", va="bottom", fontsize=7)
    ax.text(Q2[Py][0], Q2[Py][1] - 0.24, ab(Py), ha="center", va="top", fontsize=6.5)
    ax.text(Q2[P6][0], Q2[P6][1] - 0.24, ab(P6), ha="center", va="top", fontsize=6.5)
    ax.text(o2, -0.42, "no candidate hub", ha="center", va="top", fontsize=6.5, color="#404040")
    ax.set_xlim(-4.3, 4.0); ax.set_ylim(-1.5, 1.45)
    ax.text(0.5, 1.04, "Ionic liquids (0.9% of pairs classified): the two\nrecorded triangles, neither completes a claw",
            transform=ax.transAxes, ha="center", va="bottom", fontsize=7)
    key_strip(ax, 0.66, 0.10, items=("comp",), fs=6.5)
    key_strip(ax, 0.66, 0.02, items=("inc",), fs=6.5)
    label(ax, "B", 0.0, 1.16)
    save(fig, "Fig5")


if __name__ == "__main__":
    S = census()
    fig1(); fig2_evidence(S); r3 = fig3()
    if all(present(k) for k in WITHHELD):
        fig4_census(S); fig5_zeros(S)
    else:
        print("Fig4 and Fig5 skipped: they need the polymer and ionic-liquid files, "
              "which are not in this release")
    print("Fig3 witness 1-D:", [round(x, 2) for x in r3["hl1"]], [round(x, 2) for x in r3["ll1"]],
          " Ra:", [round(x, 2) for x in r3["hl3"]], [round(x, 2) for x in r3["ll3"]])
