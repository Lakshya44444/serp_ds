"""
Figures for the manuscript that are not produced by train.py, validation_u1601c.py
or india_analysis.py. Run those three first; this script only reads their outputs.

  Fig 1  workflow and sample counts
  Fig 2  circularity test and per-study LOSO errors
  Fig 3  LOSO predictions: density only and density + Vp + Vs (combines train.py figures)
  Fig 6  Monte Carlo distributions of locality medians
  Fig 7  sensitivity to the LOI water constant and to the stage boundaries
"""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from PIL import Image

R, RI, OUT = "results", "results_india", "paper_figs"
LOW, HIGH = 50, 70
STAGE_COL = {"Partial": "#dbe4f0", "Transitional": "#f6e7da", "Advanced": "#dcecd9"}
SHORT = {"Andaman Ophiolite": "Andaman", "Manipur Ophiolite (LOI)": "Manipur (LOI)",
         "Manipur Ophiolite (north)": "Manipur (north)", "Manipur Ophiolite (south)": "Manipur (south)",
         "Nagaland Ophiolite Complex": "Nagaland", "Nidar Ophiolite Complex": "Nidar",
         "Nidar xenoliths (Das 2015)": "Nidar xenoliths", "Simlipal (Mayurbhanj)": "Simlipal",
         "Sukinda ultramafic complex": "Sukinda", "Suru Valley ophiolite (Ladakh)": "Suru Valley",
         "Tidding-Mayodia ophiolites": "Tidding–Mayodia"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.linewidth": 0.8})


def stage_bands(ax, horizontal=True):
    for lo, hi, name in [(0, LOW, "Partial"), (LOW, HIGH, "Transitional"), (HIGH, 100, "Advanced")]:
        (ax.axvspan if horizontal else ax.axhspan)(lo, hi, color=STAGE_COL[name], zorder=0)


def fig_workflow():
    fig, ax = plt.subplots(figsize=(7.0, 5.2))
    ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis("off")

    def box(x, y, w, h, text, fc):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.08", fc=fc, ec="k", lw=0.7))
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=7.6)

    def arrow(x1, y1, x2, y2):
        ax.annotate("", (x2, y2), (x1, y1), arrowprops=dict(arrowstyle="->", lw=0.8))

    ax.text(2.4, 9.75, "Global calibration", ha="center", weight="bold")
    ax.text(7.5, 9.75, "Indian compilation", ha="center", weight="bold")
    # global branch
    box(0.3, 8.3, 4.2, 1.0, "Mathur & Mukerji (2025) compilation\n938 samples", "#eeeeee")
    box(0.3, 6.6, 4.2, 1.1, "Remove 165 density-derived targets\nand 3 with s > 100 %\n→ 400 measured targets", "#fde7e7")
    box(0.3, 4.9, 4.2, 1.1, "Leave-one-study-out benchmark\nρ: n = 357 · ρ, log K: 255 · ρ, Vp, Vs: 98\n+ circularity test", "#e7eefd")
    box(0.3, 3.2, 4.2, 1.1, "Independent test: IODP U1601C\nLOI vs thin section (n = 23)\ndensity vs thin section (n = 26)", "#e7eefd")
    arrow(2.4, 8.3, 2.4, 7.75); arrow(2.4, 6.6, 2.4, 6.05); arrow(2.4, 4.9, 2.4, 4.35)
    # India branch
    box(5.5, 8.3, 4.2, 1.0, "Indian data set\n151 rows", "#eeeeee")
    box(5.5, 6.6, 4.2, 1.1, "Source verification\n27 excluded (3 sources)\n23 recomputed from primary LOI", "#fde7e7")
    box(5.5, 4.9, 4.2, 1.1, "101 rows → 71 non-ultramafic removed\n30 kept: 24 measured, 6 density", "#fde7e7")
    box(5.5, 3.2, 4.2, 1.1, "+ 106 LOI samples from 8 verified\nprimary tables (s = 100·LOI/12.8)\n→ 136 samples, 11 localities", "#e7f5e7")
    arrow(7.6, 8.3, 7.6, 7.75); arrow(7.6, 6.6, 7.6, 6.05); arrow(7.6, 4.9, 7.6, 4.35)
    # merge
    box(1.6, 1.0, 6.8, 1.3, "Monte Carlo (5000): bootstrap + shared error per method\nσ = 5 % (measured), 12.8 % (LOI), 16.5 % (density)\n→ locality median, P(≥50 %), P(≥70 %), stage", "#fff4cc")
    arrow(2.4, 3.2, 4.0, 2.4); arrow(7.6, 3.2, 6.0, 2.4)
    ax.text(3.0, 2.75, "error estimates", fontsize=7, style="italic", ha="right")
    fig.savefig(f"{OUT}/Fig1_workflow.png", dpi=300, bbox_inches="tight"); plt.close(fig)


def fig_circularity_and_studies():
    c = pd.read_csv(f"{R}/circularity_test.csv")
    ps = pd.read_csv(f"{R}/loso_per_study.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.6, 3.6), gridspec_kw={"width_ratios": [1.2, 1.4]})
    lab = ["Train: all\nTest: derived", "Train: all\nTest: measured", "Train: measured\nTest: measured"]
    vals = [c.query("training_set=='with derived' and evaluated_on=='density-derived only'").RMSE.item(),
            c.query("training_set=='with derived' and evaluated_on=='measured only'").RMSE.item(),
            c.query("training_set=='measured only' and evaluated_on=='measured only'").RMSE.item()]
    bars = a.bar(range(3), vals, color=["#d95f02", "#7570b3", "#1b9e77"], width=0.6)
    for r, v in zip(bars, vals):
        a.text(r.get_x() + r.get_width() / 2, v + 0.3, f"{v:.1f}", ha="center", fontsize=8)
    a.set_xticks(range(3)); a.set_xticklabels(lab, fontsize=6.3)
    a.set_ylabel("LOSO RMSE (%)"); a.set_title("(a) Circularity test, linear density model", fontsize=9)
    a.set_ylim(0, 13)

    for fs, col, off, name in [("density_only", "#1b9e77", -0.2, "ρ (linear)"), ("seismic", "#7570b3", 0.2, "ρ, Vp, Vs (GP)")]:
        g = ps[ps.feature_set == fs]
        studies = sorted(ps[ps.feature_set.isin(["density_only", "seismic"])].held_out_study.unique())
        y = {s: i for i, s in enumerate(studies)}
        b.barh([y[s] + off for s in g.held_out_study], g.RMSE, height=0.38, color=col, label=name)
        for s, r, n in zip(g.held_out_study, g.RMSE, g.n):
            b.text(r + 0.2, y[s] + off, f"n={n}", va="center", fontsize=6)
    b.set_yticks(range(len(studies))); b.set_yticklabels(studies, fontsize=6.8)
    b.invert_yaxis(); b.set_xlabel("RMSE of held-out study (%)")
    b.set_title("(b) Error per held-out study", fontsize=9); b.legend(fontsize=7, loc="lower right")
    b.set_xlim(0, 19)
    fig.tight_layout(); fig.savefig(f"{OUT}/Fig2_circularity_per_study.png", dpi=300); plt.close(fig)


def fig_pred_vs_true():
    ims = [Image.open(f"{R}/fig_pred_vs_true_{k}.png").convert("RGB") for k in ("density_only", "seismic")]
    w, h = ims[0].size
    out = Image.new("RGB", (2 * w, h), "white")
    for i, im in enumerate(ims):
        out.paste(im, (i * w, 0))
    out.save(f"{OUT}/Fig3_pred_vs_true.png", dpi=(300, 300))


def fig_monte_carlo():
    z = np.load(f"{RI}/mc_medians.npz")
    s = pd.read_csv(f"{RI}/india_locality_summary.csv").set_index("Province")
    provs = [p for p in s.sort_values("s_median").index if not np.isnan(z[p]).all()]
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    stage_bands(ax)
    parts = ax.violinplot([z[p] for p in provs], orientation="horizontal", showextrema=False, widths=0.8)
    for pc in parts["bodies"]:
        pc.set_facecolor("#4c72b0"); pc.set_alpha(0.55); pc.set_edgecolor("k"); pc.set_linewidth(0.4)
    for i, p in enumerate(provs, 1):
        q10, q50, q90 = np.percentile(z[p], [10, 50, 90])
        ax.plot([q10, q90], [i, i], "k-", lw=1); ax.plot(q50, i, "ko", ms=3)
        ax.text(101, i, f"{s.loc[p, 'P_ge_50']:.2f} / {s.loc[p, 'P_ge_70']:.2f}", va="center", fontsize=7)
    ax.set_yticks(range(1, len(provs) + 1))
    ax.set_yticklabels([f"{SHORT[p]} (n={int(s.loc[p, 'n'])})" for p in provs])
    ax.set_xlim(0, 100); ax.set_xlabel("Locality median serpentinization (%)")
    ax.text(101, len(provs) + 0.7, "P(≥50) / P(≥70)", fontsize=7, weight="bold")
    for x, t in [(25, "Partial"), (60, "Transitional"), (85, "Advanced")]:
        ax.text(x, len(provs) + 0.7, t, ha="center", fontsize=8)
    ax.set_ylim(0.4, len(provs) + 1.1)
    fig.tight_layout(); fig.savefig(f"{OUT}/Fig6_monte_carlo.png", dpi=300); plt.close(fig)


def fig_sensitivity():
    t = pd.read_csv(f"{RI}/loi_constant_sensitivity.csv")
    th = pd.read_csv(f"{RI}/stage_threshold_sensitivity.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 3.8), gridspec_kw={"width_ratios": [1, 1.25]})
    stage_bands(a, horizontal=False)
    for p, g in t[t.Province != "Simlipal (Mayurbhanj)"].groupby("Province"):
        a.plot(g["H2O_constant_wt%"], g.median_s, "o-", ms=3, lw=1, label=SHORT[p])
    a.axvspan(12.3, 13.0, color="grey", alpha=0.25, lw=0)
    a.text(12.65, 32, "stoichio-\nmetric", ha="center", fontsize=6.5)
    a.axvline(14.45, color="k", ls=":", lw=0.8); a.text(14.55, 32, "U1601C\nbest fit", fontsize=6.5)
    a.set_xlabel("Water constant W (wt%)"); a.set_ylabel("Median LOI-derived serpentinization (%)")
    a.set_ylim(30, 100); a.legend(fontsize=6.5, loc="upper right")
    a.set_title("(a) LOI water constant", fontsize=9)

    provs = [c for c in th.columns if c not in ("low", "high")]
    order = pd.read_csv(f"{RI}/india_locality_summary.csv").set_index("Province").s_median.sort_values(ascending=False).index
    provs = [p for p in order if p in provs]
    code = {"Partial": 0, "Transitional": 1, "Advanced": 2}
    M = th[provs].replace(code).to_numpy(dtype=float).T
    from matplotlib.colors import ListedColormap
    b.imshow(M, cmap=ListedColormap([STAGE_COL[k] for k in code]), aspect="auto", vmin=0, vmax=2)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            b.text(j, i, "PTA"[int(M[i, j])], ha="center", va="center", fontsize=7)
    b.set_xticks(range(len(th))); b.set_xticklabels([f"{l}/{h}" for l, h in zip(th.low, th.high)], rotation=45, fontsize=7)
    b.set_yticks(range(len(provs))); b.set_yticklabels([SHORT[p] for p in provs], fontsize=7)
    ref = list(zip(th.low, th.high)).index((50, 70))
    b.add_patch(plt.Rectangle((ref - 0.5, -0.5), 1, len(provs), fill=False, lw=1.5, ec="k"))
    b.set_xlabel("Lower / upper stage boundary (%)")
    b.set_title("(b) Stage boundaries (P/T/A)", fontsize=9)
    fig.tight_layout(); fig.savefig(f"{OUT}/Fig7_sensitivity.png", dpi=300); plt.close(fig)


if __name__ == "__main__":
    import os
    os.makedirs(OUT, exist_ok=True)
    fig_workflow(); fig_circularity_and_studies(); fig_pred_vs_true(); fig_monte_carlo(); fig_sensitivity()
    print("Saved figures to", OUT)
