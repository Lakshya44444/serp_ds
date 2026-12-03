"""
Manuscript figures in one style (plot_style.py). Run train.py, validation_u1601c.py and
india_analysis.py first; this script only reads their outputs.

  Fig 1  workflow and sample counts (counts read from the data, not typed)
  Fig 2  circularity test and per-study LOSO errors
  Fig 3  LOSO predictions: density only, and density + Vp + Vs
  Fig 4  IODP U1601C test: LOI and density
  Fig 5  India map  -> produced by india_analysis.py (same style), copied here
  Fig 6  Monte Carlo distributions of locality medians
  Fig 7  sensitivity to the LOI water constant and to the stage boundaries
"""
import os
import shutil
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import FancyBboxPatch

import plot_style as ps
from data_prep import load_clean, subset, FEATURE_SETS

R, RI, OUT = "results", "results_india", "paper_figs"
LOW, HIGH = 50, 70
SHORT = {"Andaman Ophiolite": "Andaman", "Manipur Ophiolite (LOI)": "Manipur (LOI)",
         "Manipur Ophiolite (north)": "Manipur (north)", "Manipur Ophiolite (south)": "Manipur (south)",
         "Nagaland Ophiolite Complex": "Nagaland", "Nidar Ophiolite Complex": "Nidar (density)",
         "Simlipal (Mayurbhanj)": "Simlipal", "Sukinda ultramafic complex": "Sukinda", "Nidar peridotites (Das 2015)": "Nidar (petrography)",
         "Suru Valley ophiolite (Ladakh)": "Suru Valley", "Tidding-Mayodia ophiolites": "Tidding–Mayodia"}
STUDY_NAME = {"Bonnemains et al., 16": "Bonnemains et al. 2016", "Cutts et al., 21": "Cutts et al. 2021",
              "Li et al., 20": "Li et al. 2020", "Kern & Tubia 93": "Kern & Tubía 1993",
              "Horen et al., 1996": "Horen et al. 1996", "Watanabe et al., 2007": "Watanabe et al. 2007",
              "Toft et al., 1990": "Toft et al. 1990"}


def name(s):
    return STUDY_NAME.get(s, s)


def stage_bands(ax, horizontal=True, lo=0, hi=100):
    for a, b, nm in [(lo, LOW, "Partial"), (LOW, HIGH, "Transitional"), (HIGH, hi, "Advanced")]:
        (ax.axvspan if horizontal else ax.axhspan)(a, b, color=ps.STAGE_COL[nm], zorder=0, lw=0)


N_VELOCITY = 4   # velocity-derived targets removed in data_prep (logged there)


def n_with_s():
    import data_prep as dp
    raw = pd.read_excel(dp.RAW_FILE)
    raw.columns = [c.strip() for c in raw.columns]
    return int(pd.to_numeric(raw["% Serpentinization"], errors="coerce").notna().sum())


def counts():
    """All Fig. 1 numbers, computed from the data."""
    g = load_clean(verbose=False)
    gd = load_clean(verbose=False, keep_derived=True)
    india = pd.read_csv(f"{RI}/india_samples_final.csv")
    rho, seis = subset(g, FEATURE_SETS["density_only"]), subset(g, FEATURE_SETS["seismic"])
    return dict(
        n_meas=len(g), n_deriv=n_with_s() - N_VELOCITY - len(g),
        n_rho=len(rho), st_rho=rho["ref"].nunique(), n_seis=len(seis), st_seis=seis["ref"].nunique(),
        n_loi_u=len(pd.read_csv(f"{R}/u1601c_loi_calibration.csv")),
        n_den_u=int((pd.read_csv(f"{R}/u1601c_density_test.csv")["pair_distance_m"] <= 1.0).sum()),
        n_india=len(india), n_loc=india["Province"].nunique(),
        n_m=int((india.s_source == "measured").sum()), n_p=int((india.s_source == "predicted").sum()))


def fig_workflow():
    c = counts()
    fig, ax = plt.subplots(figsize=(ps.WIDE, 4.6))
    ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis("off")

    def box(x, y, w, h, text, fc):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.06", fc=fc, ec="k", lw=0.6))
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=7.2, linespacing=1.35)

    def arrow(x1, y1, x2, y2):
        ax.annotate("", (x2, y2), (x1, y1), arrowprops=dict(arrowstyle="-|>", lw=0.7, color="k"))

    grey, red, blue, green, yel = "#eeeeee", "#fbe3e3", "#e3ebfb", "#e3f3e3", "#fff3c4"
    ax.text(2.4, 9.8, "Global calibration", ha="center", weight="bold", fontsize=8.5)
    ax.text(7.6, 9.8, "Indian compilation", ha="center", weight="bold", fontsize=8.5)
    box(0.2, 8.45, 4.4, 0.95, "Mathur & Mukerji (2025) compilation\n938 rows, 567 with a serpentinization value", grey)
    box(0.2, 6.75, 4.4, 1.25, f"Remove circular targets: {c['n_deriv']} density-derived\n"
        "(stated formula or |r(s, ρ)| ≥ 0.999), 4 velocity-derived\n"
        f"→ {c['n_meas']} measured targets", red)
    box(0.2, 5.05, 4.4, 1.25, "Leave-one-study-out benchmark + circularity test\n"
        f"ρ: {c['n_rho']} samples, {c['st_rho']} studies\nρ, Vp, Vs: {c['n_seis']} samples, {c['st_seis']} studies", blue)
    box(0.2, 3.35, 4.4, 1.25, "Independent test: IODP Hole U1601C\n"
        f"LOI vs thin section: {c['n_loi_u']} pairs\ndensity vs thin section: {c['n_den_u']} pairs", blue)
    box(5.4, 8.45, 4.4, 0.95, "Indian data set\n151 rows", grey)
    box(5.4, 6.75, 4.4, 1.25, "Source verification\n27 rows excluded (3 sources)\n"
        "23 rows replaced (18 recomputed from primary LOI)", red)
    box(5.4, 5.05, 4.4, 1.25, f"71 rows outside the ultramafic domain removed\n{c['n_m'] + c['n_p']} retained: "
        f"{c['n_m']} modal or petrographic, {c['n_p']} density only", red)
    box(5.4, 3.35, 4.4, 1.25, "+ LOI from 9 verified primary tables\n(s = 100 · LOI / 12.8)\n"
        f"→ {c['n_india']} samples, {c['n_loc']} localities", green)
    for x in (2.4, 7.6):
        arrow(x, 8.45, x, 8.0); arrow(x, 6.75, x, 6.3); arrow(x, 5.05, x, 4.6)
    box(1.6, 0.6, 6.8, 1.6, "Monte Carlo (5000): sample bootstrap + one shared error per method\n"
        "σ = 5 % (modal), 12.8 % (LOI), 16.5 % (density)\n"
        "→ locality median, P(median ≥ 50 %), P(median ≥ 70 %), stage", yel)
    arrow(2.4, 3.35, 3.6, 2.25); arrow(7.6, 3.35, 6.4, 2.25)
    ax.text(2.75, 2.8, "error estimates", fontsize=7, style="italic", ha="right")
    fig.savefig(f"{OUT}/Fig1_workflow.png"); plt.close(fig)


def fig_circularity_and_studies():
    c = pd.read_csv(f"{R}/circularity_test.csv")
    pst = pd.read_csv(f"{R}/loso_per_study.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(ps.WIDE, 3.2), gridspec_kw={"width_ratios": [1.1, 1.4]})

    def q(t, e):
        return c.query(f"training_set=='{t}' and evaluated_on=='{e}'").RMSE.item()

    vals = [q("with derived", "density-derived only"), q("with derived", "measured only"),
            q("measured only", "measured only")]
    bars = a.bar(range(3), vals, color=["#d95f02", "#7570b3", "#1b9e77"], width=0.62, edgecolor="k", lw=0.5)
    for r, v in zip(bars, vals):
        a.text(r.get_x() + r.get_width() / 2, v + 0.25, f"{v:.1f}", ha="center", fontsize=7.5)
    a.set_xticks(range(3))
    a.set_xticklabels(["Train: all\nTest: derived", "Train: all\nTest: measured",
                       "Train: measured\nTest: measured"], fontsize=6.5)
    a.set_ylabel("LOSO RMSE (%)"); a.set_ylim(0, 15)
    a.set_title("(a) Circularity test")

    g1, g2 = pst[pst.feature_set == "density_only"], pst[pst.feature_set == "seismic"]
    studies = sorted(set(g1.held_out_study) | set(g2.held_out_study), key=name)
    y = {s: i for i, s in enumerate(studies)}
    for g, col, off, lab in [(g1, "#1b9e77", -0.19, "ρ (linear)"), (g2, "#7570b3", 0.19, "ρ, Vp, Vs (GP)")]:
        b.barh([y[s] + off for s in g.held_out_study], g.RMSE, height=0.36, color=col, label=lab,
               edgecolor="k", lw=0.4)
        for s, r, n in zip(g.held_out_study, g.RMSE, g.n):
            b.text(r + 0.2, y[s] + off, f"{n}", va="center", fontsize=6.3)
    b.set_yticks(range(len(studies))); b.set_yticklabels([name(s) for s in studies], fontsize=7)
    b.invert_yaxis(); b.set_xlabel("RMSE of held-out study (%)"); b.set_xlim(0, 18.5)
    b.legend(loc="lower right"); b.set_title("(b) Error per held-out study (numbers = n)")
    fig.tight_layout(w_pad=1.5); fig.savefig(f"{OUT}/Fig2_circularity_per_study.png"); plt.close(fig)


def fig_pred_vs_true():
    d1 = pd.read_csv(f"{R}/loso_predictions_density_only.csv")
    d2 = pd.read_csv(f"{R}/loso_predictions_seismic.csv")
    col = ps.study_colours(set(d1.study) | set(d2.study))
    fig, axs = plt.subplots(1, 2, figsize=(ps.WIDE, 3.5))
    for ax, d, t in [(axs[0], d1, "(a) ρ, linear"), (axs[1], d2, "(b) ρ, Vp, Vs, Gaussian process")]:
        for s, g in d.groupby("study"):
            ax.scatter(g.s_measured, g.s_loso, s=9, color=col[s], edgecolor="k", lw=0.2, label=name(s))
        ax.plot([0, 100], [0, 100], **ps.REF_LINE)
        e = d.s_loso - d.s_measured
        rmse = np.sqrt((e ** 2).mean())
        r2 = 1 - (e ** 2).sum() / ((d.s_measured - d.s_measured.mean()) ** 2).sum()
        ax.text(0.97, 0.04, f"n = {len(d)}, {d.study.nunique()} studies\nRMSE = {rmse:.1f} %\nR² = {r2:.2f}",
                transform=ax.transAxes, ha="right", va="bottom", fontsize=7.5)
        ax.set_xlim(-2, 102); ax.set_ylim(-2, 102); ax.set_aspect("equal")
        ax.set_xlabel("Measured serpentinization (%)"); ax.set_title(t)
    axs[0].set_ylabel("Predicted serpentinization, LOSO (%)")
    h, l = [], []
    for ax in axs:
        for hh, ll in zip(*ax.get_legend_handles_labels()):
            if ll not in l:
                h.append(hh); l.append(ll)
    fig.legend(h, l, loc="center left", bbox_to_anchor=(0.86, 0.5), fontsize=6.5, markerscale=1.4)
    fig.tight_layout(rect=(0, 0, 0.86, 1)); fig.savefig(f"{OUT}/Fig3_pred_vs_true.png"); plt.close(fig)


def fig_u1601c():
    lp = pd.read_csv(f"{R}/u1601c_loi_calibration.csv")
    dp = pd.read_csv(f"{R}/u1601c_density_test.csv")
    k_best = pd.read_csv(f"{R}/u1601c_loi_summary.csv").iloc[0]["H2O_constant_wt%"]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(ps.WIDE, 3.2))
    a1.scatter(lp.LOI_wt_pct, lp.serp_pct_thin_section, s=14, c="k", zorder=3)
    x = np.linspace(8, 17, 50)
    for k, st, c in [(12.8, "-", "#d95f02"), (k_best, "--", "#1b9e77"), (18.0, ":", "#7570b3")]:
        a1.plot(x, np.clip(100 * x / k, 0, 100), st, color=c, lw=1.1, label=f"W = {k:.2f} wt%")
    a1.set_xlabel("LOI (wt%)"); a1.set_ylabel("Thin-section serpentinization (%)")
    a1.set_title(f"(a) LOI, same piece (n = {len(lp)})"); a1.legend(loc="lower right")
    a1.set_ylim(40, 102)
    q = dp[dp.pair_distance_m <= 1.0]
    sc = a2.scatter(q.serp_pct_thin_section, q.pred_from_bulk, c=q.porosity_pct, cmap="cividis",
                    s=16, edgecolor="k", lw=0.3, zorder=3)
    a2.plot([0, 100], [0, 100], **ps.REF_LINE)
    a2.set_xlim(40, 102); a2.set_ylim(40, 102); a2.set_aspect("equal")
    cb = fig.colorbar(sc, ax=a2, fraction=0.046, pad=0.03)
    cb.set_label("Porosity (%)", fontsize=7); cb.ax.tick_params(labelsize=6.5)
    a2.set_xlabel("Thin-section serpentinization (%)"); a2.set_ylabel("Predicted from bulk density (%)")
    a2.set_title(f"(b) Bulk density, pairs ≤ 1 m (n = {len(q)})")
    fig.tight_layout(w_pad=2); fig.savefig(f"{OUT}/Fig4_u1601c.png"); plt.close(fig)


def fig_monte_carlo():
    z = np.load(f"{RI}/mc_medians.npz")
    s = pd.read_csv(f"{RI}/india_locality_summary.csv").set_index("Province")
    provs = [p for p in s.sort_values("s_median").index if not np.isnan(z[p]).all()]
    fig, ax = plt.subplots(figsize=(ps.WIDE * 0.78, 3.4))
    stage_bands(ax)
    parts = ax.violinplot([z[p] for p in provs], orientation="horizontal", showextrema=False, widths=0.8)
    for pc in parts["bodies"]:
        pc.set_facecolor("#5b7fb5"); pc.set_alpha(0.6); pc.set_edgecolor("k"); pc.set_linewidth(0.4)
    for i, p in enumerate(provs, 1):
        q10, q50, q90 = np.percentile(z[p], [10, 50, 90])
        ax.plot([q10, q90], [i, i], "k-", lw=1); ax.plot(q50, i, "ko", ms=3)
        ax.text(101.5, i, f"{s.loc[p, 'P_ge_50']:.2f} / {s.loc[p, 'P_ge_70']:.2f}", va="center", fontsize=7)
    ax.set_yticks(range(1, len(provs) + 1))
    ax.set_yticklabels([f"{SHORT[p]} ({int(s.loc[p, 'n'])})" for p in provs])
    ax.set_xlim(0, 100); ax.set_xlabel("Locality median serpentinization (%)")
    ax.text(101.5, len(provs) + 0.75, "P$_{50}$ / P$_{70}$", fontsize=7, weight="bold")
    for x, t in [(25, "Partial"), (60, "Trans."), (85, "Advanced")]:
        ax.text(x, len(provs) + 0.75, t, ha="center", fontsize=7)
    ax.set_ylim(0.4, len(provs) + 1.15)
    fig.savefig(f"{OUT}/Fig6_monte_carlo.png"); plt.close(fig)


def fig_sensitivity():
    t = pd.read_csv(f"{RI}/loi_constant_sensitivity.csv")
    th = pd.read_csv(f"{RI}/stage_threshold_sensitivity.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(ps.WIDE, 3.4), gridspec_kw={"width_ratios": [1, 1.2]})
    stage_bands(a, horizontal=False, lo=30)
    mk = iter("osD^v<>p")
    for p, g in t[t.Province != "Simlipal (Mayurbhanj)"].groupby("Province"):
        a.plot(g["H2O_constant_wt%"], g.median_s, marker=next(mk), ms=3.5, lw=0.9, label=SHORT[p])
    a.axvspan(12.3, 13.0, color="grey", alpha=0.25, lw=0)
    a.text(12.65, 31.5, "stoich.", ha="center", fontsize=6.5)
    a.axvline(14.45, color="k", ls=":", lw=0.8); a.text(14.55, 31.5, "U1601C fit", fontsize=6.5)
    a.set_xlabel("Water constant W (wt%)"); a.set_ylabel("Median LOI-derived serpentinization (%)")
    a.set_ylim(30, 100); a.legend(loc="upper right", fontsize=6.3)
    a.set_title("(a) LOI water constant")

    order = pd.read_csv(f"{RI}/india_locality_summary.csv").set_index("Province").s_median \
        .sort_values(ascending=False).index
    provs = [p for p in order if p in th.columns]
    code = {"Partial": 0, "Transitional": 1, "Advanced": 2}
    M = th[provs].apply(lambda col: col.map(code)).to_numpy(dtype=float).T
    b.imshow(M, cmap=ListedColormap([ps.STAGE_COL[k] for k in code]), aspect="auto", vmin=0, vmax=2)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            b.text(j, i, "PTA"[int(M[i, j])], ha="center", va="center", fontsize=7)
    b.set_xticks(range(len(th))); b.set_xticklabels([f"{l}/{h}" for l, h in zip(th.low, th.high)], fontsize=7)
    b.set_yticks(range(len(provs))); b.set_yticklabels([SHORT[p] for p in provs], fontsize=7)
    ref = list(zip(th.low, th.high)).index((50, 70))
    b.add_patch(plt.Rectangle((ref - 0.5, -0.5), 1, len(provs), fill=False, lw=1.4, ec="k"))
    b.set_xlabel("Lower / upper stage boundary (%)")
    b.set_title("(b) Stage boundaries")
    fig.tight_layout(w_pad=1.5); fig.savefig(f"{OUT}/Fig7_sensitivity.png"); plt.close(fig)


def fig_probability_map():
    """Fig 8: locality-level probability that the median serpentinization reaches 50 % and 70 %."""
    from india_analysis import plot_boundary
    s = pd.read_csv(f"{RI}/india_locality_summary.csv")
    cmap, norm = plt.get_cmap("magma_r"), plt.Normalize(0, 1)
    fig, axs = plt.subplots(1, 2, figsize=(ps.WIDE, 3.9))
    for ax, col, title in [(axs[0], "P_ge_50", "(a) P(median ≥ 50 %)"), (axs[1], "P_ge_70", "(b) P(median ≥ 70 %)")]:
        plot_boundary(ax)
        ok = s[col].notna()
        ax.scatter(s.loc[ok, "lon"], s.loc[ok, "lat"], c=s.loc[ok, col], cmap=cmap, norm=norm,
                   s=30 + 2.5 * s.loc[ok, "n"], edgecolor="k", lw=0.6, zorder=3)
        ax.scatter(s.loc[~ok, "lon"], s.loc[~ok, "lat"], facecolor="white", edgecolor="grey",
                   s=30, lw=0.8, zorder=3, label="n < 5, not computed")
        nid = s["Province"] == "Nidar Ophiolite Complex"
        ax.scatter(s.loc[nid, "lon"], s.loc[nid, "lat"], marker="x", c="red", s=40, lw=1.2, zorder=4,
                   label="Nidar: density vs petrography conflict")
        for _, r in s[ok].iterrows():
            if r["Province"] in ("Manipur Ophiolite (north)", "Manipur Ophiolite (south)",
                                 "Manipur Ophiolite (LOI)", "Nagaland Ophiolite Complex"):
                continue
            ax.annotate(f"{r[col]:.2f}", (r["lon"], r["lat"]), xytext=(6, -3), textcoords="offset points",
                        fontsize=6.5)
        ne = s[s["Province"].str.startswith(("Manipur", "Nagaland"))]
        txt = "\n".join(f"{SHORT[p]}: {v:.2f}" for p, v in zip(ne["Province"], ne[col]))
        ax.text(0.02, 0.02, "NE India\n" + txt, transform=ax.transAxes, ha="left", va="bottom",
                fontsize=6.3, bbox=dict(fc="white", ec="grey", lw=0.5))
        ax.set_xlim(67, 99.5); ax.set_ylim(6, 37.5); ax.set_aspect("equal")
        ax.set_xlabel("Longitude (°E)"); ax.set_title(title)
    axs[0].set_ylabel("Latitude (°N)")
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower left", bbox_to_anchor=(0.0, 0.0), fontsize=6.5, frameon=False)
    cax = fig.add_axes([0.52, 0.05, 0.44, 0.025])
    fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal").set_label(
        "Monte Carlo probability (5000 iterations)", fontsize=7)
    fig.subplots_adjust(bottom=0.2, wspace=0.12)
    fig.savefig(f"{OUT}/Fig8_probability_map.png"); plt.close(fig)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    ps.apply()
    fig_workflow(); fig_circularity_and_studies(); fig_pred_vs_true(); fig_u1601c()
    shutil.copy(f"{RI}/Fig_India_map.png", f"{OUT}/Fig5_india_map.png")
    fig_monte_carlo(); fig_sensitivity(); fig_probability_map()
    for f in sorted(os.listdir(OUT)):
        print(f)
