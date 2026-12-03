"""Presentation version of the probability map: larger, labelled, map + bar chart."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from india_analysis import plot_boundary

plt.rcParams.update({"font.family": "Liberation Sans", "font.size": 13})
s = pd.read_csv("results_india/india_locality_summary.csv")
NAME = {"Andaman Ophiolite": "Andaman", "Manipur Ophiolite (LOI)": "Manipur (LOI)",
        "Manipur Ophiolite (north)": "Manipur north", "Manipur Ophiolite (south)": "Manipur south",
        "Nagaland Ophiolite Complex": "Nagaland", "Nidar Ophiolite Complex": "Nidar (density)*",
        "Nidar peridotites (Das 2015)": "Nidar (petrography)", "Simlipal (Mayurbhanj)": "Simlipal",
        "Sukinda ultramafic complex": "Sukinda", "Suru Valley ophiolite (Ladakh)": "Suru Valley",
        "Tidding-Mayodia ophiolites": "Tidding–Mayodia"}
p = s[s.P_ge_50.notna()].sort_values(["P_ge_50", "P_ge_70"], ascending=False).reset_index(drop=True)
p["num"] = np.arange(1, len(p) + 1)
cmap, norm = plt.get_cmap("RdYlGn"), plt.Normalize(0, 1)

fig = plt.figure(figsize=(16, 8.6))
ax = fig.add_axes([0.02, 0.17, 0.46, 0.76])
plot_boundary(ax)

def pts(axx, size, offs):
    for _, r in p.iterrows():
        axx.scatter(r.lon, r.lat, s=size, c=[cmap(norm(r.P_ge_50))], edgecolor="k", lw=1.2, zorder=3)
        dx, dy = offs.get(r.Province, (9, 0))
        axx.annotate(str(r.num), (r.lon, r.lat), xytext=(dx, dy), textcoords="offset points",
                     fontsize=14, weight="bold", ha="left" if dx >= 0 else "right", va="center")
    q = s[s.P_ge_50.isna()]
    axx.scatter(q.lon, q.lat, s=size * 0.6, facecolor="white", edgecolor="grey", lw=1.2, zorder=2)

ne = ("Manipur Ophiolite (LOI)", "Manipur Ophiolite (north)", "Manipur Ophiolite (south)",
      "Nagaland Ophiolite Complex")
pts(ax, 260, {"Nidar Ophiolite Complex": (12, 2), "Tidding-Mayodia ophiolites": (-12, 6)})
for t in ax.texts:
    if t.get_text() in {str(n) for n in p[p.Province.isin(ne)].num}:
        t.set_visible(False)
ax.set_xlim(67, 99.5); ax.set_ylim(6, 37.5); ax.set_aspect("equal")
ax.set_xlabel("Longitude (°E)"); ax.set_ylabel("Latitude (°N)")
ins = ax.inset_axes([0.67, 0.22, 0.32, 0.32])
plot_boundary(ins)
pts(ins, 220, {"Manipur Ophiolite (LOI)": (-12, 0)})
ins.set_xlim(93.4, 96.0); ins.set_ylim(23.6, 26.4); ins.set_aspect("equal"); ins.set_xticks([]); ins.set_yticks([])
ax.indicate_inset_zoom(ins, edgecolor="k", lw=0.8)
ax.text(0.69, 0.55, "Manipur–Nagaland", transform=ax.transAxes, fontsize=11)
ax.set_title("Probability that a locality is at least 50% serpentinized", fontsize=15, weight="bold", loc="left")
cax = fig.add_axes([0.06, 0.035, 0.36, 0.022])
cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
cb.set_label("P(median ≥ 50%)  ·  white circle = fewer than 5 samples, not computed", fontsize=12)

b = fig.add_axes([0.62, 0.16, 0.36, 0.74])
y = np.arange(len(p))[::-1]
b.barh(y + 0.2, p.P_ge_50, height=0.38, color="#2a9d8f", label="P(median ≥ 50%)")
b.barh(y - 0.2, p.P_ge_70, height=0.38, color="#e76f51", label="P(median ≥ 70%)")
for yy, v50, v70 in zip(y, p.P_ge_50, p.P_ge_70):
    b.text(v50 + 0.015, yy + 0.2, f"{v50:.2f}", va="center", fontsize=12)
    b.text(v70 + 0.015, yy - 0.2, f"{v70:.2f}", va="center", fontsize=12)
b.set_yticks(y)
b.set_yticklabels([f"{n}  {NAME[pr]}  (n={int(k)})" for n, pr, k in zip(p.num, p.Province, p.n)], fontsize=13)
b.set_xlim(0, 1.12); b.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
b.axvline(0.5, color="grey", ls=":", lw=1)
b.set_xlabel("Probability (5000 Monte Carlo runs)")
b.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, frameon=False, fontsize=12)
for sp in ("top", "right"):
    b.spines[sp].set_visible(False)
fig.text(0.62, 0.04, "* Nidar: density suggests ~57%, but petrography (Das 2015; Kapawar 2026) gives 5–20%.\n"
         "Simlipal (1 sample) and Nidar petrography (3 samples) are too few for probabilities.",
         fontsize=11, color="#444")
fig.savefig("paper_figs/Fig8b_probability_map_clear.png", dpi=200, bbox_inches="tight")
print("ok")
