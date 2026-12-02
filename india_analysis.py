"""
Step 3 - India: serpentinization source layer for natural-H2 screening.

Scope: this builds a validated SERPENTINIZATION (H2-source) layer. It does not estimate H2
accumulations: no Indian H2 measurement exists on an ultramafic host.

Logic (one step = one reason):
  0. Source control (data/source_status.csv): citations corrected, every row tagged with a
     verification tier; rows whose source cannot be found are excluded (Dras).
     Das et al. 2015 samples are Nidar lherzolite xenoliths (IDs IND_NOC_*), relabelled.
  1. Keep only rocks that can serpentinize and have data:
       ultramafic (peridotite, dunite, harzburgite, lherzolite, serpentinite)
       kimberlite (reported separately, outside the model domain, not ranked)
     Removed: eclogite / garnet xenocrysts, crustal receiver-function Vp/Vs rows
     (whole-crust averages, not rock samples), metasediments, metabasics, gabbro, dykes.
  2. Serpentinization value per sample, in order of reliability:
       a. measured (petrography / modal / XRD)            -> used as is
       b. LOI-derived  s = LOI / 12.8 wt% x 100            -> Andaman (Saha et al. 2018),
                                                              Tidding-Mayodia (Dutt et al. 2021;
                                                              Singh et al. 2022), Nagaland (Ao &
                                                              Satyanarayanan 2022)
          (12.8 wt% = mid-range of ideal serpentine H2O, 12.3 antigorite - 13.0 lizardite;
          cf. ~12.5 wt% Klein et al. 2020, ~13 % mass gain de Obeso & Kelemen 2020;
          brucite/carbonate not corrected -> "degree of hydration", an upper bound)
       c. predicted from density (global LOSO-validated model, +-1 sigma)
  3. Independent test: Indian samples with BOTH density and measured s.
  4. Serpentinization stage per sample + threshold sensitivity test. Boundaries are
     literature-anchored, not tuned:
       50 %  Mathur & Mukerji (2025): >~50 % serpentinized samples (Vp/Vs 2-2.3) "might have
             low potential to generate hydrogen"
       70 %  Maffione et al. (2014): magnetite production rises sharply after 60-70 %
     Templeton et al. (2024, Oman): net H2 from partially serpentinized rock at depth; fully
     serpentinized near-surface rock mostly consumes H2. Classes are relative residual
     potential, NOT H2 quantity.
  5. Monte Carlo per locality (USGS-style probabilistic reporting):
       - bootstrap over samples  -> natural variability within the locality
       - ONE shared error draw per locality and method -> systematic method error
         (predicted: model sigma; LOI-derived: 10 %; measured: 5 %; last two assumed)
     Outputs: P10/P50/P90 of the median, P(median >= 50/70 %), and the expected
     fraction of samples >= 50/70 % (robust for bimodal localities). Not computed for n < 5.
  6. Locality summary, published H2 occurrences overlay, map.

Run:  python india_analysis.py
Out:  results_india/
"""
import json
import os

import joblib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from models import ClippedModel  # noqa: F401  (needed to load the saved model)

INDIA_FILE = "data/India_Extended_Dataset_final.xlsx"
ANDAMAN_FILE = "data/andaman_saha2018_loi.csv"
TIDDING_LOI_FILE = "data/tidding_mayodia_singh2022_loi.csv"
DUTT_LOI_FILE = "data/tidding_dutt2021_loi.csv"
AO_LOI_FILE = "data/nagaland_ao2022_loi.csv"
DWIVEDI_LOI_FILE = "data/simlipal_dwivedi2022_loi.csv"
SUKINDA_LOI_FILE = "data/sukinda_nayak2023_loi.csv"
SINGH_GJ4629_FILE = "data/singh2022_gj4629_loi.csv"   # Province given per row in the file
SURU_LOI_FILE = "data/suru_bhat2019_loi.csv"
EXCLUDED_TIERS = ["source_not_found", "excluded_invalid"]
REPLACED_BY_LOI = ["Dutt et al. 2021", "Ao et al., 2021", "Dwivedi et al. 2022"]   # dataset rows re-derived from the paper's LOI table
WRONG_K = ["Kapawar et al. 2026"]        # dataset Mag_Sus column holds S %, not susceptibility
COORD_FILE = "data/sample_coordinates.csv"
H2_FILE = "data/india_h2_occurrences.csv"
SOURCE_FILE = "data/source_status.csv"
LOC_FILE = "data/india_localities.csv"
NIDAR_DAS = "Nidar xenoliths (Das 2015)"
BOUNDARY = "data/india-soi.geojson"
MODEL = "results/model_density_only.joblib"
OUT = "results_india"

ULTRAMAFIC_WORDS = ["dunite", "harzburgite", "lherzolite", "peridotite", "serpentinite",
                    "ultramafic"]
KIMBERLITE_WORDS = ["kimberlite", "orangeite"]
H2O_SERPENTINE = 12.8   # wt% H2O: mid-range of ideal antigorite (12.3) and lizardite/chrysotile (13.0)
LOW, HIGH = 50, 70      # stage thresholds (literature-anchored; tested +-10 %)
STAGE_NAMES = ["Partial", "Transitional", "Advanced"]
SIGMA_MEASURED = 5.0    # assumed 1-sigma of petrographic / modal estimates (%)
# LOI -> s error: RMSE of the chosen constant against same-piece thin sections in IODP Hole
# U1601C (validation_u1601c.py); falls back to 10 % if that script has not been run.
try:
    _loi = pd.read_csv("results/u1601c_loi_summary.csv")
    SIGMA_LOI = float(_loi.loc[(_loi["case"] == "fixed") &
                               (_loi["H2O_constant_wt%"] == H2O_SERPENTINE), "RMSE"].iloc[0])
except (FileNotFoundError, IndexError):
    SIGMA_LOI = 10.0
# density-prediction error: the larger of the training LOSO RMSE and the out-of-study RMSE
# on U1601C (bulk density, pairs <= 1 m)
try:
    _den = pd.read_csv("results/u1601c_density_summary.csv")
    EXTERNAL_RMSE = float(_den.loc[_den["max_pair_distance_m"] == 1.0, "RMSE_bulk"].iloc[0])
except (FileNotFoundError, IndexError):
    EXTERNAL_RMSE = 0.0
N_MC = 5000
MIN_N_MC = 5            # no probabilities for localities with fewer samples
SOURCE_STYLE = {"measured": ("o", "k"), "LOI-derived": ("^", "royalblue"),
                "predicted": ("o", "red")}


def rock_class(rock):
    r = str(rock).lower()
    if any(w in r for w in KIMBERLITE_WORDS):
        return "Kimberlite"
    if any(w in r for w in ULTRAMAFIC_WORDS):
        return "Ultramafic"
    return "Excluded"


def stage(s, low=LOW, high=HIGH):
    return pd.cut(s, [-0.1, low, high, 100.1], labels=STAGE_NAMES)


# ---------------------------------------------------------------- data
def load_india():
    d = pd.read_excel(INDIA_FILE)
    d = d.rename(columns={"Bulk_Density_gcc": "rho", "Serp_pct": "s_measured",
                          "Mag_Sus (10^-6 C.G.S)": "K_cgs_1e-6"})
    d["rock_class"] = d["Rock_Type"].map(rock_class)
    src = pd.read_csv(SOURCE_FILE).set_index("Reference")
    d["tier"] = d["Reference"].map(src["tier"]).fillna("not_listed")
    d["citation"] = d["Reference"].map(src["citation_corrected"]).fillna(d["Reference"])
    d["doi_corrected"] = d["Reference"].map(src["doi_corrected"])
    lost = d["tier"].isin(EXCLUDED_TIERS)
    print(f"Excluded (source not found / invalid values): {lost.sum()} rows "
          f"({', '.join(sorted(d.loc[lost, 'Reference'].unique()))})")
    d = d.loc[~lost].reset_index(drop=True)
    rep = d["Reference"].isin(REPLACED_BY_LOI)
    print(f"Replaced by verified LOI tables: {rep.sum()} rows ({', '.join(REPLACED_BY_LOI)})")
    d = d.loc[~rep].reset_index(drop=True)
    d.loc[d["Reference"].isin(WRONG_K), "K_cgs_1e-6"] = np.nan
    das = d["Reference"] == "Das et al. 2015"
    d.loc[das, "Province"] = NIDAR_DAS
    keep = (d["rock_class"] != "Excluded") & (d["rho"].notna() | d["s_measured"].notna())
    print(f"India rows: {len(d)} | kept: {keep.sum()} | removed: {(~keep).sum()}")
    d.loc[~keep].groupby("Rock_Type").size().sort_values(ascending=False) \
        .to_csv(f"{OUT}/removed_rows_by_rocktype.csv", header=["n"])
    d = d.loc[keep].reset_index(drop=True)
    d["K_SI"] = d["K_cgs_1e-6"] * 4 * np.pi * 1e-6   # 1e-6 cgs -> SI
    return d


LOI_SETS = [   # file, Province, District, State, Rock_Type, Reference, citation
    (ANDAMAN_FILE, "Andaman Ophiolite", "South Andaman", "Andaman and Nicobar Islands",
     "Serpentinized dunite (Badmash Pahar)", "Saha et al. 2018",
     "Saha et al. (2018) Geosci. Front. 9:1755-1775"),
    (AO_LOI_FILE, "Nagaland Ophiolite Complex", "northernmost NOC", "Nagaland",
     "Mantle peridotite (dunite / harzburgite / lherzolite)", "Ao et al., 2021",
     "Ao & Satyanarayanan (2022) Geol. J. 57(2)"),
    (DWIVEDI_LOI_FILE, "Simlipal (Mayurbhanj)", "Mayurbhanj", "Odisha",
     "Olivine-cumulate lherzolite", "Dwivedi et al. 2022",
     "Dwivedi, Jafri, Srinivasa Sarma, Tripathi, Parthasarathy & Pandey (2022) Int. J. Earth Sci."),
    (SINGH_GJ4629_FILE, None, "", "Manipur / Nagaland / Arunachal Pradesh",
     "Mantle peridotite (harzburgite / lherzolite / dunite)", "Singh, Chung & Somerville 2022",
     "Singh, Chung & Somerville (2022) Geol. J. 57(12):4886-4919"),
    (SURU_LOI_FILE, "Suru Valley ophiolite (Ladakh)", "Kargil", "Ladakh",
     "Serpentinized spinel harzburgite", "Bhat et al. 2019",
     "Bhat, Ahmad & Subba Rao (2019) Geochemistry 79(1):78-93"),
    (SUKINDA_LOI_FILE, "Sukinda ultramafic complex", "Jajpur", "Odisha",
     "Dunite (chromite-bearing)", "Nayak et al. 2023",
     "Nayak, Das & Misra (2023) Minerals 13(11):1440"),
    (DUTT_LOI_FILE, "Tidding-Mayodia ophiolites", "Anjaw / Dibang Valley",
     "Arunachal Pradesh", "Serpentinized harzburgite / dunite", "Dutt et al. 2021",
     "Dutt, Singh, Srivastava & Oinam (2021) Geol. J."),
    (TIDDING_LOI_FILE, "Tidding-Mayodia ophiolites", "Anjaw / Dibang Valley",
     "Arunachal Pradesh", "Serpentinized harzburgite / dunite", "Singh et al. 2022",
     "Singh, Dutt, Nayak et al. (2022) Geol. J. 57(2):514-536"),
]


def load_loi():
    """Verified LOI sets -> s = LOI / H2O_serpentine x 100 (degree of hydration)."""
    out = []
    for f, prov, dist, state, rock, ref, cit in LOI_SETS:
        a = pd.read_csv(f)
        a["s_loi"] = np.clip(a["LOI_wt_pct"] / H2O_SERPENTINE * 100, 0, 100)
        if prov is not None:
            a["Province"] = prov
        a["District"], a["State"], a["Rock_Type"] = dist, state, rock
        a["rock_class"], a["Reference"], a["tier"], a["citation"] = \
            "Ultramafic", ref, "verified", cit
        print(f"LOI samples added: {ref} n={len(a)} "
              f"(s_LOI {a.s_loi.min():.0f}-{a.s_loi.max():.0f}%)")
        out.append(a)
    return pd.concat(out, ignore_index=True)


def split_manipur(d):
    """Khuman & Ibotombi (2022) samples lie in two areas ~80 km apart -> two localities."""
    c = pd.read_csv(COORD_FILE).set_index("Sample_ID")
    m = d["Reference"] == "Khuman et al. 2022"
    lat = d.loc[m, "Sample_ID"].map(c["lat"])
    d.loc[m, "Province"] = np.where(lat < 24.7, "Manipur Ophiolite (south)",
                                    "Manipur Ophiolite (north)")
    return d


def predict_density(d):
    b = joblib.load(MODEL)
    ok = d["rho"].notna()
    preds = np.array([m.predict(d.loc[ok, ["rho"]].to_numpy(float)) for m in b["ensemble"]])
    d["s_pred"], d["s_pred_sigma"] = np.nan, np.nan
    d.loc[ok, "s_pred"] = preds.mean(0)
    model_err = max(b["loso_rmse"], EXTERNAL_RMSE)
    d.loc[ok, "s_pred_sigma"] = np.sqrt(preds.std(0) ** 2 + model_err ** 2)
    return d


def final_value(d):
    d["s_final"], d["s_source"] = np.nan, ""
    for col, name in [("s_pred", "predicted"), ("s_loi", "LOI-derived"),
                      ("s_measured", "measured")]:          # later = higher priority
        use = d[col].notna()
        if name == "predicted":
            use &= d["rock_class"] == "Ultramafic"
        d.loc[use, "s_final"], d.loc[use, "s_source"] = d.loc[use, col], name
    d = d[d["s_final"].notna()].copy()
    d["stage"] = stage(d["s_final"])
    return d


# ---------------------------------------------------------------- summaries
def locality_summary(d):
    g = d.groupby("Province")
    s = pd.DataFrame({
        "rock_class": g["rock_class"].agg(lambda x: x.mode()[0]),
        "n": g.size(),
        "n_measured": g["s_source"].agg(lambda x: (x == "measured").sum()),
        "n_LOI": g["s_source"].agg(lambda x: (x == "LOI-derived").sum()),
        "n_predicted": g["s_source"].agg(lambda x: (x == "predicted").sum()),
        "s_median": g["s_final"].median(),
        "s_q25": g["s_final"].quantile(0.25),
        "s_q75": g["s_final"].quantile(0.75),
        "frac_transitional": g["stage"].agg(lambda x: (x == STAGE_NAMES[1]).mean()),
        "references": g["Reference"].agg(lambda x: "; ".join(sorted(set(x)))),
    }).reset_index()
    s["stage_of_median"] = stage(s["s_median"])
    rank = ["source_not_found", "citation_suspect", "citation_confirmed", "verified"]
    s["weakest_tier"] = s["Province"].map(
        d.groupby("Province")["tier"].agg(lambda x: min(x, key=rank.index)))
    s["citations"] = s["Province"].map(
        d.groupby("Province")["citation"].agg(lambda x: "; ".join(sorted(set(x)))))
    status = pd.read_csv(SOURCE_FILE).set_index("Reference")["status"]
    s["source_check"] = s["references"].map(
        lambda refs: " | ".join(f"{r}: {status.get(r, 'not listed')}" for r in refs.split("; ")))
    s = s.merge(pd.read_csv(LOC_FILE), on="Province", how="left")
    s.round(2).to_csv(f"{OUT}/india_locality_summary.csv", index=False)
    return s


def monte_carlo(d, s):
    """Bootstrap samples + one shared (systematic) error draw per method -> locality median."""
    rng = np.random.default_rng(42)
    methods = ["measured", "LOI-derived", "predicted"]
    sig = np.select([d["s_source"] == "measured", d["s_source"] == "LOI-derived"],
                    [SIGMA_MEASURED, SIGMA_LOI], default=np.nan)
    sig = np.where(np.isnan(sig), d["s_pred_sigma"], sig)
    rows, med_all = [], {}
    for prov in s["Province"]:
        m = (d["Province"] == prov).values
        val, sg = d.loc[m, "s_final"].to_numpy(), sig[m]
        meth = d.loc[m, "s_source"].map(methods.index).to_numpy()
        idx = rng.integers(0, len(val), (N_MC, len(val)))
        z = rng.normal(0, 1, (N_MC, len(methods)))            # shared per method
        draws = np.clip(val[idx] + z[np.arange(N_MC)[:, None], meth[idx]] * sg[idx], 0, 100)
        med = np.median(draws, axis=1)
        f50, f70 = (draws >= LOW).mean(axis=1), (draws >= HIGH).mean(axis=1)
        if len(val) < MIN_N_MC:      # too few samples: bootstrap cannot represent spread
            med = np.full(N_MC, np.nan)
        med_all[prov] = med
        rows.append({"Province": prov, "median_P10": np.percentile(med, 10),
                     "median_P50": np.percentile(med, 50), "median_P90": np.percentile(med, 90),
                     "P_ge_50": np.nan if np.isnan(med).all() else (med >= LOW).mean(),
                     "P_ge_70": np.nan if np.isnan(med).all() else (med >= HIGH).mean(),
                     "frac_ge_50": np.nan if np.isnan(med).all() else f50.mean(),
                     "frac_ge_70": np.nan if np.isnan(med).all() else f70.mean()})
    mc = pd.DataFrame(rows)
    np.savez(f"{OUT}/mc_medians.npz", **med_all)
    s = s.merge(mc, on="Province")
    s.round(3).to_csv(f"{OUT}/india_locality_summary.csv", index=False)
    print(mc.round(2).to_string(index=False))
    return s


def loi_constant_sensitivity(d):
    """LOI -> s depends on the assumed H2O content: 12.3 (antigorite), 12.8 (used here),
    13.0 (lizardite/chrysotile) wt%, and the (100/18) x LOI relation used by Ao &
    Satyanarayanan (2022), attributed there to Parkinson & Pearce (1998)."""
    rows = []
    for prov, g in d[d["s_source"] == "LOI-derived"].groupby("Province"):
        for const in (12.3, 12.8, 13.0, 14.45, 18.0):
            s = np.clip(g["LOI_wt_pct"] / const * 100, 0, 100)
            rows.append({"Province": prov, "H2O_constant_wt%": const, "n": len(g),
                         "median_s": s.median(), "frac_ge_50": (s >= LOW).mean(),
                         "frac_ge_70": (s >= HIGH).mean()})
    t = pd.DataFrame(rows).round(2)
    t.to_csv(f"{OUT}/loi_constant_sensitivity.csv", index=False)
    print("LOI constant sensitivity (12.3 / 12.8 / 13.0 / 18 wt%):\n" + t.to_string(index=False))


def threshold_sensitivity(s):
    """Does a province's stage change if the 50/70 % thresholds move by +-10 %?"""
    rows = []
    for low in (40, 50, 60):
        for high in (60, 70, 80):
            if low >= high:
                continue
            st = stage(s["s_median"], low, high)
            rows.append({"low": low, "high": high,
                         **dict(zip(s["Province"], st.astype(str)))})
    t = pd.DataFrame(rows)
    t.to_csv(f"{OUT}/stage_threshold_sensitivity.csv", index=False)
    changed = [p for p in s["Province"] if t[p].nunique() > 1]
    print(f"Threshold sensitivity (low 40-60, high 60-80): stage changes for {changed or 'none'}")


# ---------------------------------------------------------------- figure
def plot_boundary(ax):
    for f in json.load(open(BOUNDARY))["features"]:
        geom = f["geometry"]
        polys = geom["coordinates"] if geom["type"] == "MultiPolygon" else [geom["coordinates"]]
        for poly in polys:
            ring = np.array(poly[0])
            ax.fill(ring[:, 0], ring[:, 1], color="#f2f2f2", ec="#555555", lw=0.5, zorder=0)


def plot_map(d, s):
    fig = plt.figure(figsize=(14, 7.4))
    ax = fig.add_axes([0.05, 0.08, 0.36, 0.84])
    plot_boundary(ax)
    cmap, norm = plt.cm.viridis, plt.Normalize(0, 100)
    for _, r in s.iterrows():
        marker = "s" if r["rock_class"] == "Kimberlite" else "o"
        edge = ("red" if r["n_predicted"] == r["n"] else
                "royalblue" if r["n_LOI"] == r["n"] else "black")
        ax.scatter(r["lon"], r["lat"], s=60 + 12 * r["n"], c=[cmap(norm(r["s_median"]))],
                   marker=marker, edgecolor=edge, lw=1.4, zorder=3)
        off = (6, -11) if r["Province"] in (NIDAR_DAS, "Sukinda ultramafic complex") else (6, 4)
        left = r["Province"] == "Manipur Ophiolite (LOI)"
        ax.annotate(r["Locality"].split(" (")[0], (r["lon"], r["lat"]),
                    xytext=(-8, -3) if left else off, ha="right" if left else "left",
                    textcoords="offset points", fontsize=7)
    h2 = pd.read_csv(H2_FILE).dropna(subset=["lat", "lon"])
    meas = h2["status"].str.startswith("measured")
    ax.scatter(h2.loc[meas, "lon"], h2.loc[meas, "lat"], marker="*", s=140, c="orange",
               edgecolor="k", lw=0.6, zorder=4)
    ax.scatter(h2.loc[~meas, "lon"], h2.loc[~meas, "lat"], marker="*", s=140, c="white",
               edgecolor="darkorange", lw=1.2, zorder=4)
    cax = fig.add_axes([0.42, 0.30, 0.010, 0.40])
    fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax,
                 label="Median serpentinization (%)")
    legend = [("o", "grey", "k", "Ultramafic, measured s"),
              ("o", "grey", "royalblue", "Ultramafic, LOI-derived s"),
              ("o", "white", "red", "Ultramafic, predicted from density"),
              ("s", "grey", "k", "Kimberlite"),
              ("*", "orange", "k", "H$_2$ measured (granite hot spring)"),
              ("*", "white", "darkorange", "H$_2$ detected, no value")]
    if not (s["rock_class"] == "Kimberlite").any():
        legend = [x for x in legend if x[3] != "Kimberlite"]
    for m, c, e, lab in legend:
        ax.scatter([], [], marker=m, c=c, edgecolor=e, lw=1.2, s=50, label=lab)
    ax.legend(loc="lower left", fontsize=6.5, frameon=True)
    ax.set_xlim(67, 101); ax.set_ylim(6, 37.5); ax.set_aspect("equal")
    ax.set_xlabel("Longitude (°E)"); ax.set_ylabel("Latitude (°N)")
    ax.set_title("(a) Serpentinization source layer and published H$_2$ reports", fontsize=10)

    ax2 = fig.add_axes([0.63, 0.12, 0.29, 0.76])
    srt = s.sort_values("s_median")
    kimb = srt.loc[srt["rock_class"] == "Kimberlite", "Province"].tolist()
    order = kimb + srt.loc[srt["rock_class"] != "Kimberlite", "Province"].tolist()
    for lo_, hi_, c in [(0, LOW, "#4c72b0"), (LOW, HIGH, "#dd8452"), (HIGH, 100, "#55a868")]:
        ax2.axvspan(lo_, hi_, color=c, alpha=0.13)
    for i, prov in enumerate(order):
        g = d[d["Province"] == prov]
        y = i + np.random.default_rng(i).uniform(-0.15, 0.15, len(g))
        for src, (mk, col) in SOURCE_STYLE.items():
            m = (g["s_source"] == src).values
            if not m.any():
                continue
            filled = src == "measured"
            ax2.scatter(g["s_final"].values[m], y[m], marker=mk, s=20, zorder=3,
                        facecolor=col if filled else "none", edgecolor=col)
            if src == "predicted":
                ax2.errorbar(g["s_final"].values[m], y[m], xerr=g["s_pred_sigma"].values[m],
                             fmt="none", ecolor="red", alpha=0.35, lw=0.8)
        ax2.plot(np.median(g["s_final"]), i, "|", c="k", ms=16, mew=2)
    pr = s.set_index("Province")
    for i, prov in enumerate(order):
        txt = ("n < 5" if np.isnan(pr.loc[prov, "P_ge_50"]) else
               f"{pr.loc[prov, 'P_ge_50']:.2f} / {pr.loc[prov, 'P_ge_70']:.2f}")
        ax2.text(1.02, i, txt,
                 transform=ax2.get_yaxis_transform(), va="center", fontsize=7.5)
    ax2.text(1.02, len(order) - 0.45, "P(≥50%) / P(≥70%)", transform=ax2.get_yaxis_transform(),
             va="bottom", fontsize=7.5, fontweight="bold")
    if kimb:
        ax2.axhline(len(kimb) - 0.5, color="k", lw=0.8, ls="--")
        ax2.text(1, len(kimb) - 0.58, "kimberlites: outside model domain, not ranked",
                 ha="left", va="top", fontsize=7, style="italic")
    mark = {"citation_suspect": " *", "citation_confirmed": "", "verified": " ✓"}
    ax2.set_yticks(range(len(order)))
    ax2.set_yticklabels([f"{p} (n={(d.Province == p).sum()}){mark.get(pr.loc[p, 'weakest_tier'], '')}"
                         for p in order], fontsize=8)
    fig.text(0.63, 0.012, "✓ values verified against source table;  * citation suspect "
             "(see data/source_status.csv)", fontsize=7)
    ax2.set_xlim(-2, 102); ax2.set_ylim(-0.6, len(order) - 0.4)
    ax2.set_xlabel("Serpentinization (%)")
    for x, t in [(LOW / 2, "Partial"), ((LOW + HIGH) / 2, "Transitional"),
                 ((HIGH + 100) / 2, "Advanced")]:
        ax2.text(x, 1.01, t, ha="center", va="bottom", fontsize=8,
                 transform=ax2.get_xaxis_transform())
    ax2.set_title("(b) ● measured  △ LOI-derived  ○ predicted ±1σ  | median",
                  fontsize=10, pad=18)
    fig.savefig(f"{OUT}/Fig_India_map.png", dpi=300)
    plt.close(fig)


def main():
    os.makedirs(OUT, exist_ok=True)
    d = split_manipur(predict_density(load_india()))
    d = final_value(pd.concat([d, load_loi()], ignore_index=True))
    d[["Sample_ID", "Province", "District", "State", "Rock_Type", "rock_class", "rho",
       "K_SI", "LOI_wt_pct", "s_measured", "s_loi", "s_pred", "s_pred_sigma", "s_final",
       "s_source", "stage", "Reference"]].round(4).to_csv(f"{OUT}/india_samples_final.csv",
                                                           index=False)
    s = locality_summary(d)
    print(s[["Province", "n", "n_measured", "n_LOI", "n_predicted", "s_median",
             "stage_of_median"]].round(1).to_string(index=False))
    threshold_sensitivity(s)
    loi_constant_sensitivity(d)
    s = monte_carlo(d, s)
    plot_map(d, s)
    print(f"Saved tables + Fig_India_map.png to ./{OUT}")


if __name__ == "__main__":
    main()
