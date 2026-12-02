"""
Step 2b - Independent checks on IODP Exp. 399 Hole U1601C (Lissenberg et al. 2024).
This hole is NOT in the training compilation, so it tests transfer to a new study.

  A. LOI calibration: same-piece pairs of bulk-rock LOI (Table S3) and thin-section
     serpentinization (Table S10) -> best-fit H2O constant for s = LOI / k x 100, its
     leave-one-out error, and the error of fixed constants (12.3, 12.8, 13.0, 18 wt%).
  B. Density model: thin sections paired with the nearest density sample in the same core
     (Table S9) -> RMSE / bias of the global density model at several pairing distances,
     compared with a constant-mean baseline.

Run after train.py:  python validation_u1601c.py
Out: results/u1601c_loi_calibration.csv, results/u1601c_loi_summary.csv,
     results/u1601c_density_test.csv, results/u1601c_density_summary.csv,
     results/fig_u1601c_validation.png
"""
import joblib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from models import ClippedModel  # noqa: F401  (needed to load the saved model)

D = "data/u1601c/"
OUT = "results/"
PAIR_TOL_LOI = 0.05                     # m: LOI and thin section from the same piece
PAIR_TOLS_DENSITY = (0.15, 0.5, 1.0, 1.5)  # m: density sample in the same core
FIXED_K = (12.3, 12.8, 13.0, 18.0)


def s_from_loi(loi, k):
    return np.clip(loi / k * 100, 0, 100)


def rmse(e):
    return float(np.sqrt(np.mean(np.square(e))))


def loi_calibration(ts):
    s3 = pd.read_csv(D + "s3_bulk_loi.csv")
    rows = []
    for _, r in s3.iterrows():
        j = (ts["depth_mbsf"] - r["depth_mbsf"]).abs().idxmin()
        rows.append({**r.to_dict(), "thin_section": ts.loc[j, "thin_section"],
                     "serp_pct_thin_section": ts.loc[j, "serp_pct_thin_section"],
                     "pair_distance_m": abs(ts.loc[j, "depth_mbsf"] - r["depth_mbsf"])})
    p = pd.DataFrame(rows)
    p = p[p["pair_distance_m"] <= PAIR_TOL_LOI].reset_index(drop=True)
    y, loi = p["serp_pct_thin_section"].to_numpy(), p["LOI_wt_pct"].to_numpy()

    ks = np.arange(11.0, 20.0001, 0.05)
    best = lambda l, t: ks[int(np.argmin([rmse(s_from_loi(l, k) - t) for k in ks]))]
    k_best = best(loi, y)
    loo = np.array([s_from_loi(loi[i], best(np.delete(loi, i), np.delete(y, i))) - y[i]
                    for i in range(len(y))])
    summary = [{"H2O_constant_wt%": round(float(k_best), 2), "case": "best fit (leave-one-out)",
                "n": len(y), "RMSE": rmse(loo), "bias": float(loo.mean())}]
    for k in FIXED_K:
        e = s_from_loi(loi, k) - y
        summary.append({"H2O_constant_wt%": k, "case": "fixed", "n": len(y),
                        "RMSE": rmse(e), "bias": float(e.mean())})
    p["implied_H2O_wt%"] = p["LOI_wt_pct"] / (p["serp_pct_thin_section"] / 100)
    p.round(3).to_csv(OUT + "u1601c_loi_calibration.csv", index=False)
    s = pd.DataFrame(summary).round(2)
    s.to_csv(OUT + "u1601c_loi_summary.csv", index=False)
    print(f"A. LOI calibration (n={len(y)}, r={np.corrcoef(loi, y)[0, 1]:.2f}; "
          f"implied H2O median {p['implied_H2O_wt%'].median():.2f} wt%)\n" + s.to_string(index=False))
    return p, k_best


def density_test(ts):
    s9 = pd.read_csv(D + "s9_density.csv")
    s9["core"] = s9["section"].str.extract(r"^(\d+R)")[0]
    ts = ts.assign(core=ts["interval"].str.extract(r"U1601C-(\d+R)")[0])
    b = joblib.load(OUT + "model_density_only.joblib")
    pred = lambda x: np.mean([m.predict(np.asarray(x, float).reshape(-1, 1))
                              for m in b["ensemble"]], axis=0)
    rows = []
    for _, r in ts.iterrows():
        c = s9[s9["core"] == r["core"]]
        if c.empty:
            continue
        j = (c["depth_mbsf"] - r["depth_mbsf"]).abs().idxmin()
        rows.append({"depth_mbsf": r["depth_mbsf"], "thin_section": r["thin_section"],
                     "serp_pct_thin_section": r["serp_pct_thin_section"],
                     "bulk_density_gcc": s9.loc[j, "bulk_density_gcc"],
                     "grain_density_gcc": s9.loc[j, "grain_density_gcc"],
                     "porosity_pct": s9.loc[j, "porosity_pct"],
                     "pair_distance_m": abs(s9.loc[j, "depth_mbsf"] - r["depth_mbsf"])})
    p = pd.DataFrame(rows)
    p["pred_from_bulk"] = pred(p["bulk_density_gcc"])
    p["pred_from_grain"] = pred(p["grain_density_gcc"])
    summary = []
    for tol in PAIR_TOLS_DENSITY:
        q = p[p["pair_distance_m"] <= tol]
        y = q["serp_pct_thin_section"]
        summary.append({"max_pair_distance_m": tol, "n": len(q),
                        "RMSE_bulk": rmse(q["pred_from_bulk"] - y),
                        "bias_bulk": float((q["pred_from_bulk"] - y).mean()),
                        "RMSE_grain": rmse(q["pred_from_grain"] - y),
                        "bias_grain": float((q["pred_from_grain"] - y).mean()),
                        "RMSE_constant_mean": rmse(y.mean() - y)})
    p.round(3).to_csv(OUT + "u1601c_density_test.csv", index=False)
    s = pd.DataFrame(summary).round(2)
    s.to_csv(OUT + "u1601c_density_summary.csv", index=False)
    print("B. Density model on U1601C (training LOSO RMSE "
          f"{b['loso_rmse']:.1f} %)\n" + s.to_string(index=False))
    return p


def figure(lp, k_best, dp):
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.6))
    a1.scatter(lp["LOI_wt_pct"], lp["serp_pct_thin_section"], c="k", s=20, zorder=3)
    x = np.linspace(8, 16.5, 50)
    for k, st in [(12.8, "--"), (k_best, "-"), (18.0, ":")]:
        a1.plot(x, s_from_loi(x, k), st, lw=1.2, label=f"s = LOI / {k:.2f} × 100")
    a1.set_xlabel("LOI (wt%)"); a1.set_ylabel("Thin-section serpentinization (%)")
    a1.set_title(f"(a) LOI vs thin section, same piece (n={len(lp)})", fontsize=10)
    a1.legend(fontsize=8)
    q = dp[dp["pair_distance_m"] <= 1.0]
    sc = a2.scatter(q["serp_pct_thin_section"], q["pred_from_bulk"], c=q["porosity_pct"],
                    cmap="viridis", s=24, edgecolor="k", lw=0.3)
    a2.plot([0, 100], [0, 100], "k--", lw=1)
    a2.set_xlim(30, 102); a2.set_ylim(30, 102)
    fig.colorbar(sc, ax=a2, label="Porosity (%)")
    a2.set_xlabel("Thin-section serpentinization (%)")
    a2.set_ylabel("Predicted from bulk density (%)")
    a2.set_title(f"(b) Density model on U1601C, pairs ≤ 1 m (n={len(q)})", fontsize=10)
    fig.tight_layout(); fig.savefig(OUT + "fig_u1601c_validation.png", dpi=250)
    plt.close(fig)


def main():
    ts = pd.read_csv(D + "s10_thin_section.csv")
    lp, k_best = loi_calibration(ts)
    dp = density_test(ts)
    figure(lp, k_best, dp)
    print("Saved U1601C validation tables and figure to ./results")


if __name__ == "__main__":
    main()
