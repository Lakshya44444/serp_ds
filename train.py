"""
Step 2 - Train and validate models that predict % serpentinization (s).

Validation = Leave-One-Study-Out (LOSO): every study (= a different geologic
locality) is held out once. This mimics applying the model to a NEW region
such as India, and is much stricter than random K-fold.

Outputs (in ./results):
  metrics.csv              LOSO + random-CV scores for every model / feature set
  model_<featureset>.joblib  final fitted model (best LOSO RMSE) + bootstrap ensemble
  fig_pred_vs_true_<fs>.png  LOSO predictions vs. measured s
  fig_rho_logK_surface.png   learned s(rho, logK) surface
"""
import os
import sys
import warnings

import joblib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.base import clone
from sklearn.ensemble import HistGradientBoostingRegressor, RandomForestRegressor
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import RBF, WhiteKernel, ConstantKernel
from sklearn.linear_model import LinearRegression
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.model_selection import KFold, LeaveOneGroupOut
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import PolynomialFeatures, StandardScaler

from data_prep import FEATURE_SETS, load_clean, subset
from models import ClippedModel, PaperDensityEq

warnings.filterwarnings("ignore")
SEED = 42
OUT = "results"
os.makedirs(OUT, exist_ok=True)


def get_models(n_features):
    gp_kernel = ConstantKernel(1.0) * RBF(length_scale=np.ones(n_features)) + WhiteKernel(0.1)
    return {
        "Linear": make_pipeline(StandardScaler(), LinearRegression()),
        "Poly2": make_pipeline(StandardScaler(), PolynomialFeatures(2), LinearRegression()),
        "RandomForest": RandomForestRegressor(n_estimators=400, min_samples_leaf=3,
                                              random_state=SEED, n_jobs=-1),
        "GradBoost": HistGradientBoostingRegressor(max_depth=3, learning_rate=0.05,
                                                   max_iter=300, min_samples_leaf=10,
                                                   random_state=SEED),
        "GaussProc": make_pipeline(StandardScaler(),
                                   GaussianProcessRegressor(gp_kernel, normalize_y=True,
                                                            random_state=SEED)),
    }


def scores(y, p):
    return dict(RMSE=np.sqrt(mean_squared_error(y, p)),
                MAE=mean_absolute_error(y, p),
                R2=r2_score(y, p))


def cross_val_predict_custom(model, X, y, splitter, groups=None):
    pred = np.full(len(y), np.nan)
    for tr, te in splitter.split(X, y, groups):
        m = ClippedModel(clone(model) if not isinstance(model, PaperDensityEq) else model)
        pred[te] = m.fit(X[tr], y[tr]).predict(X[te])
    return pred


def bootstrap_ensemble(model, X, y, n_boot=30):
    """Fit n_boot copies on resampled data -> spread = prediction uncertainty."""
    rng = np.random.default_rng(SEED)
    ens = []
    for _ in range(n_boot):
        idx = rng.integers(0, len(y), len(y))
        ens.append(ClippedModel(clone(model)).fit(X[idx], y[idx]))
    return ens


def plot_pred_vs_true(y, p, groups, title, path):
    fig, ax = plt.subplots(figsize=(5, 5))
    for g in np.unique(groups):
        m = groups == g
        ax.scatter(y[m], p[m], s=14, alpha=0.75, label=g)
    ax.plot([0, 100], [0, 100], "k--", lw=1)
    ax.set_xlim(-2, 102); ax.set_ylim(-2, 102)
    ax.set_xlabel("Measured serpentinization (%)")
    ax.set_ylabel("Predicted serpentinization (%) [LOSO]")
    sc = scores(y, p)
    ax.set_title(f"{title}\nRMSE={sc['RMSE']:.1f}%  R²={sc['R2']:.2f}", fontsize=10)
    ax.legend(fontsize=6, loc="upper left", frameon=False)
    fig.tight_layout(); fig.savefig(path, dpi=200); plt.close(fig)


def plot_surface(ens, df, path):
    rho = np.linspace(2.4, 3.35, 120)
    logk = np.linspace(-4, -0.6, 120)
    R, L = np.meshgrid(rho, logk)
    Xg = np.c_[R.ravel(), L.ravel()]
    S = np.mean([m.predict(Xg) for m in ens], axis=0).reshape(R.shape)
    fig, ax = plt.subplots(figsize=(6, 4.5))
    cf = ax.contourf(R, L, S, levels=np.arange(0, 101, 10), cmap="viridis")
    ax.scatter(df["rho"], df["logK"], c=df["s"], cmap="viridis", vmin=0, vmax=100,
               edgecolor="k", lw=0.3, s=16)
    fig.colorbar(cf, label="Predicted serpentinization (%)")
    ax.set_xlabel("Bulk density (g/cm³)"); ax.set_ylabel("log10 magnetic susceptibility (SI)")
    ax.set_title("Learned s(ρ, K) surface; dots = measured samples", fontsize=10)
    fig.tight_layout(); fig.savefig(path, dpi=200); plt.close(fig)


def circularity_test(raw_path):
    """Linear density model, LOSO: with vs without density-derived targets.
    If derived targets inflate the score, the published-style evaluation is circular."""
    rows = []
    for keep in (True, False):
        df = subset(load_clean(raw_path, verbose=False, keep_derived=keep), ["rho"])
        X, y, g = df[["rho"]].to_numpy(float), df["s"].to_numpy(float), df["ref"].to_numpy()
        p = cross_val_predict_custom(make_pipeline(StandardScaler(), LinearRegression()),
                                     X, y, LeaveOneGroupOut(), g)
        for name, m in [("all targets", np.ones(len(y), bool)),
                        ("density-derived only", df["s_derived"].to_numpy()),
                        ("measured only", ~df["s_derived"].to_numpy())]:
            if m.any():
                rows.append(dict(training_set="with derived" if keep else "measured only",
                                 evaluated_on=name, n=int(m.sum()), **scores(y[m], p[m])))
    out = pd.DataFrame(rows).round(3)
    out.to_csv(f"{OUT}/circularity_test.csv", index=False)
    print("\n=== circularity test (linear density model, LOSO)\n" + out.to_string(index=False))


def per_study_errors(y, p, g, fs_name, model_name):
    """Fold-wise LOSO error: one row per held-out study."""
    rows = [dict(feature_set=fs_name, model=model_name, held_out_study=s, n=int((g == s).sum()),
                 RMSE=np.sqrt(mean_squared_error(y[g == s], p[g == s])),
                 bias=float(np.mean(p[g == s] - y[g == s]))) for s in np.unique(g)]
    return rows


def main(raw_path):
    df_all = load_clean(raw_path)
    rows, fold_rows = [], []
    for fs_name, feats in FEATURE_SETS.items():
        df = subset(df_all, feats)
        X, y, g = df[feats].to_numpy(float), df["s"].to_numpy(float), df["ref"].to_numpy()
        models = get_models(len(feats))
        if feats[0] == "rho":
            models["PaperEq(Table3)"] = PaperDensityEq()

        print(f"\n=== {fs_name}  features={feats}  n={len(y)}  studies={len(set(g))}")
        loso_preds = {}
        for name, mdl in models.items():
            p_loso = cross_val_predict_custom(mdl, X, y, LeaveOneGroupOut(), g)
            p_rand = cross_val_predict_custom(mdl, X, y, KFold(5, shuffle=True, random_state=SEED))
            s_l, s_r = scores(y, p_loso), scores(y, p_rand)
            loso_preds[name] = p_loso
            rows.append(dict(feature_set=fs_name, model=name, n=len(y),
                             LOSO_RMSE=s_l["RMSE"], LOSO_MAE=s_l["MAE"], LOSO_R2=s_l["R2"],
                             KFold_RMSE=s_r["RMSE"], KFold_R2=s_r["R2"]))
            print(f"  {name:16s} LOSO RMSE={s_l['RMSE']:5.1f}  R2={s_l['R2']:5.2f} | "
                  f"5-fold RMSE={s_r['RMSE']:5.1f}  R2={s_r['R2']:5.2f}")

        # choose best trainable model by LOSO RMSE
        trainable = {k: v for k, v in models.items() if k != "PaperEq(Table3)"}
        best = min(trainable, key=lambda k: np.sqrt(mean_squared_error(y, loso_preds[k])))
        print(f"  -> best: {best}")
        fold_rows += per_study_errors(y, loso_preds[best], g, fs_name, best)
        ens = bootstrap_ensemble(trainable[best], X, y)
        loso_rmse = float(np.sqrt(mean_squared_error(y, loso_preds[best])))
        joblib.dump(dict(features=feats, model_name=best, ensemble=ens, loso_rmse=loso_rmse,
                         train_range={f: (df[f].min(), df[f].max()) for f in feats}),
                    f"{OUT}/model_{fs_name}.joblib")
        pd.DataFrame({"study": g, "s_measured": y, "s_loso": loso_preds[best], "model": best}).to_csv(
            f"{OUT}/loso_predictions_{fs_name}.csv", index=False)
        plot_pred_vs_true(y, loso_preds[best], g, f"{fs_name}: {best}",
                          f"{OUT}/fig_pred_vs_true_{fs_name}.png")
        if fs_name == "density_magnetic":
            plot_surface(ens, df, f"{OUT}/fig_rho_logK_surface.png")

    # same-sample comparison: does adding logK or Vp, Vs help, or is it only the subset?
    same = []
    for fs_name, feats in FEATURE_SETS.items():
        if fs_name == "density_only":
            continue
        df = subset(df_all, feats)
        y, g = df["s"].to_numpy(float), df["ref"].to_numpy()
        for lab, cols, mdl in [("density only, linear", ["rho"], LinearRegression()),
                               ("density only, equation (1)", ["rho"], PaperDensityEq()),
                               (f"{'+'.join(feats)}, linear", feats, LinearRegression()),
                               (f"{'+'.join(feats)}, Gaussian process", feats,
                                get_models(len(feats))["GaussProc"])]:
            p = cross_val_predict_custom(mdl, df[cols].to_numpy(float), y, LeaveOneGroupOut(), g)
            sc = scores(y, p)
            same.append(dict(subset=fs_name, n=len(y), studies=len(set(g)), predictors=lab,
                             LOSO_RMSE=sc["RMSE"], LOSO_R2=sc["R2"]))
    pd.DataFrame(same).round(3).to_csv(f"{OUT}/same_sample_comparison.csv", index=False)
    print(pd.DataFrame(same).round(2).to_string(index=False))

    pd.DataFrame(rows).round(3).to_csv(f"{OUT}/metrics.csv", index=False)
    pd.DataFrame(fold_rows).round(2).to_csv(f"{OUT}/loso_per_study.csv", index=False)
    circularity_test(raw_path)
    print(f"\nSaved metrics and models to ./{OUT}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "data/Final_Table_RP_Props_Github.xlsx")
