"""
Step 1 - Load and clean the Mathur & Mukerji (2025, TLE) rock-physics compilation.

Key cleaning decisions (each one is printed so you can report it in the paper):
  1. Drop samples whose % serpentinization was COMPUTED from density
     (Miller & Christensen 1997 formula). Predicting s from density with these
     rows would be circular (target leakage).
  2. Keep only physically valid targets: 0 <= s <= 100.
  3. Magnetic susceptibility is log10-transformed (it spans ~3 orders of magnitude).
  4. Porosity column has text entries -> converted to numbers, bad values -> NaN.
"""
import numpy as np
import pandas as pd

RAW_FILE = "data/Final_Table_RP_Props_Github.xlsx"
R_FORMULA = 0.999   # |r(s, rho)| above which a study is treated as formula-derived

RENAME = {
    "Bulk Density (g/cc)": "rho",
    "Porosity (%)": "phi",
    "Mag. Susc. (K)": "K",
    "Vp (km/s)": "Vp",
    "Vs (km/s)": "Vs",
    "% Serpentinization": "s",
    "% serp formula": "s_method",
    "Lithology": "lith",
    "Reference": "ref",
    "Locality": "locality",
}


def load_clean(path=RAW_FILE, verbose=True, keep_derived=False):
    df = pd.read_excel(path)
    df.columns = [c.strip() for c in df.columns]
    df = df.rename(columns=RENAME)
    log = [f"raw samples: {len(df)}"]

    # text -> number
    for c in ["rho", "phi", "K", "Vp", "Vs", "s"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df["lith"] = df["lith"].astype(str).str.replace("﻿", "").str.strip()
    df["ref"] = df["ref"].astype(str).str.replace("﻿", "").str.strip()

    # 1) remove density-derived targets (leakage)
    derived = df["s_method"].astype(str).str.contains("Miller and Christensen", case=False)
    # 1b) studies with no recorded method whose s is an exact linear function of density
    #     (|r| >= 0.999, n >= 10) were also computed from a density formula
    no_method = df["s_method"].isna() | df["s_method"].astype(str).str.strip().isin(["", "nan", "-"])
    for ref, g in df[no_method & df["s"].notna() & df["rho"].notna()].groupby("ref"):
        if len(g) >= 10 and abs(np.corrcoef(g["rho"], g["s"])[0, 1]) >= R_FORMULA:
            derived |= (df["ref"] == ref) & no_method
            log.append(f"formula-consistent study flagged as derived: {ref} "
                       f"(n={len(g)}, r={np.corrcoef(g['rho'], g['s'])[0, 1]:.4f})")
    df["s_derived"] = derived
    # 1c) targets computed from seismic velocity are circular for the velocity models: always removed
    vel = df["s_method"].astype(str).str.contains("velocity", case=False) & df["s"].notna()
    log.append(f"s derived from velocity (removed): {vel.sum()}")
    df.loc[vel, "s"] = np.nan
    if not keep_derived:
        log.append(f"s derived from density formula (removed from s-target): {derived.sum()}")
        df.loc[derived, "s"] = np.nan

    # 2) valid target range
    bad = df["s"].notna() & ((df["s"] < 0) | (df["s"] > 100))
    log.append(f"s outside 0-100 (removed): {bad.sum()}")
    df.loc[bad, "s"] = np.nan

    # 3) log susceptibility
    df.loc[df["K"] <= 0, "K"] = np.nan
    df["logK"] = np.log10(df["K"])

    # extra seismic features
    df["VpVs"] = df["Vp"] / df["Vs"]
    df["AI"] = df["rho"] * df["Vp"]  # acoustic impedance (g/cc * km/s)

    df = df[df["s"].notna()].reset_index(drop=True)
    log.append(f"samples with a valid, measured s: {len(df)}")
    if verbose:
        print("\n".join("  " + l for l in log))
    return df


# Feature sets = what your India data may contain.
FEATURE_SETS = {
    "density_only": ["rho"],
    "density_magnetic": ["rho", "logK"],
    "seismic": ["rho", "Vp", "Vs"],
}


def subset(df, features):
    """Rows that have every feature + target."""
    return df.dropna(subset=features + ["s"]).reset_index(drop=True)


if __name__ == "__main__":
    import sys
    d = load_clean(sys.argv[1] if len(sys.argv) > 1 else RAW_FILE)
    for name, f in FEATURE_SETS.items():
        sub = subset(d, f)
        print(f"{name:18s} n={len(sub):4d}  studies={sub['ref'].nunique()}")
