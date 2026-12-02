# serp_ds — A validated serpentinization source layer for natural-H2 screening in India

This repository builds a **serpentinization (H2-source) layer** for Indian ultramafic rocks. It does
**not** estimate H2 accumulations: no Indian H2 measurement exists on an ultramafic host, so the
layer is a screening input (the "source" term of a source × reservoir × seal framework), not a
prospectivity map.

1. A density-based serpentinization model is calibrated on a global rock-physics compilation and
   validated study-by-study (leave-one-study-out, LOSO).
2. It is applied to a source-controlled compilation of Indian ultramafic rocks, with measured,
   LOI-derived and predicted values and per-locality Monte Carlo probabilities.

## Run
```
pip install -r requirements.txt
bash get_global_data.sh    # downloads the Mathur & Mukerji (2025) compilation into data/
python train.py            # global benchmark, circularity test -> results/
python validation_u1601c.py  # independent checks on IODP Hole U1601C -> results/
python india_analysis.py   # India source layer, tests, map -> results_india/
```

## Data (`data/`)
| file | content |
|---|---|
| `Final_Table_RP_Props_Github.xlsx` | global training data, Mathur & Mukerji (2025) TLE 44(6) 479–487 (downloaded, not tracked) |
| `India_Extended_Dataset_final.xlsx` | Indian compilation as built (unchanged; corrections are applied in code) |
| `u1601c/` | IODP Exp. 399 Hole U1601C — Lissenberg et al. 2024 Tables S3 (LOI), S9 (density), S10 (thin-section serpentinization); independent test set |
| `source_status.csv` | per source: corrected citation, corrected DOI, verification tier, notes |
| `tidding_mayodia_singh2022_loi.csv` | LOI, CaO, Fe2O3T of 13 Tidding/Mayodia peridotites — Singh et al. 2022, doi:10.1002/gj.4332 (verified against Table 1) |
| `nagaland_ao2022_loi.csv` | LOI, CaO, Fe2O3T of 6 Nagaland peridotites — Ao & Satyanarayanan 2022, doi:10.1002/gj.4314 (verified against Tables 1 and 4); replaces the dataset rows |
| `simlipal_dwivedi2022_loi.csv` | LOI, CaO, Fe2O3T of lherzolite OP-116-05 — Dwivedi et al. 2022, doi:10.1007/s00531-022-02170-9 (verified against Table 8); replaces the dataset row |
| `singh2022_gj4629_loi.csv` | LOI, CaO, Fe2O3, Al2O3 of 45 peridotites (Manipur 20, Nagaland 10, Tidding 5, Mayodia 10) — Singh, Chung & Somerville 2022, doi:10.1002/gj.4629 (Tables 1–3 verified) |
| `suru_bhat2019_loi.csv` | LOI of 10 Suru Valley (Ladakh) harzburgites — Bhat et al. 2019, doi:10.1016/j.chemer.2018.10.003 (Table 1 verified) |
| `sukinda_nayak2023_loi.csv` | LOI of 6 Sukinda dunites (SiO2 ≤ 45 wt%) — Nayak et al. 2023, doi:10.3390/min13111440 (Table 1 verified); orthopyroxenites and high-SiO2 samples excluded |
| `tidding_dutt2021_loi.csv` | LOI, CaO, Fe2O3T of 11 Tuting–Tidding peridotites — Dutt et al. 2021, doi:10.1002/gj.4043 (verified against Table 2); replaces the dataset rows |
| `sample_coordinates.csv` | sample coordinates — Manipur (Khuman & Ibotombi 2022 Table 1), Nidar (Kapawar et al. 2026 Table 1) |
| `andaman_saha2018_loi.csv` | LOI of 14 serpentinized dunites, Badmash Pahar — Saha et al. 2018, doi:10.1016/j.gsf.2017.12.017 (verified against Table 1) |
| `india_h2_occurrences.csv` | published H2 reports in India (measured / detected), with coordinate quality |
| `india_localities.csv` | locality coordinates (approximate — replace with sample coordinates) |
| `india-soi.geojson` | Survey of India boundary (DataMeet, CC-0) |

## Source control (`data/source_status.csv`)
Verification tiers: `verified` (values matched to the source table) · `citation_confirmed`
(paper exists and fits; values not yet matched) · `citation_suspect` (paper found but does not
appear to contain the values, or DOI wrong) · `source_not_found` (rows excluded).

| dataset reference | corrected citation | tier |
|---|---|---|
| Saha et al. 2018 | Geosci. Front. 9:1755–1775 | verified |
| Khuman et al. 2022 | Khuman & Ibotombi (2022) Geol. J. 57(12) — all 21 values match Table 1 (point counting) | verified |
| Singh, Chung & Somerville 2022 (added) | Geol. J. 57(12):4886–4919 — LOI of 45 NE-India peridotites (Tables 1–3) | verified |
| Bhat et al. 2019 (added) | Geochemistry 79:78–93 — LOI of 10 Suru Valley harzburgites (Table 1) | verified |
| Nayak et al. 2023 (added) | Minerals 13:1440 — LOI of Sukinda dunites (Table 1) | verified |
| Singh et al. 2022 (added) | Geol. J. 57(2):514–536 — LOI of 13 peridotites | verified |
| Dutt et al. 2021 | Dutt, Singh, Srivastava & Oinam (2021) Geol. J. — no serp % in paper; dataset values were LOI/12.5 × 100 → now LOI-derived from Table 2 | verified |
| Kapawar et al. 2026 | Geol. J. — densities match Table 2; **dataset "Mag_Sus" column held the paper's density-derived S %, not susceptibility → removed** | verified |
| Ao et al., 2021 | Ao & Satyanarayanan (2022) Geol. J. 57(2) — paper's serp % = (100/18) × LOI; now LOI-derived from Table 4 | verified |
| Das et al. 2015 | GSL Spec. Publ. 412 — samples are **Nidar** lherzolite xenoliths | citation_confirmed |
| Mukherjee et al. 2025 | JESS 134:14 — Sc density-derived (Oufi et al. 2002) and not reproducible from the stated formula; SK-2 is Raichur, not Anantapur | excluded_invalid → **6 rows excluded** |
| Dwivedi et al. 2022 | Int. J. Earth Sci. 111:1149–1184 — sample OP-116-05 (olivine-cumulate lherzolite); dataset value was LOI/12.5 × 100 → now LOI-derived from Table 8 | verified |
| Chalapathi Rao et al. 2011 | CMP 161:721–742 — Behradih orangeite (Mainpur field, not Kanker); dataset values were LOI/12.5 × 100, but CaO 4.5–6.6 wt% with carbonate alteration and no CO2 → LOI ≠ serpentine water | excluded_invalid → **9 rows excluded** |
| Ramana et al., 1986 | not found in any index | source_not_found → **Dras excluded (12 rows)** |

## Method
1. **Global cleaning** (`data_prep.py`): 165 samples whose % serpentinization was computed from
   density (Miller & Christensen 1997) are removed as targets; s > 100 % removed → 400 samples.
2. **Benchmark** (`train.py`): Linear, Poly2, Random Forest, Gradient Boosting, Gaussian Process;
   LOSO vs random 5-fold; paper's Table 3 equation as baseline; circularity test; per-study errors.
3. **Independent checks** (`validation_u1601c.py`) on IODP Hole U1601C (Atlantis Massif;
   Lissenberg et al. 2024; not in the training data): (a) LOI vs thin-section serpentinization on
   the same pieces → empirical LOI constant; (b) density model vs thin sections paired within a core.
4. **India** (`india_analysis.py`):
   - source control (above); keep ultramafic rocks (all kimberlite rows were excluded by source
     control; kimberlites are in any case outside the model domain); drop crustal
     receiver-function Vp/Vs, eclogite xenoliths,
     metasediments, gabbro, dykes (`removed_rows_by_rocktype.csv`);
   - serpentinization per sample: measured → LOI-derived (s = LOI/12.8 × 100; 12.8 wt% is the
     mid-range of ideal serpentine H2O, 12.3 antigorite – 13.0 lizardite/chrysotile, cf. ~12.5 wt%
     in Klein et al. 2020 and ~13 % mass gain in de Obeso & Kelemen 2020; brucite/carbonate
     uncorrected → "degree of hydration", upper bound) →
     predicted from density (±1σ = bootstrap ⊕ LOSO RMSE);
   - stages: < 50 % Partial, 50–70 % Transitional, > 70 % Advanced. 50 % = Mathur & Mukerji (2025)
     Vp/Vs–AI split; 70 % = Maffione et al. (2014) magnetite onset at 60–70 %. Stages describe
     relative residual potential, not H2 quantity; thresholds tested ±10 %;
   - Monte Carlo (5000 draws): bootstrap over samples + one shared error draw per locality and
     method (predicted = max(LOSO RMSE, U1601C RMSE) = 16.4 %; LOI-derived = U1601C RMSE of the
     chosen constant = 12.8 %; measured = 5 %, assumed) →
     P10/P50/P90 of the median, P(median ≥ 50/70 %), fraction of samples ≥ 50/70 %; n ≥ 5 only.

## Results
**Global LOSO benchmark** (`results/metrics.csv`)
| features | n | studies | best model | RMSE | R² |
|---|---|---|---|---|---|
| density | 357 | 13 | Linear | 11.0 % | 0.87 |
| density + log K | 255 | 4 | Linear | 12.1 % | 0.83 |
| density + Vp + Vs | 98 | 9 | Gaussian Process | 7.2 % | 0.95 |

ML models do not beat a linear density model; magnetic susceptibility and a porosity /
grain-density correction add no LOSO skill.

**Independent checks on IODP Hole U1601C** (`results/u1601c_*.csv`, `fig_u1601c_validation.png`)
- *LOI constant, measured:* 23 same-piece LOI / thin-section pairs (r = 0.78). Best-fit H2O
  constant 14.45 wt% (leave-one-out RMSE 9.5 %, bias +0.4). Fixed 12.8 wt%: RMSE 12.8 %, bias
  +8.6 (overestimates; LOI includes brucite water); 18 wt%: RMSE 19.5 %, bias −16.9.
- *Density model, out of study:* RMSE 16.4 % (bias +6.3) on 26 thin sections paired within 1 m —
  no better than a constant-mean baseline (13.9 %) in this narrow, 85–100 %-serpentinized,
  porous (2–15 %) hole; porosity lowers bulk density and inflates predictions. The training LOSO
  error (11 %) therefore understates out-of-study error; the Monte Carlo uses 16.4 %.

**Circularity test** (`results/circularity_test.csv`): trained with the density-derived targets,
the linear model scores RMSE 9.2 % / R² 0.885 overall — but 2.1 % on the derived targets vs
10.9 % on measured ones. Per-study LOSO RMSE 1.7–15.5 % (`results/loso_per_study.csv`;
largest: Cutts et al., n = 155, 15.2 %).

**India source layer** (`results_india/india_locality_summary.csv`)
| locality | n | source | tier | median | P(≥50 %) | P(≥70 %) | frac ≥ 50 % |
|---|---|---|---|---|---|---|---|
| Manipur south (24.3° N) | 14 | measured | verified | 89 % | 1.00 | 1.00 | 1.00 |
| Manipur north (25.1° N) | 7 | measured | verified | 85 % | 1.00 | 0.83 | 0.99 |
| Manipur (LOI, Singh 2022) | 20 | LOI-derived | verified | 67 % | 0.90 | 0.39 | 0.82 |
| Andaman (Badmash Pahar) | 14 | LOI-derived | verified | 55 % | 0.66 | 0.13 | 0.63 |
| Nidar | 6 | predicted | verified (density) | 57 % | 0.62 | 0.23 | 0.61 |
| Nagaland (Ao 2022 + Singh 2022) | 16 | LOI-derived | verified | 60 % | 0.80 | 0.30 | 0.71 |
| Suru Valley, Ladakh (Bhat 2019) | 10 | LOI-derived | verified | 59 % | 0.78 | 0.25 | 0.72 |
| Tidding–Mayodia (Dutt 2021 + Singh et al. 2022 + Singh, Chung & Somerville 2022) | 39 | LOI-derived | verified | 55 % | 0.64 | 0.15 | 0.57 |
| Nidar xenoliths (Das 2015) | 3 | measured | confirmed | 13 % | n < 5 | | |
| Sukinda (Odisha) | 6 | LOI-derived | verified | 94 % | 1.00 | 0.95 | 1.00 |
| Simlipal (Mayurbhanj) | 1 | LOI-derived | verified | 10 % | n < 5 | | |

- Method contrast within one ophiolite (different samples): Manipur point-counting (Khuman &
  Ibotombi 2022) gives medians 85–89 %, whereas LOI/12.8 on Singh et al. (2022) Manipur samples
  gives 67 % — opposite in sign to the U1601C bias (LOI/12.8 too high there). The LOI → s
  relation is therefore setting-dependent; LOI-derived values carry ~10–20 % systematic error.
- Nidar: our density-model median (57 %) is close to the median of Kapawar et al.'s own
  Miller & Christensen (1997) estimates (59 %) from the same densities.
- **Main systematic for LOI-derived localities: the assumed H2O content of serpentine**
  (`loi_constant_sensitivity.csv`). Any value in the mineralogical range 12.3–13.0 wt% changes
  medians by ≤ 3 points; with 12.8 wt% (used here) vs the
  (100/18) × LOI relation of Parkinson & Pearce (1998) used by Ao & Satyanarayanan (2022),
  medians shift Andaman 55 → 39 %, Nagaland 68 → 48 %, Tidding–Mayodia 48 → 34 %.
- No Indian sample has both a measured (petrographic) serpentinization and a density, so the
  density model cannot yet be tested independently on Indian rocks; the only such set
  (Mukherjee et al. 2025, kimberlites) proved to be density-derived and was excluded.
- Published H2 in India: measured only in SONATA hot springs on granite-gneiss (0.21–0.70 vol.%;
  Bakreshwar 52 ppm; Bholeghata nil). Detected without a value in South Andaman "serpentinized
  pillow basalt" (GSI, DGH Annual Report 2024-25) and Tattapani. The layer therefore cannot yet
  be validated against H2 in India.

## Considered and not used
- Old-project Indian rows: Pal 2011 (Andaman, 8; with H2O+ and CO2) is a real paper with
  per-sample LOI, but its table could not be checked → not added until verified. Rows with round
  "~X %" literature estimates (Khan 2005, Talukdar 2020, Singh 2013, Majumdar 2016, Karmalkar
  2009) are unsupported by the sources checked → not used.
- GEOROC (V13) Indian extract (lat 6–37° N, lon 68–98° E, MgO ≥ 25 wt %): 627 samples, 486 volcanic.
  Filter ROCK_TYPE ∈ {PLU, MET, PER} and ROCK_NAME ∈ {peridotite, dunite, harzburgite, serpentinite,
  wehrlite, ultramafic rock, metaperidotite, metadunite, cumulate, not given} with LOI → 73 samples,
  almost all Archaean greenstone-belt rocks, none with CO2 → LOI cannot be corrected; not merged.
- H2 generated / remaining (mol/kg) needs per-sample FeO: available only for the 44 LOI samples
  (Fe2O3T in the source tables), not yet computed.

## Before submission (blocking)
1. Verify Das et al. 2015 (Nidar xenoliths, 3 samples) against the chapter's table, or drop it —
   the only remaining unverified source.
2. Replace approximate locality coordinates (Andaman, Nagaland, Tidding–Mayodia, Simlipal) with
   sample coordinates where the sources give them.
3. Decide the LOI H2O constant: stoichiometric 12.8 wt% (upper-bound s) vs the U1601C-calibrated
   14.45 wt% (unbiased in a brucite-bearing oceanic peridotite); report both.
4. Cite Mahata & Ghosh (2026, Research Square, doi 10.21203/rs.3.rs-11435088/v1) as complementary
   work on pathways and traps.
