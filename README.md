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
python paper_figures.py    # manuscript figures (one style, plot_style.py) -> paper_figs/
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
| `andaman_pal2011_loi.csv` | LOI, H2O+, H2O−, CO2 of 8 Andaman peridotites — Pal 2011, doi:10.1144/0016-76492009-152 (Table 1) |
| `andaman_saha2018_loi.csv` | LOI of 14 serpentinized dunites, Badmash Pahar — Saha et al. 2018, doi:10.1016/j.gsf.2017.12.017 (verified against Table 1) |
| `india_h2_occurrences.csv` | published H2 reports in India (measured / detected), with coordinate quality |
| `india_localities.csv` | locality coordinates (sample means where published: Manipur, Nidar, Nagaland; Dutt et al. 2021 GPS for Tidding–Mayodia; site coordinate for Andaman; approximate for Suru, Sukinda, Simlipal) |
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
| Das et al. 2015 | GSL Spec. Publ. 412:271–286 — petrography p. 5: lherzolite 1M1 18–20 %, lherzolite 1NU27 c. 5 %, channel dunite 1NU18 10–15 % → dataset values 19 / 5 / 12.5 are the midpoints | verified |
| Pal 2011 (added) | J. Geol. Soc. London 168:1031–1045 — LOI of 8 Andaman peridotites; H2O+, H2O−, CO2 for 5; petrography 50–80 vol% serpentinized | verified |
| Mukherjee et al. 2025 | JESS 134:14 — Sc density-derived (Oufi et al. 2002) and not reproducible from the stated formula; SK-2 is Raichur, not Anantapur | excluded_invalid → **6 rows excluded** |
| Dwivedi et al. 2022 | Int. J. Earth Sci. 111:1149–1184 — sample OP-116-05 (olivine-cumulate lherzolite); dataset value was LOI/12.5 × 100 → now LOI-derived from Table 8 | verified |
| Chalapathi Rao et al. 2011 | CMP 161:721–742 — Behradih orangeite (Mainpur field, not Kanker); dataset values were LOI/12.5 × 100, but CaO 4.5–6.6 wt% with carbonate alteration and no CO2 → LOI ≠ serpentine water | excluded_invalid → **9 rows excluded** |
| Ramana et al., 1986 | not found in any index | source_not_found → **Dras excluded (12 rows)** |

## Method
1. **Global cleaning** (`data_prep.py`): of 938 rows, 567 have a serpentinization value. Removed as
   targets: 164 computed from density (stated method), 83 from two studies with no stated method
   whose s is an exact linear function of density (Toft et al. 1990, r = −1.0000; Bonnemains et al.
   2016, r = −0.9999; rule: no method, n ≥ 10, |r(s, ρ)| ≥ 0.999) and 4 computed from velocity
   → 316 measured targets (XRD 198, modal/point count/thin section 94, EPMA 21, composition 3).
2. **Benchmark** (`train.py`): Linear, Poly2, Random Forest, Gradient Boosting, Gaussian Process;
   LOSO vs random 5-fold; the paper's Table 3 equation as reference; same-sample comparison of
   multi-predictor models with density alone; circularity test; per-study errors.
3. **Independent checks** (`validation_u1601c.py`) on IODP Hole U1601C (Atlantis Massif;
   Lissenberg et al. 2024; not in the training data): (a) LOI vs thin-section serpentinization on
   the same pieces; (b) density model vs thin sections paired within a core section.
4. **India** (`india_analysis.py`):
   - source control (above); 151 rows → 27 excluded (3 sources) → 23 LOI-derived rows replaced
     by the primary LOI tables (18 peridotites kept) → 71 rows outside the ultramafic domain
     removed → 30 kept (21 modal, 3 petrographic, 6 density) + 114 LOI samples from 9 verified
     tables = 144 samples, 11 localities;
   - serpentinization per sample: measured → LOI-derived (s = 100 × LOI / 12.8, capped at 100;
     12.8 wt% lies between ideal antigorite 12.3 and lizardite/chrysotile 13.0) → predicted from
     density (±1σ = bootstrap ⊕ 16.5 % model error);
   - stages: < 50 % partial, 50–70 % transitional, ≥ 70 % advanced (50 %: Mathur & Mukerji 2025;
     70 %: upper end of the 60–70 % magnetite threshold of Maffione et al. 2014); tested ±10 %;
   - Monte Carlo (5000 draws, seed 42): bootstrap over samples + one shared error draw per
     locality and method (density 16.5 % = max(LOSO 12.5 %, U1601C 16.5 %); LOI 12.8 % = U1601C
     RMSE at W = 12.8 wt%; modal 5 %, assumed); P10/P90 of the median, P(median ≥ 50/70 %),
     fraction of samples ≥ 50 %; n ≥ 5 only. Seed-to-seed variation of the probabilities ≈ ±0.02.

## Results
**Global benchmark** (`results/metrics.csv`, `results/same_sample_comparison.csv`)
| predictors | n | studies | model | LOSO RMSE | R² | 5-fold RMSE |
|---|---|---|---|---|---|---|
| density | 273 | 10 | Linear | 12.5 % | 0.84 | 11.9 % |
| density (Eq. 1, not out-of-sample) | 273 | 10 | — | 11.7 % | 0.86 | — |
| density + Vp + Vs | 94 | 8 | Gaussian process | 6.8 % | 0.96 | 5.5 % |
| density alone, same 94 samples | 94 | 8 | Linear | 6.7 % | 0.96 | — |
| density + log K | 175 | 2 | Poly2 | 13.9 % | 0.79 | 11.3 % |
| density alone, same 175 samples | 175 | 2 | Linear | 14.8 % | 0.75 | — |

Non-linear models do not beat linear density; velocities add no skill on the same samples.
Without Li et al. 2020 (r = −0.9996, EPMA): 13.1 % (252 samples, 9 studies).

**Circularity test** (`results/circularity_test.csv`): trained with the derived targets, the linear
model has RMSE 9.1 % overall (507), 1.8 % on the 234 derived targets and 12.4 % on the 273
measured ones; trained on measured targets only, 12.5 %. Per-study LOSO RMSE 4.6–15.4 %
(Cutts et al., n = 155: 15.1 %).

**IODP Hole U1601C** (`results/u1601c_*.csv`)
- LOI vs thin section, 23 same-piece pairs, r = 0.78. W = 12.8 wt%: RMSE 12.8 %, bias +8.6;
  best fit W = 14.45 wt% (leave-one-out RMSE 9.5 %, bias +0.4); 18 wt%: RMSE 19.5 %, bias −16.9.
  Predicting the mean: 13.7 %.
- Density model: 26 pairs within 1 m, RMSE 16.5 %, bias +6.5; predicting the mean: 13.9 %.

**India source layer** (`results_india/india_locality_summary.csv`)
| locality | n | basis | median | P10–P90 | P(≥50 %) | P(≥70 %) | frac ≥ 50 % | stage |
|---|---|---|---|---|---|---|---|---|
| Sukinda | 6 | LOI | 94.0 % | 75.1–100 | 1.00 | 0.95 | 1.00 | advanced |
| Manipur (south) | 14 | modal/petrographic | 88.5 % | 80.9–94.4 | 1.00 | 1.00 | 1.00 | advanced |
| Manipur (north) | 7 | modal/petrographic | 85.0 % | 64.4–92.9 | 1.00 | 0.83 | 0.99 | advanced |
| Andaman | 22 | LOI | 69.1 % | 48.9–86.8 | 0.89 | 0.45 | 0.77 | transitional |
| Manipur (LOI) | 20 | LOI | 66.7 % | 50.0–83.7 | 0.90 | 0.41 | 0.83 | transitional |
| Nagaland | 16 | LOI | 60.1 % | 43.9–81.0 | 0.80 | 0.29 | 0.71 | transitional |
| Suru Valley | 10 | LOI | 58.6 % | 42.7–78.9 | 0.78 | 0.26 | 0.72 | transitional |
| Nidar (density) | 6 | density | 56.8 % | 31.7–80.3 | 0.62 | 0.22 | 0.60 | unresolved (petrography 5–20 %) |
| Tidding–Mayodia | 39 | LOI | 55.5 % | 36.2–73.0 | 0.63 | 0.14 | 0.57 | transitional |
| Nidar (petrography) | 3 | modal/petrographic | 12.5 % | — | — | — | — | partial |
| Simlipal | 1 | LOI | 9.6 % | — | — | — | — | partial |

- LOI constant (`loi_constant_sensitivity.csv`): 12.3–13.0 wt% moves medians by ≤ 3.8 percentage
  points; 14.45 wt% puts Tidding–Mayodia below 50 %; 18 wt% puts every LOI-based
  ophiolite except Sukinda below 50 %.
- Caveats: LOI and petrography disagree at Sukinda (dunites described as fresh) and for some
  Nagaland samples; at Nidar, Das et al. (2015) and Kapawar et al. (2026) give 5–20 %, whereas
  density gives 38–88 %. Pal (2011): adsorbed water (H2O−) adds up to 3.8 wt% to LOI (≈30
  percentage points); structural water alone gives 77–100 % against 50–80 % by petrography.
- Published H2 in India: measured only in thermal springs at the Chota Nagpur granite–Gondwana
  contact (0.21–0.70 vol%; Agnikunda 52 ppm; Bholeghata nil; Chaudhuri et al. 2015); detected
  without a value in serpentinized pillow basalt, South Andaman district (GSI 2025, in DGH
  India's Hydrocarbon Outlook 2024–25).

## Considered and not used
- Old-project Indian rows with round "~X %" literature estimates (Khan 2005, Talukdar 2020, Singh
  2013, Majumdar 2016, Karmalkar 2009) are not supported by the sources checked.
- GEOROC (V13) Indian ultramafic extract: 73 plutonic samples with LOI, almost all Archaean
  greenstone-belt rocks, none with CO2 → not merged.
- Tattapani H2 report: the only source found (a 2015 conference abstract) could not be verified.
