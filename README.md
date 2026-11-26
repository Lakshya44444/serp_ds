# serp_ds — Serpentinization of Indian ultramafic rocks and natural H2 prospectivity

A density-based serpentinization model is calibrated on a global rock-physics compilation,
validated study-by-study, and applied to a compilation of Indian ultramafic rocks. The result
is a serpentinization map with H2-stage classes and an overlay of published H2 reports.

## Run
```
pip install -r requirements.txt
bash get_global_data.sh    # downloads the Mathur & Mukerji (2025) compilation into data/
python train.py            # global model benchmark (leave-one-study-out) -> results/
python india_analysis.py   # India compilation, prediction, test, H2 overlay, map -> results_india/
```

## Data (`data/`)
| file | content |
|---|---|
| `Final_Table_RP_Props_Github.xlsx` | global training data, Mathur & Mukerji (2025) TLE 44(6) 479–487 (downloaded, not tracked) |
| `India_Extended_Dataset_final.xlsx` | Indian compilation (151 rows, 15 sources) |
| `andaman_saha2018_loi.csv` | LOI of 14 serpentinized dunites, Badmash Pahar, South Andaman — Saha et al. 2018, Geosci. Front. 9:1755–1775, doi:10.1016/j.gsf.2017.12.017 (checked against Table 1) |
| `india_h2_occurrences.csv` | published H2 reports in India (measured / detected), with coordinate quality |
| `source_status.csv` | verification status of every Indian source |
| `india_localities.csv` | locality coordinates (approximate — replace with sample coordinates) |
| `india-soi.geojson` | Survey of India boundary (DataMeet, CC-0) |

## Method
1. **Global cleaning** (`data_prep.py`): 165 samples whose % serpentinization was computed from
   density (Miller & Christensen 1997) are removed as targets (circular); s > 100 % removed → 400 samples.
2. **Benchmark** (`train.py`): Linear, Poly2, Random Forest, Gradient Boosting, Gaussian Process;
   leave-one-study-out (LOSO) CV vs random 5-fold. Paper's Table 3 equation as baseline.
3. **India** (`india_analysis.py`):
   - keep ultramafic rocks (+ kimberlite as separate class); drop crustal receiver-function Vp/Vs,
     eclogite xenoliths, metasediments, gabbro, dykes (`removed_rows_by_rocktype.csv`);
   - serpentinization per sample: measured → LOI-derived (s = LOI/12.8 × 100, lizardite H2O,
     Kempf et al. 2020; carbonate/brucite uncorrected → "degree of hydration", upper bound) →
     predicted from density (±1σ = bootstrap ⊕ LOSO RMSE);
   - independent test on Indian samples with both density and measured s;
   - serpentinization stage: < 50 % Partial, 50–70 % Transitional, > 70 % Advanced.
     50 % = Mathur & Mukerji (2025) Vp/Vs–AI split ("might have low potential to generate
     hydrogen" above it); 70 % = Maffione et al. (2014) magnetite onset at 60–70 %.
     Stages describe relative residual potential, not H2 quantity; thresholds tested ±10 %
     (`stage_threshold_sensitivity.csv`);
   - Monte Carlo (5000 draws): bootstrap over samples (natural variability) + one shared error
     draw per locality and method (systematic error; predicted = model σ, LOI-derived = 10 %,
     measured = 5 % — the last two are stated assumptions) → P10/P50/P90 of the median,
     P(median ≥ 50/70 %), expected fraction of samples ≥ 50/70 %; not computed for n < 5.

## Results
| global LOSO | n | studies | best model | RMSE | R² |
|---|---|---|---|---|---|
| density | 357 | 13 | Linear | 11.0 % | 0.87 |
| density + log K | 255 | 4 | Linear | 12.1 % | 0.83 |
| density + Vp + Vs | 98 | 9 | Gaussian Process | 7.2 % | 0.95 |

Circularity test (linear density model, LOSO; `results/circularity_test.csv`): trained with the 165
density-derived targets, the model scores RMSE 9.2 % / R² 0.885 overall, but 2.1 % on the derived
targets themselves vs 10.9 % on measured ones — the derived targets inflate apparent skill.
Per-study LOSO errors: `results/loso_per_study.csv` (largest: Cutts et al. n = 155, RMSE 15 %).

Tested and dropped (no LOSO gain): magnetic susceptibility, porosity / grain-density correction,
tree and GP models for density data.

India (median s, stage):
| locality | n | source | median | stage |
|---|---|---|---|---|
| Leh (Das 2015) | 3 | measured | 13 % | Partial |
| Tidding–Tsangpo | 11 | measured | 43 % | Partial |
| Nagaland | 6 | measured | 49 % | Partial |
| Andaman (Badmash Pahar) | 14 | LOI-derived | 55 % | Transitional |
| Nidar | 6 | predicted | 57 % | Transitional |
| Dras | 10 | measured + predicted | 73 % | Advanced |
| Manipur | 21 | measured | 87 % | Advanced |
| Kimberlites (Anantapur, Behradih) | 15 | measured | 78–84 % | Advanced |

- Density model on Indian kimberlites: RMSE 27.7 % (n = 6) → not valid outside peridotite protoliths.
- Monte Carlo P(median ≥ 50 %) / P(≥ 70 %) [fraction of samples ≥ 50 %]: Manipur 1.00/1.00 [1.00],
  Central India 1.00/0.98 [1.00], E. Dharwar 0.94/0.81 [0.83], Dras 0.82/0.52 [0.65],
  Andaman 0.70/0.08 [0.64], Nidar 0.68/0.17 [0.63], Nagaland 0.46/0.03 [0.49],
  Tidding–Tsangpo 0.39/0.34 [0.46] (bimodal — use the fraction, not the median);
  Leh (n = 3) and Mayurbhanj (n = 1) not computed.
- Threshold sensitivity (low 40–60 %, high 60–80 %): Manipur, Central India (always Advanced),
  Leh and Mayurbhanj (always Partial) are stable; the other localities sit near a boundary, so the
  robust result is the ranking of medians, not the class label.
- Published H2 in India: measured only in SONATA hot springs on granite-gneiss (0.21–0.70 vol.%;
  Bakreshwar 52 ppm; Bholeghata nil) — not ultramafic hosts. Detected without a value in South
  Andaman "serpentinized pillow basalt" (GSI, DGH Annual Report 2024-25) and Tattapani. No Indian
  H2 measurement exists on an ultramafic host, so the stage scheme cannot yet be tested in India.

## Considered and not used
- GEOROC (V13) Indian extract (lat 6–37° N, lon 68–98° E, MgO ≥ 25 wt %): 627 samples, 486 volcanic
  (komatiite, kimberlite). Filter ROCK_TYPE ∈ {PLU, MET, PER} and ROCK_NAME ∈ {peridotite, dunite,
  harzburgite, serpentinite, wehrlite, ultramafic rock, metaperidotite, metadunite, cumulate,
  not given} with LOI → 73 samples, almost all Archaean greenstone-belt rocks, none with CO2 →
  carbonate/talc/chlorite contributions to LOI cannot be corrected, so not merged.
- H2 generated / remaining (mol/kg) needs per-sample FeO, which the compilation does not have.

## Open items
- Ramana et al. 1986 (Dras) not located under that citation; candidate source Ramana & Rao 1974,
  Geophys. J. Int. 37:207–212 (density, porosity, Vp of Indian ultramafics). DRM-x / DRM-xA pairing unknown.
- Manipur: Ningthoujam et al. 2012 (JAES 50:128–140) gives serpentinization only as 50–60 % and 80–90 % classes.
- Related work to cite: Mahata & Ghosh (Nov 2026 preprint, Research Square) on Manipur H2 prospectivity.
- Replace approximate locality coordinates with sample coordinates from each paper.
- Rutland per-sample LOI (Bhattacharya et al. 2013, Ofioliti, Table 6) to add.
- Verify H2 units in Chaudhuri et al. 2015 (WGC) and hot-spring coordinates.
