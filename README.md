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
   - serpentinization per sample: measured → LOI-derived (s = LOI/13 × 100, upper bound) →
     predicted from density (±1σ = bootstrap ⊕ LOSO RMSE);
   - independent test on Indian samples with both density and measured s;
   - H2 stage: < 20 % Weak, 20–60 % Partial (active window), > 60 % Olivine-depleted;
     thresholds tested ±10 % (`stage_threshold_sensitivity.csv`).

## Results
| global LOSO | n | studies | best model | RMSE | R² |
|---|---|---|---|---|---|
| density | 357 | 13 | Linear | 11.0 % | 0.87 |
| density + log K | 255 | 4 | Linear | 12.1 % | 0.83 |
| density + Vp + Vs | 98 | 9 | Gaussian Process | 7.2 % | 0.95 |

Tested and dropped (no LOSO gain): magnetic susceptibility, porosity / grain-density correction,
tree and GP models for density data.

India (median s, stage):
| locality | n | source | median | stage |
|---|---|---|---|---|
| Tidding–Tsangpo | 11 | measured | 43 % | Partial |
| Nagaland | 6 | measured | 49 % | Partial |
| Andaman (Badmash Pahar) | 14 | LOI-derived | 55 % | Partial |
| Nidar | 6 | predicted | 57 % | Partial |
| Dras | 10 | measured + predicted | 73 % | Olivine-depleted |
| Manipur | 21 | measured | 87 % | Olivine-depleted |
| Leh (Das 2015) | 3 | measured | 13 % | Weak |
| Kimberlites (Anantapur, Behradih) | 15 | measured | 78–84 % | Olivine-depleted |

- Density model on Indian kimberlites: RMSE 27.7 % (n = 6) → not valid outside peridotite protoliths.
- Stage is robust to ±10 % threshold shifts except Andaman, Nidar and Leh (medians near a boundary).
- Published H2 in India: measured only in SONATA hot springs on granite-gneiss (not ultramafic);
  detected without a value in South Andaman serpentinized rocks (GSI 2025) and Tattapani.
  The only serpentinite-hosted report (Andaman) falls in the Partial class — consistent with,
  but not a test of, the stage hypothesis.

## Open items
- Ramana et al. 1986 (Dras) not located; DRM-x / DRM-xA pairing unknown.
- Replace approximate locality coordinates with sample coordinates from each paper.
- Rutland per-sample LOI (Bhattacharya et al. 2013, Ofioliti, Table 6) to add.
- Verify H2 units in Chaudhuri et al. 2015 (WGC) and hot-spring coordinates.
