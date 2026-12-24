# Coastal California Fog and Low Cloud Trends Depend on Cloud-Base Height and Time Period

Code and processed data for:

> Campbell, I., Clemesha, R. E. S., O'Brien, T. A., O'Brien, J. P., Goddard, P. B., Zebaze, S., Baguskas, S., Guirguis, K., Iacobellis, S., & Merrifield, M. (submitted). *Coastal California fog and low cloud trends depend on cloud-base height and time period*. *Geophysical Research Letters*.

The repository reproduces every figure in the main text and Supporting Information (SI). It covers fog and low cloud cover (FLCC) at ten coastal California airports, sorted by cloud-base height: fog (<400 m), low-level stratiform (LLS, 400–1000 m) and mid-level stratiform (MLS, 1000–2000 m). It also includes the GOES satellite FLCC climatology, population exposure, and radiosonde inversion-base heights.

**Archived version:** [Zenodo DOI, added after the first release]

## Repository layout

```
code/       MATLAB scripts, one or more figures each (see table below)
data/       Processed data, included in the repository
external/   Third-party data you download yourself (see external/README.md)
output/     Created on first run; all figures and intermediate .mat files go here
```

Each script locates the repository root from its own location. You can run it from anywhere, and no paths need editing.

## Requirements

- MATLAB R2025b (25.2.0.2998904)
- Statistics and Machine Learning Toolbox (`corr`, `pca`, `canoncorr`, `zscore`)
- Mapping Toolbox (`shaperead`, `readgeoraster`, `maptrimp`, `polysplit`), for the satellite and population figures only

## Data

### Included (`data/`)

| File | Contents |
|---|---|
| `CLC_monthly_all_products_1950_2026_04_043026.csv` | Monthly cloud occurrence (%) at each airport, 1950–2026, derived from NOAA NCEI Integrated Surface Database hourly observations. Columns give cumulative occurrence at or below 400, 1000 and 2000 m for daytime (`day_`, 07/10/13/16 PST), nighttime (`night_`), 24-hour (`h24_`), 07 PST (`7PST_`) and 19 PST (`19PST_`). Height classes are differences of the cumulative columns: fog = `_400`, LLS = `_1000 − _400`, MLS = `_2000 − _1000`. |
| `climatology_24hr_all_airports.csv` | 24-hour cloud occurrence climatology by airport (Figure 1) |
| `california_yearly_composites_daytime.mat` | GOES-derived daytime FLCC frequency, May–September, 1996–2025 (retrieval of Clemesha et al., 2016): `yearly_monthly_composite` [lon × lat × month × year], `lon_subset_trend`, `lat_subset_trend` |
| `miramar_inversion.csv` | Inversion-base height (`ZBASE_masl`, m above sea level) and strength (`DT_C`) for each sounding at San Diego/Miramar (NKX), from radiosonde observations |
| `finalclc1000.mat`, `finalclc2000.mat` | Summer low-cloud occurrence (cloud bases ≤1000 m and ≤2000 m) on the 20-airport West Coast network of Schwartz et al. (2014), extended through 2024 (Figure S1) |
| `pdoSummerMeans.mat` | May–September mean Pacific Decadal Oscillation index (NOAA NCEI) |
| `rachelSST.nc` | North Pacific SST anomaly grid; defines the SST domain for the canonical correlation analysis |

### Downloaded separately (`external/`)

The ICOADS SST, U.S. county boundaries, GSHHG coastline, and LandScan USA 2021 daytime population files are not redistributed here. `external/README.md` lists each one, its source, and the folder where the scripts expect it.

## Figures and the scripts that make them

| Figure | Script | Output (in `output/`) |
|---|---|---|
| 1 | `climatology.m` | *(on screen)* |
| 2, S16 | `PCA_multilevel.m` | `combined_PCA_Daytime.png`, `PC2_Daytime.png` |
| 3, S11 | `monthly_heatmap_CLC.m` | `Fig3_trend_SNR_daytime.png`, `FigS11_trend_SNR_7am.png` |
| 4 | `Sat_Analysis_paper.m` | `california_figure4_merged.png` |
| S1 | `EOF_SST.m` | *(on screen)* |
| S2–S10 | `Airport_Timeseries.m` | *(on screen; 9 figures)* |
| S12 | `SI_threshold_sensitivity.m` | `FigS12_threshold_sensitivity.png` |
| S13 | `sat_trends_allCal.m` | `california_cloud_trend_maps_daytime.png` |
| S14 | `socal_inversion_corr.m` (run order below) | `socal_inversion_vs_cloud_area_scatter.png` |
| S15 | `socal_may_inversion_metrics.m` | `FigS15_zbase_distributions.png` |
| S17 | `SI_Allcal_Sat_monthly.m` | `california_monthly_contours.png` |

### Run order

Most scripts run independently. The inversion analysis (Figure S14) needs two intermediate files, so run these three in order:

1. `socal_may_inversion_metrics.m`, which writes `output/socal_may_inversion_metrics.mat` (and draws Figure S15)
2. `Sat_Analysis_paper.m`, which writes `output/socal_may_cloud_area.mat`
3. `socal_inversion_corr.m`

## Data sources

- Airport observations: NOAA NCEI Integrated Surface Database, https://www.ncei.noaa.gov/products/land-based-station/integrated-surface-database
- Radiosondes: Integrated Global Radiosonde Archive v2 (Durre et al., 2018)
- GOES imagery: NOAA CLASS, https://www.avl.class.noaa.gov
- SST: ICOADS 2° enhanced monthly means, NOAA PSL, https://psl.noaa.gov/data/gridded/data.coads.2deg.html
- PDO index: NOAA NCEI
- Population: LandScan USA 2021 (daytime), Oak Ridge National Laboratory, https://landscan.ornl.gov
- County boundaries: U.S. Census Bureau Cartographic Boundary Files (2024)
- Coastline: GSHHG, https://www.soest.hawaii.edu/pwessel/gshhg/

## License

Code is released under the MIT License (see `LICENSE`). Processed data in `data/` are released under CC BY 4.0. Third-party data remain under their providers' terms.

## Contact

Ian Campbell, iancampbell2000@gmail.com
