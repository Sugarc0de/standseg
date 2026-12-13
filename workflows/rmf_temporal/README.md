# Temporally consistent stand segmentation from quarterly structure layers

This folder holds the processing and validation scripts behind the paper
*Temporally consistent stand segmentation from quarterly structure layers*
(Romeo Malette Forest, Ontario; submitted to the *International Journal of
Applied Earth Observation and Geoinformation*). Every map, table and figure in
the paper was produced with these scripts. The exact settings are listed in
[PARAMETERS.md](PARAMETERS.md).

## How this relates to standseg

The segmentation engine is this repository's `standseg`, used through its
single-image interface:
- phase 1 with a mask (`-M`);
- segment development against a second layer (`--stage2`, `--n2`);
- development of an existing region map (`--rmap`).

The rest is Python in `scripts/`:
- preprocessing;
- detecting change from the attribute series itself;
- the overlay that pastes newly segmented areas into the previous map;
- the Ward similarity merge;
- validation and figures.

This follows the temporal-update design of Ye et al. (2025b, *IEEE GRSL* 22:
2506005) with three differences from `standseg temporal`:
- **Change.** It is detected from persistent shifts in quarterly AGB, confirmed by height, cover or density, rather than taken from a class-change layer.
- **Inputs.** Phase 1 runs on a 2016 Landsat proxy at the first date, and on the four structure attributes inside the change mask after that.
- **Merge.** A Ward similarity merge after phase 2 reduces over-splitting. It is restricted at update dates to pairs that include a new segment.

**Engine version.** The paper runs used standseg **v0.2.1** (commit `8315adb`).
v0.3.0 gives byte-identical region maps for these runs (see
[Checks](#checks)), so either version reproduces the paper.

## Data (not included)

The input data are not redistributed here. The scripts expect them under
`<workdir>/data/`:

```
data/
  rasters/
    agb-YYYY-MM-DD.tif  lor-…  cover-…  dens-…        quarterly attributes, 30 m (2016-01 to 2023-10)
    proxies_fitted/SRef_UTM17S_2016_fitted_proxy_v2.dat     2016 Landsat fitted proxy (NTEMS), ENVI
    change_attribution/Attribution_UTM17S_v2.dat            NTEMS C2C change attribution, ENVI
    change_metrics/SRef_17S_Greatest_Change_Year.dat        NTEMS C2C greatest-change year, ENVI
  ABA layers SPL 2018/RMF_20m_T130cm_{top_height,lor,ba_ha}_FOR.tif   2018 lidar ABA, 20 m
  species/rmf_spcomp.tif                                    species proportions, 9 bands, 20 m
  FRI/RMF_PolygonForest.{shp,dbf,…}                         Forest Resources Inventory polygons
inputs/rmf_boundary_30m.tif                                 forest-unit boundary (Fig. 1 only)
```

Data sources are described in Section 3 of the paper.

## Setup

- Python ≥ 3.10 with numpy, scipy, rasterio, matplotlib, shapely and pyproj.
  The paper used Python 3.12, numpy 2.5, scipy 1.18, rasterio 1.5, matplotlib 3.11, shapely 2.1 and pyproj 3.8.
- R with `terra`, for the figure scripts in `figures/`.
- Build the engine from the repository root with `cargo build --release`, or point `STANDSEG_EXE` at a binary.
- `RMF_WORKDIR` sets the working folder, which holds `data/` and receives every output. The default is `workflows/rmf_temporal/work/` (gitignored).
- Outputs are several GB: about 1.6 GB for the main run and about 1.5 GB for the sensitivity runs, after lossless compression.

## Running

From `scripts/`, in this order:

| Step | Command | Paper |
|---|---|---|
| Inputs and change masks | `python temporal.py prep` | §4.2–4.3 |
| Segmentation over all dates | `python temporal.py run`, then `python temporal.py stats` | §4.4–4.6, Fig. 7–8 |
| Ward threshold selection | `python merge.py sweep` | §4.6, §5.4, Table 7, Fig. 6 |
| Homogeneity, stability, independent baseline | `python validate.py` | §5.2–5.3, Tables 5–6, Fig. 4–5 |
| Change vs NTEMS C2C | `python validate_change.py` | §5.1, Table 4, Fig. 3 |
| Sensitivity analyses (thresholds, attribute-seeded T1, FRI initialisation) | `sh sensitivity_all.sh` | supplementary |
| Persistent-stand trends, regrowth, area checks | `python review_checks.py` | supplementary |
| Detected loss vs NTEMS areas; agreement by disturbance class | `python review_change_areas.py`, `python review_disturbance.py` | §5.1, supplementary |
| Random Voronoi baseline | `python review_voronoi.py` | §5.3 |
| Figure data for R | `python export_r_figures.py`, then `Rscript <fig>.R` in each `figures/<fig>/` | Figs. 1–8 |

`temporal.py`'s docstring describes the per-date loop. Each script's docstring
gives its outputs.

`validate_change.py` also compares an AGB-only variant of the run (Fig. 3). To
reproduce it, run `temporal.py` with `ATTRS` reduced to AGB into
`<workdir>/temporal_agb/`. Only its `change/` folder is read.

## Checks

**Engine versions.** The paper's standseg calls were replayed with v0.2.1
(`8315adb`) and v0.3.0 (`a80ac0d`), using the same inputs and arguments. The
region maps were compared pixel for pixel, and all 6 were identical (13,324,410
pixels each):
- T1 phase 1 on Landsat: 289,322 micro-segments;
- T1 phase 2: 89,521 segments, before the Ward merge;
- masked phase 1 and phase 2 at 2021-07-11 and 2022-07-10, the two dates with the most change.

**Compressed inputs.** The analysis was re-run from losslessly compressed GeoTIFFs. It reproduced the
paper's numbers exactly:
- 26,255 ha detected loss and 14,133 ha overlap with C2C harvest;
- 45,128 segments in July 2018, with R² 0.743 and Moran's I 0.680 for Lorey's height.

standseg reads deflate-compressed GeoTIFFs with byte-identical results.

## Files

```
PARAMETERS.md          every setting, with where it lives in the code and how it was chosen
scripts/               the workflow (Python) and sensitivity_all.sh
figures/<fig>/<fig>.R  R scripts for the paper figures; their data/ is written by export_r_figures.py
```
