# Parameter settings used for the paper runs

All values are constants in the scripts (mostly the top of `scripts/temporal.py`);
nothing is read from a configuration file. The values below are the ones the
published maps were produced with.

## Grid and dates

| Setting | Value | Where |
|---|---|---|
| Grid | 30 m, the quarterly attribute grid (UTM 17N) | `temporal.grid()` |
| Analysis area | forest pixels valid in all four attributes at every date | `temporal.prep()` |
| Series | 32 quarterly dates, 2016-01 to 2023-10 | `temporal.dates()` |
| First date (T1) | 2016-07-01; 30 dates from T1 to 2023-10-01 | `T1` |

## Segmentation inputs

| Setting | Value | Where |
|---|---|---|
| Attributes | AGB, Lorey's height, canopy cover, stem density | `ATTRS` |
| Smoothing | 3 × 3 spatial median, then the median of the current and next three quarters | `SPATIAL_MEDIAN`, `WINDOW` |
| Scaling | fixed min–max to 1–255, same bounds at every date: AGB 300 Mg ha⁻¹, Lorey's height 30 m, cover 100 %, density 3,000 stems ha⁻¹; 0 = nodata | `ATTRS`, `scale()` |
| T1 image | 2016 Landsat fitted proxy, 6 bands, bilinear to the grid, each band stretched to 1–255 between its 1st and 99th percentiles over forest | `prep_landsat()` |
| Treed / non-treed | pixel treed at AGB ≥ 20 Mg ha⁻¹; a segment is non-treed if under half its pixels are treed | `NONTREED` |

## standseg settings

| Step | Arguments | Where |
|---|---|---|
| Phase 1 at T1 (Landsat, 6 bands, `-M` forest mask) | `-t 50 -m 1 -n 3,3,36` | `P1_LANDSAT` |
| Phase 1 at later dates (4 attributes, `-M` change mask) | `-t 40 -m 1 -n 3,3,36` | `P1_ATTR` |
| Phase 2 / segment development, every date: `--rmap` on the phase-1 (T1) or combined (later) map, `--stage2` the 4 scaled attributes of that date | `--n2 22,5556` (2–500 ha) | `N2` |

Provenance:
- `-t 50` is the tolerance of Ye et al. (2025a) for 8-bit Landsat proxies.
- `-m 1` and `-n 3,3,36` were tuned in this study (Ye et al. used `-m 0.2 -n 9,18,36`).
  They were tuned toward a mean micro-segment of about 20 px at 20 m as `5,5,80`, then converted to 30 m pixels by area.
- `-t 40` for four bands scales a one-band tolerance of 20 by √(number of bands). The same rule gives √6 × 20 ≈ 49 for Landsat.
- The 2 ha phase-2 floor matches the inventory polygon-size distribution (`scripts/inventory_sizes.py`).

## Change detection

| Setting | Value | Where |
|---|---|---|
| Loss / gain threshold | shift ≥ max(50 Mg ha⁻¹, 0.5 × max(before, after)); both criteria must hold | `LOSS_ABS`, `LOSS_REL` |
| Before / after levels | medians over up to 4 quarters each side, at least 2 | `WINDOW`, `MIN_WINDOW` |
| Confirmation | ≥ 25 % shift in the same direction in at least one of height, cover, density | `CONFIRM_REL` |
| Minimum patch | 11 px (≈ 1 ha), 8-connected; holes ≤ 11 px filled | `MIN_PATCH`, `HOLE_MAX` |
| Regrowth | AGB from < 20 to ≥ 35 Mg ha⁻¹ with a rise ≥ 15, only where non-treed at T1 or after a detected loss | `REGROW_TO`, `REGROW_RISE` |

## Similarity (Ward) merge

| Setting | Value | Where |
|---|---|---|
| Cost | n_a n_b / (n_a + n_b) · ‖Δ mean‖² over the four scaled attributes | `merge.py` |
| Constraints | never treed with non-treed; never past 5,556 px (500 ha) | `merge.NMAX` |
| Threshold | 17,636 DN² px | `MERGE_COST` |
| Updates | restricted: only pairs that include a segment created at that date | `temporal.py run` |

How the threshold was selected (`python scripts/merge.py sweep`):
1. On the T1 map (89,521 segments), the merge sequence was recorded once.
2. Prefixes of 0, 10, …, 70 % of the segment count were scored with the Johnson & Xie (2011) global score. The score is area-weighted variance plus Moran's I, each normalised over the candidates, computed on the four input attributes only.
3. The minimum was at 50 % (score 0.821, 44,761 segments). 17,636 is the Ward cost reached at that point.

## Validation

| Setting | Value | Where |
|---|---|---|
| Reference date for homogeneity | 2018-07-14 | `validate.LIDAR_DATE` |
| Homogeneity attributes | 2018 SPL lidar Lorey's height and basal area (20 m ABA) and species proportions (9 bands), averaged onto the 30 m grid | `validate.attributes()` |
| Change reference | NTEMS C2C change attribution and greatest-change year | `validate_change.py` |
| Recall years | C2C 2017–2023; precision also accepts C2C 2016 | `validate_change.YEARS` |
| Threshold sensitivity grid | 30 / 50 / 70 Mg ha⁻¹ × 0.3 / 0.5 / 0.7 | `sensitivity.GRID_ABS`, `GRID_REL` |
| Random baseline | 10 random Voronoi partitions at 45,128 and 62,077 cells, seed 20261123 | `review_voronoi.py` |
