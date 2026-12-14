# Paper figures in R

One folder per figure in the paper, each with an R script
that redraws it. Run a script from inside its folder; it writes a PDF and a
300 dpi PNG next to itself.

```
Rscript fig1_study_area.R
```

| Folder | Figure | Packages |
|---|---|---|
| fig1_study_area | 1. Study area and detected loss | terra |
| fig1_study_area_structure | 1 (alternative). Study area and 2016 segments, height × volume | terra |
| fig2_workflow | 2. Workflow diagram (no data) | base R |
| fig3_change_vs_c2c | 3. Detected loss vs C2C harvesting | base R |
| fig4_boundary_stability_map | 4. Boundary change 2016 to 2023 | terra |
| fig5_validation | 5. Stability, same-date fit, homogeneity | base R |
| fig6_oversplitting_tradeoff | 6. Raising the phase-2 floor, three attributes | base R |
| fig_homogeneity_comparison | Homogeneity vs inventory and random polygons (replaces the table; number to be set) | base R |
| fig7_segment_evolution | 7. Segments over four dates | terra |
| fig8_segment_stats | 8. Segment statistics per quarter | base R |

Each script's header describes its data files. Rasters are GeoTIFF in
EPSG:26917 (NAD83 / UTM 17N). The data were exported from the analysis by
`../scripts/export_r_figures.py`; re-run it after the analysis changes, then the
R scripts.
