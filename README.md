# Phenomics Pipeline: UAV LiDAR + Sentinel-2 Integration

[![R](https://img.shields.io/badge/R-276DC3?logo=r&logoColor=white)](https://www.r-project.org/)

A reproducible R workflow that fuses Sentinel-2 multispectral indices with UAV LiDAR canopy metrics to predict crop canopy traits using random forest regression.

**Author:** Sangay Dorji ([ORCID](https://orcid.org/0000-0002-8244-6828))
**Study area:** Gatton, Queensland, Australia

## What it does

- **Sentinel-2 multispectral data**: NDVI and NDRE from monthly composites
- **UAV LiDAR canopy metrics**: 95th-percentile height (zq95) and canopy height model (CHM)
- **Random forest modelling** with `ranger`
- **Spatial prediction and validation** across the full study area

## Workflow

1. Build Sentinel-2 monthly composites
2. Extract LiDAR canopy metrics
3. Align coordinate reference systems (WGS 84 / UTM 56S, EPSG:32756 → GDA94 / MGA 56, EPSG:28356)
4. Sample pixels
5. Fit random forest regression
6. Analyse variable importance
7. Predict traits across the full area

## Model performance (example)

| Metric | Value |
|---|---|
| RMSE | ≈ 1.6 m |
| R² (5-fold CV) | ≈ 0.60–0.64 |

## Repository structure

```
Phenomics/
├── src/              # R scripts for the workflow
├── docs/             # Documentation
├── Phenomics.Rproj   # RStudio project
└── README.md
```

## Getting started

1. Clone the repository and open `Phenomics.Rproj` in RStudio.
2. Install the required packages (e.g. `terra`, `ranger`).
3. Update input data paths in the scripts in `src/` to point to your Sentinel-2 and LiDAR data.

## Skills demonstrated

Remote sensing preprocessing · CRS handling and raster alignment · Machine learning (random forest) · Cross-validation · Reproducible workflows

## Citation

If you use this workflow, please cite it using the "Cite this repository" button on GitHub (see `CITATION.cff`).
