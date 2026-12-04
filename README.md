# Confocal segmentation and analysis of *Myxococcus xanthus*

This repository contains the MATLAB segmentation pipeline and R statistical
analysis notebooks associated with the study of cell density, alignment,
orientation, morphology, and C-signal-dependent gene expression during
*Myxococcus xanthus* fruiting-body development.

> **Citation:** Y. Hoang, Joshua L. Franklin, Yann S. Dufour, and Lee Kroos,
> "Cell density, alignment, and orientation correlate with C-signal-dependent
> gene expression during *Myxococcus xanthus* development," *Proceedings of
> the National Academy of Sciences* 118(45): e2111706118 (2021).
> DOI: [10.1073/pnas.2111706118](https://doi.org/10.1073/pnas.2111706118)

## Repository contents

### MATLAB segmentation pipeline

| Path | Purpose |
| --- | --- |
| [`segmentation_matlab/segment_myxo_confocal.m`](segmentation_matlab/segment_myxo_confocal.m) | Main entry point. Reads TIFF or ND2 stacks, isolates and normalizes a segmentation channel, performs 3-D Hessian filtering and segmentation, cleans branched objects, measures cells and skeletons, extracts fluorescence in additional channels, and writes labeled/processed TIFF stacks and a `_cellstats.txt` table. |
| [`segmentation_matlab/hessianFilter3D.m`](segmentation_matlab/hessianFilter3D.m) | Computes the eigenvalues of the 3-D Hessian tensor at configurable Gaussian scales using `eig3volume`. |
| [`segmentation_matlab/dilateLabels.m`](segmentation_matlab/dilateLabels.m) | Expands a 3-D label image into nearby valid voxels and fills gaps without changing the label IDs. |
| [`segmentation_matlab/eig3volume.c`](segmentation_matlab/eig3volume.c) | MEX-source implementation of symmetric 3x3 matrix eigen decomposition for the Hessian filter. |
| [`segmentation_matlab/eig3volume.mexmaci64`](segmentation_matlab/eig3volume.mexmaci64) | Precompiled `eig3volume` MEX binary for 64-bit macOS. |
| [`segmentation_matlab/eig3volume.mexw64`](segmentation_matlab/eig3volume.mexw64) | Precompiled `eig3volume` MEX binary for 64-bit Windows. |

The pipeline requires MATLAB, functions from the Image Processing Toolbox,
and `bfopen`/Bio-Formats support when reading `.nd2` files. Keep the MATLAB
source and matching MEX binary on the MATLAB path.

Call the main function with:

```matlab
segment_myxo_confocal(file_name, total_channel_nb, channel_to_segment)
```

- `file_name`: TIFF or ND2 image stack.
- `total_channel_nb`: number of channels stored in the stack.
- `channel_to_segment`: 1-based index of the channel used for segmentation.

For a segmented TIFF named `sample.tif`, the function writes output files whose
names begin with `sample_`:

- `_labels.tif`: segmented cell labels
- `_skeleton.tif`: cell skeleton labels
- `_norm.tif`: normalized segmentation channel
- `_hessian.tif`: Hessian response
- `_cellstats.txt`: region properties for every segmented object

The text table includes volume, centroid, orientation, eigenvalues and
eigenvectors, equivalent diameter, principal-axis lengths, solidity,
surface area, sphericity, fluorescence statistics, skeleton length, and
estimated width.

### R analysis

| Path | Purpose |
| --- | --- |
| [`analysis_R/figure_notebook.Rmd`](analysis_R/figure_notebook.Rmd) | Main figure workflow: loads the raw object tables, filters debris and invalid objects, reclusters morphology with Mclust, fits Bayesian and GAM models, and generates figures and contrast/hypothesis tables for Figures 2-5. |
| [`analysis_R/cell_alignment_notebook.Rmd`](analysis_R/cell_alignment_notebook.Rmd) | Keeps all z-heights, derives radial location and cell orientation/alignment measures, fits radial Bayesian models, and creates the arrangement outputs used in Figure 3. |
| [`analysis_R/supporting_figures.rmd`](analysis_R/supporting_figures.rmd) | Supporting analyses and figures, including spores, morphological clusters and models, spatiotemporal distributions, C-signal fluorescence, and Pvan-inducible fluorescence. |

The notebooks use R packages including `tidyverse`, `mclust`, `brms`,
`tidybayes`, `furrr`, `mgcv`, `cowplot`, `ggforce`, `modelr`, `GGally`, and
`gt`. They are designed to run interactively in RStudio and assume the working
directory is [`analysis_R/`](analysis_R/).

Run the notebooks in this order:

1. `figure_notebook.Rmd`
2. `cell_alignment_notebook.Rmd`
3. `supporting_figures.rmd`

Several blocks fit computationally intensive Bayesian models. The notebooks
cache those fits as RDS files and can take substantial time and memory.
Some commented blocks intentionally skip reclustering; rerunning them requires
rechecking and updating the cluster-to-morphology label mapping.

## Supplied data

The repository includes 60 raw object-statistics tables under
[`analysis_R/csv/raw_data/`](analysis_R/csv/raw_data/), covering 24 fruiting
bodies (`body_1` through `body_24`) at 27, 30, 36, and 48 hours post-stratification.
The 60 tables contain 28,145 segmented-object records. Each file represents one
confocal image stack and contains morphology and intensity measurements exported
by the MATLAB pipeline.

Fruiting-body strain and experiment assignments:

| Fruiting bodies | Strain or construction | Experiment |
| --- | --- | --- |
| 1-3 | YH8; Pvan-tdTomato | Acquisition settings optimized per time point; Figures 2, 3, S4, S5 |
| 13-15 | YH7; Pvan-mNeongreen | Constant acquisition settings over time; Figure S9 |
| 16-18 | YH8; Pvan-tdTomato | Constant acquisition settings over time; Figure S9 |
| 19-21 | YH14; Pdev-tdTomato + Pvan-mNeongreen | Figures 2-5 and S4, S5, S8 |
| 22-24 | YH15; PfmgE-tdTomato + Pvan-mNeongreen | Figures 2-5 and S4, S5, S8 |

[`analysis_R/csv/spores.csv`](analysis_R/csv/spores.csv) contains paired spore
counts at 0 and 2 µg/mL FM 4-64 for Supporting Figure 2B.
It is separate from the segmented-object data.

## Generated analysis layout

The notebooks expect and create the following folders:

```text
analysis_R/
├── csv/
│   ├── arrangement/
│   ├── correlations/
│   ├── fluorescence_hypotheses/
│   │   ├── max_distances/
│   │   └── max_distances_total_fluor/
│   ├── hypothesis/
│   │   ├── figure_3/
│   │   │   ├── maximum_radial_proportions/
│   │   │   └── val/
│   │   └── [additional figure hypothesis tables]
│   └── raw_data/
├── rds/
│   └── model_rds/
│       ├── radius_angle_align/
│       ├── radius_density/
│       ├── radius_intensity/
│       └── radius_label/
├── val/
├── figure_2/
├── figure_3/
├── figure_4/
├── figure_5/
└── figure_supplemental/
```

Create these directories if they are absent. R notebooks also write intermediate
tables and RDS objects throughout the `csv/` and `rds/` trees and save PNG
figures in the corresponding `figure_*` directories.

## License

The source and data in this repository are distributed under the GNU General
Public License v3. See [`LICENSE`](LICENSE).
