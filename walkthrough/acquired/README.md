# PVS morphometry on an acquired HCP-Aging T2 scan

This example uses the acquired T2-weighted MRI and matching, manually refined white-matter perivascular space (PVS) annotation for **sub-001** in OpenNeuro **ds005595 v1.0.0**. It uses the first indexed scan from the 200-participant release. Chai and colleagues created the upstream labels using automated initialization followed by human refinement. This walkthrough supplies the white-matter denominator and measures the labeled structures with the repository’s morphometry code. [Versioned dataset](https://doi.org/10.18112/openneuro.ds005595.v1.0.0) · [Chai et al., dataset methods, preprint](https://doi.org/10.1101/2025.03.19.25324269)

## Explore the 3D anatomy

[![Two oblique views of all annotated PVS components that intersect white matter on this scan. The 36 components at or above the bilateral volume threshold are highlighted.](gallery/white-matter-pvs-3d.png)](https://fardinsamadikh.github.io/pvs-morphometry/walkthrough/acquired/viewer/)

Open the viewer to rotate a component, compare its peak and skeleton-based widths, and inspect the corresponding T2 sections. The gallery shows three components with the same volume at a common physical scale. [Open the interactive viewer](https://fardinsamadikh.github.io/pvs-morphometry/walkthrough/acquired/viewer/) · [Gallery and rendering method](gallery/README.md)

## Locate the annotation on the T2 image

![The acquired T2 slice is shown without overlay, with the white-matter outline and PVS annotation, and with volume-selected components highlighted.](01-acquired-mask.png)

The images use the same oblique axial slice on the original **208 × 300 × 320** grid at approximately **0.8 mm isotropic** resolution. The slice was selected by the greatest number of annotated voxels inside the cerebral white-matter mask. The blue outline follows the subject’s white matter, turquoise marks accepted PVS labels, and amber marks voxels belonging to volume-selected components. The analysis uses the entire 3-D acquisition.

FreeSurfer SynthSeg-robust 2.0 segmented the acquired T2 independently of the PVS labels. We transferred left and right cerebral white matter (FreeSurfer IDs 2 and 41) to the native PVS grid using nearest-neighbor interpolation under the NIfTI affines. The downloadable map stores left WM as 1, right WM as 2 and everything else as 0. The T2 and PVS labels keep their original voxel grids. [Download the native hemisphere mask](wm-hemispheres.nii.gz) · [SynthSeg method and automated QC](https://doi.org/10.1073/pnas.2216399120)

## Select components by 3-D volume

![Sorted whole-WM component volumes and their P90 cutoff alongside regional volume fractions using hemisphere-specific thresholds.](02-volume-selection.png)

The code labels all 26-connected components in the intersection of the annotation and white matter. A hemisphere owns a component when more than half of its WM voxels lie on that side. Singleton components count toward the raw volume fraction. Components with two or more voxels are eligible for the volume threshold. For each region the code linearly interpolates P90 over eligible component volumes and retains every component at or above that cutoff.

| Region | Eligible | P90 volume (mm³) | Retained | Mean maximum width (mm) | Mean skeleton width (mm) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Bilateral | 343 | 14.848 | 36 | 1.710 | 1.610 |
| Left | 180 | 12.851 | 18 | 1.747 | 1.623 |
| Right | 163 | 18.637 | 17 | 1.678 | 1.610 |

The last two columns summarize retained components with equal component weights. The mean maximum averages the peak width of every retained component. The mean skeleton width averages each available component-wise mean. Regional PVS volume fractions and source counts are included in the downloadable tables. [Regional measurements](regional-measurements.csv) · [Full bilateral component ledger](component-ledger.csv) · [Widths for each retained component and region](retained-components.csv)

## Inspect one measured width

![Enlarged T2 detail and selected component contour beside a projection of its 3-D widths and thinning skeleton.](03-distance-and-skeleton.png)

Component 11, the largest in bilateral WM, occupies **104 voxels (53.25 mm³)**. Its maximum digital width is **2.263 mm**. Its mean along the 31-voxel skeleton is **1.621 mm**. At a foreground voxel center $x$, the code evaluates $d(x)=2\min_{b \in B}\lVert x-b\rVert_2$, where $B$ contains the neighboring background voxel centers and distances use the NIfTI spacings in mm. The maximum is taken over all foreground voxels. The component mean is taken on its 3-D Lee skeleton. The right panel projects the full 3-D distance and skeleton onto the same view direction as the first two panels. [Morphometry implementation](../../pvs_morphometry.py) · [Lee et al., 3-D thinning](https://doi.org/10.1006/cgip.1994.1042)

## Quality checks and interpretation

Of the 4,705 annotated voxels, **4,571 (97.15%)** lie in the estimated WM mask and 134 fall outside. Masking can split connected structures. The 421 original components become 425 after intersection with WM, including 82 singletons. Bilateral P90 corresponds to **29 voxels (14.848 mm³)**. Ties yield 36 retained components out of 343 eligible. No eligible component crossed the WM hemisphere masks on this scan. One of the 36 bilateral retained components had an empty Lee skeleton, so 35 contribute to the bilateral mean skeleton width. All 36 contribute to the mean maximum width.

The bilateral WM denominator is **947,946 voxels (485.35 mL)**. All accepted annotation occupies **0.4822%** of this volume. The retained components occupy **0.1697%**. SynthSeg’s predicted general white-matter QC score was **0.8471**. The QC model estimates anatomical segmentation quality and the PVS labels reflect the dataset authors’ manual refinement. No independent manual WM reference was available for this scan. [SynthSeg QC output](synthseg-qc.csv)

At this resolution a one-voxel-thick object has a minimum center-to-background-center diameter of approximately **1.60 mm**. Measured widths depend on resolution, interpolation of the anatomical WM boundary, voxel connectivity and the upstream annotation. Touching spaces can share a component. These values describe segmented structures in one scan. Individual-vessel caliber and population trends would require additional evidence. [Grid checks, input hashes and counts](qc.json)

## Reproduce the figures and measurements

From the repository root, download the two versioned inputs directly from OpenNeuro. The script checks both files’ SHA-256 hashes and their physical grids. Supply the included hemispheric WM map to recreate the numerical outputs and figures.

```sh
python -m pip install -r requirements-example.txt
mkdir -p run/pvs-sub001
DATA=run/pvs-sub001
HERE=walkthrough/acquired
SOURCE=https://openneuro.org/crn/datasets/ds005595/snapshots/1.0.0/files
curl -fL "$SOURCE/sub-001:anat:sub-001_T2w.nii.gz" -o "$DATA/t2.nii.gz"
curl -fL "$SOURCE/derivatives:mask:sub-001:sub-001_desc-mask_PVS.nii.gz" -o "$DATA/pvs.nii.gz"
python "$HERE/analyze.py" --t2 "$DATA/t2.nii.gz" --pvs "$DATA/pvs.nii.gz" \
  --wm "$HERE/wm-hemispheres.nii.gz" --output "$DATA/reproduced"
```

To regenerate the WM mask, run the official FreeSurfer SynthSeg command on the original T2, then pass the segmentation file to the same script. This run used the official implementation at commit `621781f8fcc9e2d4a3cd07efbebc67358d2576e3`, with FreeSurfer’s `synthseg_robust_2.0.h5` and `synthseg_qc_2.0.h5`. [Official implementation](https://github.com/freesurfer/freesurfer/blob/621781f8fcc9e2d4a3cd07efbebc67358d2576e3/mri_synthseg/mri_synthseg) · [FreeSurfer usage](https://surfer.nmr.mgh.harvard.edu/fswiki/SynthSeg)

```sh
mri_synthseg --i "$DATA/t2.nii.gz" --o "$DATA/synthseg.nii.gz" \
  --robust --qc "$DATA/qc.csv" --cpu --threads 4 --noaddctab
python "$HERE/analyze.py" --t2 "$DATA/t2.nii.gz" --pvs "$DATA/pvs.nii.gz" \
  --synthseg "$DATA/synthseg.nii.gz" --output "$DATA/rebuilt"
```

Chai et al. released the T2 and PVS annotation under CC0. HCP-Aging acquisition was supported by NIH U01AG052564. The figures, derived WM map and morphometry tables were generated from that public release. The regional analysis used NiBabel 5.5.0, NumPy 2.5.5, SciPy 1.18.1, scikit-image 0.26.0 and Matplotlib 3.11.2. [Release metadata, authors and license](https://raw.githubusercontent.com/OpenNeuroDatasets/ds005595/1.0.0/dataset_description.json) · [CC0 dedication](https://creativecommons.org/publicdomain/zero/1.0/)
