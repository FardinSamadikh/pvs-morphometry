# Perivascular space diameter and regional volume P90

Given an existing perivascular space (PVS) segmentation, this Python module measures the largest segmented components within one scan and measurement region. It selects components by their **volume** and calculates their **diameter** in millimeters.

In my 7T MRI research, I use perivascular space morphology to study its relationship with vascular pulsatility. [Research project and methods guide](https://fardinsamadikh.github.io/assets/research-code/pvs-morphometry/)

## Run the acquired MRI example

From the repository root, run one command with Python 3.9–3.12.

```sh
python3 run_example.py
```

To run BOLD–CSF, PVS and QSM together, use `python3 run_all_examples.py` from this checkout. It runs each project in turn, shares downloads and segmentation software, and clones any missing projects beside this repository. Existing checkouts are preserved. [Combined launcher](run_all_examples.py)

The first run downloads the versioned T2 MRI and its manually refined PVS annotation from OpenNeuro. It installs the analysis and CPU segmentation dependencies in a private cache and downloads approximately 265 MB of SynthSeg model weights. The command runs SynthSeg-robust on the T2, maps left and right cerebral white matter to the native PVS grid, computes bilateral and hemisphere-specific measurements, and renders the figures and viewer. The first run needs internet access and several GB of free disk space. The launcher can install a private prebuilt segmentation environment when the host Python or compiler is unsuitable. Subsequent runs reuse verified inputs and the scan’s segmentation.

Open **`run/example/viewer.html`** directly in a browser to rotate the measured components and view their original T2 sections offline. The output folder also contains the regional CSVs, `wm-hemispheres.nii.gz` (1 = left, 2 = right), segmentation QC, the gallery, and a manifest with input hashes and software versions. [Acquired scan and measurements](walkthrough/acquired/README.md)

### Run your own scan

```sh
python3 run_example.py --t2 subject_T2w.nii.gz --pvs subject_pvs.nii.gz --output run/subject
```

Supply a whole-brain 3-D anatomical T2 MRI and an existing binary PVS annotation on the same orthogonal voxel grid with spatial units declared in mm. The command generates the cerebral white-matter masks from that subject’s T2. It writes regional measurements, component widths, segmentation QC and a three-plane overlay on the original MRI in `run/subject/regions-qc.png`. Regions with fewer than ten eligible components receive an explicit status in the regional CSV. The gallery and offline 3D viewer reproduce the public example. The PVS annotation itself is an input in both modes. Use `--cache PATH` to choose the download and model cache or `--threads N` to set segmentation CPU threads.

## Explore the measured spaces in 3D

**[Open the interactive PVS viewer](https://fardinsamadikh.github.io/pvs-morphometry/walkthrough/acquired/viewer/)**. Select one of the 36 volume-selected components to rotate its 3D mask, inspect its width and skeleton, and locate it in axial, coronal and sagittal views of the acquired T2 scan.

[![Rotating view of the annotated PVS distribution inside the white-matter outline. Amber structures meet the bilateral volume P90. Select the image to open the interactive viewer.](walkthrough/acquired/gallery/pvs-turntable.gif)](https://fardinsamadikh.github.io/pvs-morphometry/walkthrough/acquired/viewer/)

Three components sit exactly at the volume cutoff. Each contains 29 voxels (**14.848 mm³**), yet their maximum digital widths range from **1.60 to 2.26 mm**. Compare them at one scale in the gallery, or open each on the MRI. [Three shapes at the same volume](walkthrough/acquired/gallery/README.md) · [Component 136](https://fardinsamadikh.github.io/pvs-morphometry/walkthrough/acquired/viewer/?component=136) · [Component 198](https://fardinsamadikh.github.io/pvs-morphometry/walkthrough/acquired/viewer/?component=198) · [Component 402](https://fardinsamadikh.github.io/pvs-morphometry/walkthrough/acquired/viewer/?component=402) · [Still image of the whole white-matter distribution](walkthrough/acquired/gallery/white-matter-pvs-3d.png)

## PVS measurements on an acquired T2-weighted brain scan

[![An acquired T2-weighted MRI shown beside the published PVS annotations, the estimated white-matter boundary and the PVS components retained by volume.](walkthrough/acquired/01-acquired-mask.png)](walkthrough/acquired/README.md)

On the first scan in the public HCP-Aging PVS release, **36 of 343** eligible components met the bilateral 90th-percentile volume cutoff of **14.85 mm³**. Their mean maximum diameter was **1.71 mm**. Mean skeleton-based diameter was **1.61 mm** across the 35 retained components with a nonempty skeleton. The guide shows the manually refined PVS labels on the acquired 0.8 mm T2, how left and right white matter were defined, and how each width was calculated. [Acquired MRI, component measurements and QC](walkthrough/acquired/README.md) · [Source data](https://doi.org/10.18112/openneuro.ds005595.v1.0.0)

## Follow one synthetic mask through the measurements

A synthetic rod crosses a regional boundary. Follow its voxels through 3-D labeling, volume P90 selection, diameter estimation and the final regional fractions. [Open the five-stage illustrated walkthrough](walkthrough/README.md)

[![Walkthrough preview showing the synthetic thick rod's distance map, its five skeleton voxels, and measured diameters along the skeleton.](walkthrough/04-distance-and-skeleton.png)](walkthrough/README.md)

## Synthetic result

Two rods in this ten-component phantom tie at the regional volume P90 of **5.625 mm³**. Each occupies 45 voxels on a 0.5 mm isotropic grid. The long rod (45 × 1 × 1 voxels) has a maximum diameter of **1.0 mm**. The shorter rod (5 × 3 × 3 voxels) reaches **2.0 mm**. Their mean diameters along the skeleton are 1.0 and 1.6 mm, respectively.

![Component volumes for ten synthetic rods and side projections of the two selected rods. Both reach the 5.625 mm³ cutoff, with maximum diameters of 1.0 and 2.0 mm.](results/synthetic_volume_and_diameter.png)

The CSV lists all ten volumes. Diameter and skeleton fields are empty for the eight rods below the cutoff. [Component measurements (CSV)](results/synthetic_component_metrics.csv)

To regenerate the figure and CSV, run these commands in the repository's Python environment.

```sh
python -m pip install -r requirements-example.txt
python plot_example.py
```

## Use the measurement module with existing masks

With the dependencies in `requirements.txt` installed, these lower-level commands support an in-memory phantom or an existing binary white-matter mask and optional ROI.

```sh
python pvs_morphometry.py --demo
python pvs_morphometry.py --pvs pvs_mask.nii.gz --wm white_matter.nii.gz
python pvs_morphometry.py --pvs pvs_mask.nii.gz --wm white_matter.nii.gz --region roi.nii.gz > measurements.json
```

Supply binary 3-D masks containing 0 and 1. All images must share shape and affine, use millimeters, and have orthogonal voxel axes. Rotation, reflection and anisotropic voxel spacing are supported. The phantom has ten separate digital rods with volumes of 2 through 11 mm³. Its P90 is 10.1 mm³. The 11 mm³ rod has a digital width of 2 mm on the 1 mm isotropic grid.

## Definitions

1. Intersect the PVS mask with white matter. Label 26-connected components, including corner contacts. With an optional binary region of interest (ROI), assign a component to that region only when **more than half** its white-matter voxels fall inside. Measure the entire assigned component, preserving the width of structures crossing a regional boundary.
2. Use components with at least two voxels by default. The `--include-singletons` option reproduces the alternative eligibility convention. A region needs at least ten eligible components for the percentile and post-selection measures. An empty or sparse region returns an explicit status and JSON `null` for those measures. Raw regional PVS fraction remains available whenever the region contains white matter.
3. Compute the linearly interpolated P90 of eligible component volumes. Because voxel volume is constant within a scan, the code first calculates the percentile of voxel counts, retains counts at or above that threshold, and multiplies by voxel volume to report mm³. All ties are retained. The number selected can exceed 10% of components.
4. For each retained component, calculate the spacing-aware Euclidean distance from each foreground voxel center to the nearest background voxel center. The cropped component has one layer of background padding. **Maximum diameter** is twice the largest distance anywhere in the component. **Mean diameter** is twice the distance averaged along the component's 3-D Lee skeleton. These are digital-mask width estimates that depend on voxel size and segmentation.
5. Report the arithmetic average of component maxima as `mean_maximum_diameter_mm`. Report the arithmetic average of component mean diameters as `mean_diameter_mm`. Each component contributes equally. If thinning yields an empty skeleton, its maximum diameter and volume still contribute. Its mean diameter is undefined and omitted from the average, and the report counts these cases.
6. `retained_fraction_percent` is the volume of retained, region-assigned PVS voxels **inside the ROI**, divided by the ROI's white-matter volume, multiplied by 100. `all_pvs_fraction_percent` uses all segmented PVS voxels inside the same ROI before component selection.

## Scope and verification

This standalone adaptation combines the regional volume-selection rules and component diameter calculations from a research workflow. It covers whole white matter and a supplied binary ROI. The full cohort workflow also supported atlas-specific ownership across multiple labels, bilateral parcel grouping, participant/visit matching, quality review and statistical models. A binary ROI uses the strict-majority rule for a composite region. Results can differ from assigning a component to the largest of several competing atlas labels. Vesselness detection thresholds belong to upstream segmentation.

The included tests exercise anisotropic spacing, volume-percentile ties, 26-connectivity, cross-boundary components, sparse regions, empty skeletons, component weighting, and synthetic NIfTI input from the command line. Verified with Python 3.12, NumPy 1.26.4, SciPy 1.13.0, scikit-image 0.22.0 and NiBabel 5.2.1.
