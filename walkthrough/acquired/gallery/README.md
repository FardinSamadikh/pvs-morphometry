# A 3-D gallery of white-matter PVS

These views use the **same acquired T2-weighted MRI and published, manually refined PVS annotation** as the regional measurements. The scan is sub-001 from Chai and colleagues’ HCP-Aging release. The white-matter mask was estimated separately on the T2. [Original data](https://doi.org/10.18112/openneuro.ds005595.v1.0.0) · [Input masks and measurements](../README.md)

![Two oblique views of white matter from the acquired scan. Amber marks components retained by bilateral P90, with smaller segmented components in turquoise. White-matter surface, orientation indicators and 20 mm bars locate the labels.](white-matter-pvs-3d.png)

Both angles show the full 3-D intersection of the PVS annotation and cerebral white matter. The rendering draws every PVS component through a muted white-matter surface so that internal structures remain visible. Of 425 labeled components after masking, 343 contain two or more voxels. **36 components meet the bilateral volume cutoff** and appear in amber. Turquoise includes the smaller components and the 82 singletons. The images use anatomical RAS coordinates from the scan’s affine. R, A and S point toward the patient’s right, anterior and superior directions. Only the anatomical context surface is smoothed for display.

[Watch the rotating 3-D view (GIF)](pvs-turntable.gif) · [Inspect the retained components and widths](../retained-components.csv)

## Three different shapes at the same cutoff

![The three components tied at the cutoff are displayed at equal scale above their actual T2 slice and annotation. The more compact component has an amber marker at its internal peak width.](p90-shapes.png)

All three components tied at the cutoff of **29 voxels (14.848 mm³)**. The top row renders the exterior faces of the masked voxels with the same physical scale and camera angle. Amber dots project the centers of wider interior voxels through the visible surface. The lower row shows a native T2 slice with the boundary of that component and the same 28 × 28 voxel field of view in each panel. For each component, the slice contains the largest number of its voxels across the three native imaging planes.

| Component | Volume (mm³) | Maximum 3-D center span (mm) | Peak digital width (mm) |
| ---: | ---: | ---: | ---: |
| [136](https://fardinsamadikh.github.io/pvs-morphometry/walkthrough/acquired/viewer/?component=136) | 14.848 | 8.9 | 1.60 |
| [198](https://fardinsamadikh.github.io/pvs-morphometry/walkthrough/acquired/viewer/?component=198) | 14.848 | 6.9 | 2.26 |
| [402](https://fardinsamadikh.github.io/pvs-morphometry/walkthrough/acquired/viewer/?component=402) | 14.848 | 9.5 | 1.60 |

**Span** is the straight-line distance between the two most distant voxel centers of the component in 3-D. **Peak width** is twice the greatest distance from a component voxel center to its nearest background voxel center. Component 198 has the shortest span and the widest core of these three. The width estimates depend on the acquired voxel size and the annotation boundary. Each identifier refers to a connected image component. [Definitions and component ledger](../component-ledger.csv)

## Reproduce the gallery

From the repository root, download the T2 and PVS files as described in the acquired-data walkthrough and run the command below. It checks the input hashes, recomputes all volume-selected component IDs, checks the widths of the three cutoff ties, and writes both static images and the rotating GIF. Matplotlib’s Pillow dependency supplies the raster drawing and GIF encoder. [Input download commands](../README.md#reproduce-the-figures-and-measurements) · [Rendering code](render.py)

```sh
python -m pip install -r requirements-example.txt
python walkthrough/acquired/gallery/render.py \
  --t2 run/pvs-sub001/t2.nii.gz --pvs run/pvs-sub001/pvs.nii.gz \
  --output run/pvs-gallery
```

Chai et al. released the T2 and the white-matter PVS annotation under CC0. HCP-Aging acquisition was supported by NIH U01AG052564. The displays combine those inputs with the subject-specific cerebral white-matter map and this repository’s morphometry results. [Dataset credit and licensing](https://raw.githubusercontent.com/OpenNeuroDatasets/ds005595/1.0.0/dataset_description.json) · [CC0 dedication](https://creativecommons.org/publicdomain/zero/1.0/)
