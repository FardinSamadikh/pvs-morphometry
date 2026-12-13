# Explore a measured PVS component in 3D

[Open the interactive viewer](https://fardinsamadikh.github.io/pvs-morphometry/walkthrough/acquired/viewer/). Each selectable object is a labeled component from the HCP-Aging T2 scan used in the acquired-data walkthrough. The bilateral P90 volume cutoff retained 36 of 343 eligible components. The whole-mask locator includes all 425 connected components after the white-matter intersection, including 82 singletons. [Acquired scan and measurement definitions](../README.md)

[![Three annotated components have equal voxel counts but different extents and widths. Below each shape, its boundary is shown on a section of the acquired T2.](../gallery/p90-shapes.png)](https://fardinsamadikh.github.io/pvs-morphometry/walkthrough/acquired/viewer/?component=198)

## A comparison to try

Open components 136, 198 and 402. Each contains 29 voxels. Component 198 has the shortest maximum span between voxel centers and the largest peak digital width of the three. In each view, check the skeleton, the peak location and the matching T2 section. The source annotation, the hemisphere mask and the scan are shared across all three comparisons. [Component 136](https://fardinsamadikh.github.io/pvs-morphometry/walkthrough/acquired/viewer/?component=136) · [Component 198](https://fardinsamadikh.github.io/pvs-morphometry/walkthrough/acquired/viewer/?component=198) · [Component 402](https://fardinsamadikh.github.io/pvs-morphometry/walkthrough/acquired/viewer/?component=402) · [Same-scale gallery](../gallery/README.md)

## Where the geometry comes from

- The gray-scale backgrounds are native axial, coronal and sagittal T2 sections through the same selected voxel. If multiple voxels attain the component’s peak width, the viewer uses one nearest the component centroid. The overlay marks only the selected component’s voxels on that section.
- The model surface is a half-level isosurface of the binary component. Measurements use the original voxel mask. Local digital width is twice the physical distance from a foreground voxel center to the nearest background voxel center. The skeleton mean averages these widths over the 3D Lee skeleton. One retained component has an empty skeleton and still has a defined maximum width.
- The locator uses a simplified white-matter envelope for orientation. The full-resolution white-matter mask defines the measurements. Widths depend on the 0.8 mm sampling grid and the upstream PVS annotations. [Measured components](../retained-components.csv) · [Scan and mask QC](../qc.json)

## Run or rebuild the viewer

The repository includes the data needed for the interactive views. From the repository root, run `python -m http.server 8000 --bind 127.0.0.1` and open `http://127.0.0.1:8000/walkthrough/acquired/viewer/`.

To regenerate the viewer data, first obtain the two versioned inputs using the commands in the [acquired scan guide](../README.md#reproduce-the-figures-and-measurements). Then run the following from the repository root.

```sh
python -m pip install -r requirements-example.txt
python walkthrough/acquired/viewer/build_data.py \
  --t2 run/pvs-sub001/t2.nii.gz --pvs run/pvs-sub001/pvs.nii.gz
```

Chai and colleagues released the acquired T2 and manually refined PVS annotations under CC0. The 3D meshes, T2 sections and overlay coordinates were generated from their release and this repository’s white-matter mask. [Source data and credit](https://doi.org/10.18112/openneuro.ds005595.v1.0.0) · [Asset generator](build_data.py)
