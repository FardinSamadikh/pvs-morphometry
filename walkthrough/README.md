# Measuring perivascular spaces, voxel by voxel

How can a perivascular space (PVS) extend beyond a region of interest and still count toward its measured diameter? Follow the long crossing rod and the shorter thick rod through one synthetic 3-D segmentation. Both have 45 voxels. They tie at the regional volume cutoff, have different diameters, and contribute different numbers of voxels to the regional PVS fraction.

All five figures come from the same programmatic phantom. Its voxel spacings along x, y and z are **0.50 × 0.75 × 1.00 mm**, so each voxel occupies **0.375 mm³**. The rods illustrate measurement conventions. They supply no participant data or anatomical estimates.

The acquired-data walkthrough applies these same measurements to a public T2-weighted MRI with manually refined PVS annotations. [View the MRI, masks and quantitative results](acquired/README.md)

## 1. Intersect the masks and define the region

To see a segmented perivascular space on MRI, select a component in the interactive viewer on my portfolio. The viewer places that component on matched T1 and heavily T2-weighted images. The phantom below makes its own component boundaries and distances explicit. [Open the PVS study viewer](https://fardinsamadikh.github.io/#pvs-study)

Start with a binary PVS segmentation and a binary white-matter (WM) mask on the same grid. Keep PVS voxels that fall in white matter. The two-voxel mark at the upper left of the input disappears at this step. The optional region of interest (ROI) defines which white matter belongs to the regional analysis. Here the ROI extends to the dashed line at x = 18 mm.

![Three matched projections show the input PVS mask, the mask intersected with white matter, and whole-component assignments to the shaded region left of x = 18 mm.](01-masks-and-region.png)

The last panel previews assignment. A candidate with at least two voxels qualifies when **more than half** of its white-matter voxels lie within the ROI. The green crossing rod has 28 of its 45 voxels inside and qualifies. The orange rod just above it has 4 of 8 inside and fails the strict-majority rule. The algorithm determines those overlaps on complete, three-dimensional components.

## 2. Label each connected component in three dimensions

Within the masked PVS segmentation, a voxel connects to any of its 26 immediate neighbors across faces, edges or corners. Three diagonally placed voxels at the lower left therefore form **one component**, label 1. In the enlarged view, each successive point moves one index along x, y and z. Face-only connectivity would split this example into three pieces.

![Fourteen component IDs on the left. Three consecutive slices on the right show the corner-touching voxels that share label 1.](02-three-dimensional-labels.png)

Labels 9 and 10 identify the crossing and thick rods. Label 11 is an isolated voxel and falls below the default two-voxel minimum. Labels 13 and 14 lie outside the ROI but within white matter. The component table records full size, overlap, eligibility and retention for all 14 labels. [Download component table (CSV)](component-ledger.csv)

## 3. Set the volume threshold for this region

For each eligible component $i$, let $n_i$ be its **whole** white-matter voxel count and $s_x,s_y,s_z$ the spacings in millimeters. Volume is $V_i=n_i s_x s_y s_z$ in mm³. Within a single scan and region, compute the linearly interpolated 90th percentile of those volumes and keep all components with $V_i \geq P_{90}$. The implementation compares voxel counts before multiplying by the fixed voxel volume to preserve exact ties.

![Ranked volumes show that two rods tie at the binary ROI's 16.875 mm³ P90. In whole white matter a different pair exceeds the interpolated 22.275 mm³ P90.](03-regional-selection.png)

The ROI contains 10 eligible components. Its two 45-voxel rods tie at **16.875 mm³**, so both pass. Whole white matter contains 13 eligible components. Its P90 falls between 45 and 63 voxels at **59.4 voxels** or **22.275 mm³**. The 63- and 81-voxel outer components now pass. The percentile, strict majority, and minimum of ten eligible components are analysis choices in this implementation.

## 4. Calculate diameter from the distance map and skeleton

For each retained component, crop its full labeled mask and pad it with one background voxel on every side. For a foreground voxel index $p$, its Euclidean distance $r(p)$ to the nearest background **voxel center** $b$ is

$$
r(p) = \min_{b\ \mathrm{in\ background}}
\sqrt{[s_x(p_x-b_x)]^2 + [s_y(p_y-b_y)]^2 + [s_z(p_z-b_z)]^2}.
$$

This gives a discrete inscribed-ball radius in millimeters under the voxel-center convention. The maximum diameter is $2\max_p r(p)$ over **all** component voxels. Subvoxel placement of an anatomical wall is unresolved. To estimate the component mean, obtain the 3-D Lee skeleton $S$ from the padded binary mask and average $2r(p)$ over the skeleton voxels. Each sampled voxel receives equal weight. The distance calculation uses physical spacing, while skeletonization operates on the voxel grid.

![The thick rod's central y–z cross-section has a maximum nearest-background distance of 1.5 mm. Five skeleton voxels carry diameters of 1, 2, 3, 2 and 1 mm.](04-distance-and-skeleton.png)

The central distance of 1.5 mm gives the thick rod a **3.0 mm maximum diameter**. The five sampled diameters average **1.8 mm**. In the crossing rod, most skeleton voxels are 0.75 mm from their nearest background center and the two end voxels are 0.50 mm away.

| Retained component | Whole volume | Voxels in ROI | Skeleton voxels | Maximum diameter | Mean skeleton diameter |
| --- | ---: | ---: | ---: | ---: | ---: |
| Crossing rod (9) | 16.875 mm³ | 28 of 45 | 45 | 1.500 mm | 1.478 mm |
| Thick rod (10) | 16.875 mm³ | 45 of 45 | 5 | 3.000 mm | 1.800 mm |

## 5. Check regional fractions and diameter outputs

The ROI contains 10,948 white-matter voxels, or 4,105.5 mm³. All segmented PVS contribute **186** in-region voxels. The two retained components contribute **73**, from 28 + 45. The 17 voxels of the crossing rod outside the region contribute to its full volume and diameter. Those 17 voxels lie outside the regional fraction numerator.

![The retained rod crossing the boundary is green inside and orange outside. The bar chart divides all 186 and retained 73 in-region voxels by the 10,948-voxel white-matter denominator.](05-regional-fractions.png)

| JSON field | Binary ROI result | Calculation |
| --- | ---: | --- |
| `all_pvs_fraction_percent` | 1.699% | 100 × 186 / 10,948 |
| `retained_fraction_percent` | 0.667% | 100 × 73 / 10,948 |
| `mean_maximum_diameter_mm` | 2.250 mm | Average the two component maxima |
| `mean_diameter_mm` | 1.639 mm | Give each component’s skeleton mean equal weight |
| `empty_skeletons` | 0 | Both retained components have a nonempty skeleton |

Two alternate regions illustrate the QC statuses. A narrow strip containing one eligible component returns `fewer_than_10_eligible_components`. Its raw PVS fraction is 1.919% and its P90 and diameter fields are `null`. A region containing zero white-matter voxels returns `empty_region` and undefined fractions. For any retained component with an empty skeleton, its maximum remains measurable and its mean is omitted from the regional average. [Full precision outputs for all four regions (JSON)](measurements.json)

## Reproduce the figures and outputs

Run the following from the repository root. The script calls `measure()` for every region, reconstructs intermediate maps for display, and checks the displayed skeleton distances and fractions against the returned measurements. Its default output directory is `walkthrough/`. Use `--output-dir` to write a second copy for comparison. [Figure generator](generate.py) · [Measurement implementation](../pvs_morphometry.py)

```sh
python -m pip install -r requirements-example.txt
python -m walkthrough.generate
python -m unittest -v
```

## Method sources

- Sepehrband and colleagues describe enhancing PVS visibility and quantification on MRI in 2019. Their study supplies the MRI context for the already-segmented input used here. This repository defines the regional volume-P90 analysis illustrated above. [Original PVS imaging study](https://doi.org/10.1038/s41598-019-48910-x)
- Maurer, Qi and Raghavan describe an exact Euclidean distance transform for digital images, including anisotropic sampling. SciPy documents the voxel-center, nearest-background transform and the per-axis sampling parameter used in this implementation. [Original EDT paper](https://ieeexplore.ieee.org/abstract/document/1177156) · [SciPy implementation documentation](https://docs.scipy.org/doc/scipy/reference/generated/scipy.ndimage.distance_transform_edt.html)
- Lee, Kashyap and Chu describe topology-preserving thinning for 3-D binary objects. The figure uses scikit-image’s Lee skeletonization and samples the separate spacing-aware distance map at the resulting skeleton voxels. [Original 3-D thinning paper](https://doi.org/10.1006/cgip.1994.1042) · [scikit-image implementation documentation](https://scikit-image.org/docs/stable/api/skimage.morphology.html#skimage.morphology.skeletonize)
