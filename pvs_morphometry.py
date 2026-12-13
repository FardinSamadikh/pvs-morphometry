"""Measure the largest perivascular-space components in one scan and region."""
import argparse
import json
from pathlib import Path

import nibabel as nib
import numpy as np
from scipy import ndimage
from skimage.morphology import skeletonize


def binary_mask(data, name):
    data = np.asarray(data)
    if data.ndim != 3 or not all(data.shape):
        raise ValueError(f"{name} must be a nonempty 3-D array")
    if not np.all((data == 0) | (data == 1)):
        raise ValueError(f"{name} must contain only 0 and 1")
    return data.astype(bool, copy=False)


def measure(pvs_mask, white_matter_mask, spacing_mm, region_mask=None, *, include_singletons=False):
    """Calculate component-volume P90 in whole white matter or a binary region."""
    pvs = binary_mask(pvs_mask, "PVS mask")
    wm = binary_mask(white_matter_mask, "White-matter mask")
    region = wm if region_mask is None else binary_mask(region_mask, "Region mask")
    if pvs.shape != wm.shape or region.shape != wm.shape:
        raise ValueError("All masks must have the same shape")
    spacing = np.asarray(spacing_mm, dtype=float)
    if spacing.shape != (3,) or not np.isfinite(spacing).all() or np.any(spacing <= 0):
        raise ValueError("Provide three finite, positive voxel spacings in millimeters")

    region = region & wm
    voxel_volume = float(np.prod(spacing))
    labels, n = ndimage.label(pvs & wm, structure=np.ones((3, 3, 3), dtype=bool))
    counts = np.bincount(labels.ravel(), minlength=n + 1)[1:]
    overlaps = np.bincount(labels[region], minlength=n + 1)[1:]
    minimum_size = 1 if include_singletons else 2
    eligible = np.flatnonzero((counts >= minimum_size) & (2 * overlaps > counts))
    region_voxels = int(region.sum())
    report = {
        "status": "ok", "voxel_spacing_mm": spacing.tolist(),
        "region_volume_mm3": region_voxels * voxel_volume,
        "all_pvs_fraction_percent": 100 * int(overlaps.sum()) / region_voxels if region_voxels else None,
        "minimum_component_voxels": minimum_size, "eligible_components": int(eligible.size),
        "volume_p90_mm3": None, "retained_count": None, "retained_fraction_percent": None,
        "mean_maximum_diameter_mm": None, "mean_diameter_mm": None,
        "empty_skeletons": None, "retained_components": [],
    }
    if not region_voxels or eligible.size < 10:
        report["status"] = "empty_region" if not region_voxels else "fewer_than_10_eligible_components"
        return report

    # A single grid has a constant voxel volume. Compare counts before conversion
    # to physical units to preserve exact ties at the volume cutoff.
    cutoff = float(np.quantile(counts[eligible], 0.9, method="linear"))
    retained = eligible[counts[eligible] >= cutoff]
    report["volume_p90_mm3"] = cutoff * voxel_volume
    report["retained_count"] = int(retained.size)
    report["retained_fraction_percent"] = 100 * int(overlaps[retained].sum()) / region_voxels
    boxes = ndimage.find_objects(labels)
    records = report["retained_components"]
    for index in retained:
        label_id = int(index + 1)
        component = np.pad(labels[boxes[index]] == label_id, 1)
        distance = ndimage.distance_transform_edt(component, sampling=spacing)
        skeleton = skeletonize(component, method="lee").astype(bool)
        widths = 2 * distance[skeleton]
        records.append({
            "component": label_id, "volume_mm3": int(counts[index]) * voxel_volume,
            "in_region_voxels": int(overlaps[index]), "skeleton_voxels": int(widths.size),
            "maximum_diameter_mm": float(2 * distance.max()),
            "mean_diameter_mm": float(widths.mean()) if widths.size else None,
        })
    means = [r["mean_diameter_mm"] for r in records if r["mean_diameter_mm"] is not None]
    report["mean_maximum_diameter_mm"] = float(np.mean([r["maximum_diameter_mm"] for r in records]))
    report["mean_diameter_mm"] = float(np.mean(means)) if means else None
    report["empty_skeletons"] = len(records) - len(means)
    return report


def load_masks(paths):
    """Read binary NIfTI images with matching, orthogonal affines in millimeters."""
    images = [nib.load(str(path)) for path in paths]
    first = images[0]
    for im in images:
        if im.header.get_xyzt_units()[0] != "mm":
            raise ValueError("Each NIfTI header must declare spatial units in millimeters")
        if im.shape != first.shape or not np.allclose(im.affine, first.affine, rtol=0, atol=1e-5):
            raise ValueError("All NIfTI masks must be on the same grid and affine")
    linear = first.affine[:3, :3]
    spacing = np.linalg.norm(linear, axis=0)
    if not np.isfinite(spacing).all() or np.any(spacing == 0):
        raise ValueError("Invalid NIfTI voxel spacing")
    axes = linear / spacing
    if not np.allclose(axes.T @ axes, np.eye(3), rtol=0, atol=1e-5):
        raise ValueError("A sheared voxel grid cannot be measured by a spacing-only distance transform")
    return [np.asarray(im.dataobj) for im in images], spacing


def synthetic_scan():
    """Generate ten separated, one-voxel-wide digital rods of increasing lengths."""
    pvs = np.zeros((13, 32, 5), dtype=bool)
    for i in range(10):
        pvs[1:i + 3, 1 + 3 * i, 2] = True
    return pvs, np.ones_like(pvs), (1., 1., 1.)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--pvs", type=Path, help="Binary PVS NIfTI")
    source.add_argument("--demo", action="store_true", help="Measure an in-memory synthetic scan")
    parser.add_argument("--wm", type=Path, help="White-matter mask on the same grid as --pvs")
    parser.add_argument("--region", type=Path, help="Optional binary regional mask on that grid")
    parser.add_argument("--include-singletons", action="store_true", help="Include one-voxel components")
    args = parser.parse_args()
    if args.demo:
        if args.wm or args.region:
            parser.error("--wm and --region only apply to --pvs")
        pvs, wm, spacing = synthetic_scan()
        region = None
    else:
        if not args.wm:
            parser.error("--pvs requires --wm")
        try:
            masks, spacing = load_masks([args.pvs, args.wm] + ([args.region] if args.region else []))
        except (ValueError, OSError, nib.filebasedimages.ImageFileError) as exc:
            parser.error(str(exc))
        pvs, wm = masks[:2]
        region = masks[2] if args.region else None
    try:
        result = measure(pvs, wm, spacing, region, include_singletons=args.include_singletons)
    except ValueError as exc:
        parser.error(str(exc))
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
