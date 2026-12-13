"""Reproduce morphometry on the first T2 scan and published PVS mask in ds005595."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

import nibabel as nib
from nibabel.processing import resample_from_to
import numpy as np
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from pvs_morphometry import load_masks, measure
from figures import draw_anatomy, draw_custom_qc, draw_diameter, draw_selection


T2_SHA = "65695d607b32cd1b37e692428fe1dcda58fe8321e360b22cec2d1eb33e0c806c"
PVS_SHA = "92916143451c22b2eed55f92e3b0adf6fc266274970f7ac5b890b2620f8c049d"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_table(path, rows, fields=None):
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=fields or list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def generate_wm(seg_path, reference, destination):
    segment = nib.load(seg_path)
    # SynthSeg predicts its label image on a 1 mm grid. Preserve discrete
    # hemisphere labels when transferring them to the acquired 0.8 mm voxels.
    aligned = resample_from_to(segment, (reference.shape, reference.affine), order=0)
    labels = np.asarray(aligned.dataobj)
    wm = np.zeros(reference.shape, dtype=np.uint8)
    wm[labels == 2] = 1
    wm[labels == 41] = 2
    image = nib.Nifti1Image(wm, reference.affine)
    image.header.set_xyzt_units("mm")
    nib.save(image, destination)


def read_inputs(args):
    if not args.new_scan and (digest(args.t2) != T2_SHA or digest(args.pvs) != PVS_SHA):
        raise ValueError(
            "Expected the two original OpenNeuro ds005595 v1.0.0 sub-001 files."
        )
    reference = nib.load(args.pvs)
    wm_path = args.wm
    if args.synthseg:
        wm_path = args.output / "wm-hemispheres.nii.gz"
        generate_wm(args.synthseg, reference, wm_path)
    # This loader checks spatial units, grid agreement and orthogonality.
    arrays, spacing = load_masks([args.pvs, wm_path, args.t2])
    annotation, hemispheres, scan = arrays
    if not np.isin(annotation, (0, 1)).all() or set(np.unique(hemispheres)) != {0, 1, 2}:
        raise ValueError(
            "Expected a binary PVS mask and white-matter labels 0, 1 and 2."
        )
    if not args.new_scan and nib.aff2axcodes(reference.affine) != ("R", "A", "S"):
        raise ValueError(
            "The example display requires the original right–anterior–superior orientation."
        )
    return scan, annotation.astype(bool), hemispheres, spacing, wm_path


def analyze(args):
    args.output.mkdir(parents=True, exist_ok=True)
    scan, pvs, hemispheres, spacing, wm_path = read_inputs(args)
    wm = hemispheres > 0
    regions = {"Bilateral": wm, "Left": hemispheres == 1, "Right": hemispheres == 2}
    summary, retained_rows = [], []
    for name, region in regions.items():
        report = measure(pvs, wm, spacing, region)
        if not args.new_scan and report["status"] != "ok":
            raise ValueError(f"{name}: {report['status']}")
        summary.append(
            {
                "region": name,
                "region_voxels": int(region.sum()),
                "raw_pvs_voxels_in_region": int((pvs & region).sum()),
                **{
                    k: v
                    for k, v in report.items()
                    if k not in {"retained_components", "voxel_spacing_mm", "status"}
                },
            }
        )
        if args.new_scan:
            summary[-1]["status"] = report["status"]
        retained_rows.extend(
            {"region": name, **r} for r in report["retained_components"]
        )
    write_table(args.output / "regional-measurements.csv", summary)
    retained_fields = ["region", "component", "volume_mm3", "in_region_voxels",
                       "skeleton_voxels", "maximum_diameter_mm", "mean_diameter_mm"]
    write_table(args.output / "retained-components.csv", retained_rows, retained_fields)
    if args.new_scan:
        # Custom scans may have any native orientation, field of view or component count.
        reference = nib.load(args.t2)
        draw_custom_qc(scan, pvs, hemispheres, reference.affine, args.output)
        info = {"shape": list(scan.shape), "voxel_spacing_mm": spacing.tolist(),
                "affine_ras_mm": reference.affine.tolist(), "wm_hemispheres_sha256": digest(wm_path),
                "pvs_voxels": int(pvs.sum()), "pvs_voxels_inside_wm": int((pvs & wm).sum()),
                "region_status": {row["region"]: row["status"] for row in summary}}
        (args.output / "qc.json").write_text(json.dumps(info, indent=2, allow_nan=False) + "\n")
        return

    labels, n = ndi.label(pvs & wm, structure=np.ones((3, 3, 3), dtype=bool))
    sizes = np.bincount(labels.ravel(), minlength=n + 1)
    left = np.bincount(labels[hemispheres == 1], minlength=n + 1)
    right = sizes - left
    retained = {r["component"]: r for r in retained_rows if r["region"] == "Bilateral"}
    ledger = [
        dict(
            component=i,
            voxels=int(sizes[i]),
            volume_mm3=float(sizes[i] * np.prod(spacing)),
            left_voxels=int(left[i]),
            right_voxels=int(right[i]),
            eligible=int(sizes[i] >= 2),
            retained=int(i in retained),
        )
        for i in range(1, n + 1)
    ]
    write_table(args.output / "component-ledger.csv", ledger)
    eligible = sizes[1:][sizes[1:] >= 2]
    cutoff = np.quantile(eligible, 0.9, method="linear")
    assert set(retained) == set(np.flatnonzero(sizes[1:] >= cutoff) + 1)
    largest = max(retained, key=lambda i: (sizes[i], -i))
    z = int(np.argmax(np.count_nonzero(pvs & wm, axis=(0, 1))))
    draw_anatomy(scan, pvs, hemispheres, labels, retained, z, args.output)
    draw_selection(ledger, summary, args.output)
    draw_diameter(scan, labels, largest, spacing, retained[largest], args.output)
    qc = dict(
        dataset="10.18112/openneuro.ds005595.v1.0.0",
        scan="sub-001",
        t2_sha256=T2_SHA,
        annotation_sha256=PVS_SHA,
        wm_hemispheres_sha256=digest(wm_path),
        shape=list(scan.shape),
        spacing_mm=spacing.tolist(),
        native_affine_ras_mm=nib.load(args.pvs).affine.tolist(),
        annotated_voxels=int(pvs.sum()),
        annotated_inside_wm=int((pvs & wm).sum()),
        annotated_outside_wm=int((pvs & ~wm).sum()),
        components_before_wm=int(ndi.label(pvs, np.ones((3, 3, 3), bool))[1]),
        components_after_wm=n,
        singleton_components=int(np.count_nonzero(sizes[1:] == 1)),
        bilateral_retained=len(retained),
        eligible_components_touching_both_hemispheres=int(
            ((left[1:] > 0) & (right[1:] > 0) & (sizes[1:] >= 2)).sum()
        ),
        axial_display_k=z,
        illustrated_component=largest,
    )
    (args.output / "qc.json").write_text(
        json.dumps(qc, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--t2", type=Path, required=True)
    p.add_argument("--pvs", type=Path, required=True)
    inputs = p.add_mutually_exclusive_group(required=True)
    inputs.add_argument(
        "--wm", type=Path, help="Distributed native hemisphere mask (1 left, 2 right)"
    )
    inputs.add_argument(
        "--synthseg", type=Path, help="Full SynthSeg segmentation from the source T2"
    )
    p.add_argument("--new-scan", action="store_true", help="Measure an individual scan and draw its native MRI QC.")
    p.add_argument("--output", type=Path, required=True)
    analyze(p.parse_args())
