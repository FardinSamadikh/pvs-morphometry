"""Build the interactive viewer's geometry and anatomical images from the public scan."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

import nibabel as nib
import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from skimage.measure import block_reduce, marching_cubes
from skimage.morphology import skeletonize

HERE = Path(__file__).resolve().parent
ACQUIRED = HERE.parent
sys.path.insert(0, str(ACQUIRED.parents[1]))
from pvs_morphometry import load_masks, measure

# Plane index, horizontal voxel axis (increasing rightward), vertical axis
# (increasing upward). The released, slightly oblique native grid is RAS+.
PLANES = {"axial": (2, 0, 1), "coronal": (1, 0, 2), "sagittal": (0, 1, 2)}


def rounded(array, precision=4):
    return np.around(array, decimals=precision).tolist()


def boundary(binary, linear, shift):
    """Closed half-level triangle surface, with outward right-hand winding."""
    vertices, faces, _, _ = marching_cubes(binary, level=0.5, allow_degenerate=False)
    xyz = vertices @ linear.T + shift
    corners = (xyz - xyz.mean(axis=0))[faces]
    oriented_volume = np.einsum("ij,ij->i", corners[:, 0], np.cross(corners[:, 1], corners[:, 2]))
    if oriented_volume.sum() < 0:
        faces = faces[:, ::-1]
    return vertices, rounded(xyz), faces.tolist()


def envelope(wm, affine):
    """Display-only smoothed WM boundary. All morphometry uses the native binary WM."""
    step = 12
    fractions = block_reduce(wm, block_size=(step,) * 3, func=np.mean)
    smoothed = ndi.gaussian_filter(fractions, sigma=0.65)
    # Generate an outer context shell from coarse WM occupancy.
    shell = ndi.binary_fill_holes(smoothed >= 0.20)
    shell = ndi.gaussian_filter(np.pad(shell.astype(np.float32), 1), sigma=0.7)
    origin = np.full(3, (step - 1) / 2 - step)
    _, vertices, faces = boundary(shell, affine[:3, :3] * step,
                                  nib.affines.apply_affine(affine, origin))
    return dict(vertices=vertices, faces=faces)


def tree_edges(points):
    """Center-to-center edges between 26-adjacent Lee skeleton samples."""
    position = {tuple(point): i for i, point in enumerate(points)}
    offsets = np.array(list(np.ndindex(3, 3, 3))) - 1
    edges = []
    for i, point in enumerate(points):
        for neighbor in point + offsets:
            j = position.get(tuple(neighbor), -1)
            if j > i:
                edges.append([i, j])
    return edges


def surface_vertex_width(vertices, widths):
    # Normalized trilinear interpolation preserves the adjacent foreground
    # center's measurement at an edge midpoint. At ambiguous marching-cubes
    # vertices, only adjacent foreground centers contribute to the display color.
    occupancy = ndi.map_coordinates((widths > 0).astype(float), vertices.T, order=1)
    if np.any(occupancy <= 0):
        raise ValueError("Surface vertex has no adjacent labeled sample")
    return ndi.map_coordinates(widths, vertices.T, order=1) / occupancy


def mesh_for_component(label_id, box, labels, hemispheres, spacing, affine, metric):
    local = np.pad(labels[box] == label_id, 1)
    origin = np.array([section.start - 1 for section in box])
    foreground = np.argwhere(local)
    voxels = foreground + origin
    centroid = voxels.mean(axis=0)
    center = nib.affines.apply_affine(affine, centroid)
    linear = affine[:3, :3]
    raw_vertices, vertices, faces = boundary(local.astype(np.float32), linear,
                                              linear @ (origin - centroid))
    widths = 2 * ndi.distance_transform_edt(local, sampling=spacing)
    surface_widths = surface_vertex_width(raw_vertices, widths)
    skeleton_points = np.argwhere(skeletonize(local, method="lee"))
    skeleton = (skeleton_points + origin - centroid) @ linear.T
    skeleton_widths = widths[tuple(skeleton_points.T)]
    if len(skeleton_points) != metric["skeleton_voxels"]:
        raise ValueError("Skeleton count differs from the repository measurement")
    if not np.isclose(widths.max(), metric["maximum_diameter_mm"]):
        raise ValueError("Maximum width differs from the repository measurement")
    if len(skeleton_widths) and not np.isclose(skeleton_widths.mean(), metric["mean_diameter_mm"]):
        raise ValueError("Skeleton-mean width differs from the repository measurement")

    sides = hemispheres[tuple(voxels.T)]
    hemisphere = "Left" if np.count_nonzero(sides == 1) > len(sides) / 2 else "Right"
    # Among exact maxima on the physical grid, choose the center nearest the
    # centroid. All three acquired MRI planes intersect this marked peak.
    widest = np.argwhere(widths == widths.max())
    anchor = widest[np.argmin(np.square((widest + origin - centroid) * spacing).sum(axis=1))] + origin
    return dict(id=label_id, hemisphere=hemisphere, voxelCount=len(voxels),
                volumeMm3=metric["volume_mm3"], maxWidthMm=metric["maximum_diameter_mm"],
                meanWidthMm=metric["mean_diameter_mm"], skeletonCount=len(skeleton_points),
                centroidRasMm=rounded(center), centroidVoxel=rounded(centroid),
                anchorVoxel=anchor.tolist(), peak=rounded(linear @ (anchor - centroid)),
                peakVoxels=(widest + origin).tolist(), peakWidthMm=float(widths.max()),
                voxels=voxels.tolist(), voxelWidths=rounded(widths[tuple(foreground.T)]),
                vertices=vertices, faces=faces,
                widths=rounded(surface_widths), skeleton=rounded(skeleton),
                skeletonWidths=rounded(skeleton_widths), edges=tree_edges(skeleton_points))


def make_sprites(scan, wm, components, output):
    """Three independent native-plane sprites with precise mask-pixel coordinates."""
    wm_box = ndi.find_objects(wm.astype(np.uint8))[0]
    low = np.maximum(0, np.array([v.start for v in wm_box]) - 14)
    high = np.minimum(scan.shape, np.array([v.stop for v in wm_box]) + 14)
    black, white = np.percentile(scan[wm], [1, 99.9]) * [0.55, 1.45]
    if not white > black:
        raise ValueError("Invalid display window")
    columns = 6
    rows = (len(components) + columns - 1) // columns
    for plane, (axis, h, v) in PLANES.items():
        width, height = int(high[h] - low[h]), int(high[v] - low[v])
        atlas = np.zeros((height * rows, width * columns), dtype=np.uint8)
        for index, item in enumerate(components):
            xyz = np.asarray(item["voxels"])
            anchor = np.array(item["anchorVoxel"])
            s = int(anchor[axis])
            # For these (h,v) choices the surviving axes are already in (h,v)
            # order. Flip the vertical axis so superior/anterior is at the top.
            native = np.take(scan, s, axis=axis)[low[h]:high[h], low[v]:high[v]]
            oriented = native[:, ::-1].T
            grayscale = np.rint(np.clip((oriented - black) / (white - black), 0, 1) * 255).astype(np.uint8)
            left, top = (index % columns) * width, (index // columns) * height
            atlas[top:top + height, left:left + width] = grayscale

            projected = np.column_stack((xyz[:, h] - low[h], high[v] - 1 - xyz[:, v]))
            mask_pixels = projected[xyz[:, axis] == s]
            anchor_pixel = np.array([anchor[h] - low[h], high[v] - 1 - anchor[v]]) + 0.5
            side = int(max(35, max(np.ptp(projected, axis=0)) + 15))
            upper_left = np.clip(np.rint(projected.mean(axis=0) - side / 2).astype(int),
                                 0, [width - side, height - side])
            if not np.all((mask_pixels >= upper_left) & (mask_pixels < upper_left + side)):
                raise ValueError("Anatomical zoom misses selected voxels")
            item.setdefault("views", {})[plane] = dict(tile=[left, top, width, height], slice=s,
                    point=anchor_pixel.tolist(), pixels=mask_pixels.tolist(),
                    zoom=[*upper_left.tolist(), side, side])
        Image.fromarray(atlas).save(output / (plane + ".png"), optimize=True)
    return {"nativeLow": low.tolist(), "nativeHighExclusive": high.tolist(),
            "t2DisplayWindow": [float(black), float(white)]}


def build(args):
    args.output.mkdir(parents=True, exist_ok=True)
    qc = json.loads(args.qc.read_text())
    for source, key in ((args.t2, "t2_sha256"), (args.pvs, "annotation_sha256"),
                        (args.wm, "wm_hemispheres_sha256")):
        if hashlib.sha256(source.read_bytes()).hexdigest() != qc[key]:
            raise ValueError(f"Input does not match the original acquired example: {source.name}")
    arrays, spacing = load_masks([args.pvs, args.wm, args.t2])
    annotation, hemispheres, scan = arrays
    affine = nib.load(args.pvs).affine
    if nib.aff2axcodes(affine) != ("R", "A", "S"):
        raise ValueError("The viewer requires the original native RAS-oriented grid")
    wm = hemispheres > 0
    metrics = measure(annotation, wm, spacing)
    retained = metrics["retained_components"]
    with args.measurements.open() as file:
        original_rows = {int(r["component"]): r for r in csv.DictReader(file) if r["region"] == "Bilateral"}
    if set(original_rows) != {r["component"] for r in retained}:
        raise ValueError("Retained components differ from the bilateral measurements table")

    labels, count = ndi.label((annotation != 0) & wm, np.ones((3, 3, 3), dtype=bool))
    sizes = np.bincount(labels.ravel())
    boxes = ndi.find_objects(labels)
    records = []
    for rank, metric in enumerate(sorted(retained, key=lambda r: (-r["volume_mm3"], r["component"])), 1):
        i = metric["component"]
        record = mesh_for_component(i, boxes[i - 1], labels, hemispheres, spacing, affine, metric)
        record["rank"] = rank
        records.append(record)
    extent = make_sprites(scan, wm, records, args.output)
    locator = []
    for i, box in enumerate(boxes, 1):
        coords = np.argwhere(labels[box] == i) + [section.start for section in box]
        center = nib.affines.apply_affine(affine, coords.mean(axis=0))
        locator.append(dict(id=i, n=int(sizes[i]), center=rounded(center),
                            retained=i in original_rows, voxels=coords.tolist()))
    payload = dict(dataset=qc["dataset"], scan=qc["scan"], voxelSpacing=spacing.tolist(),
                   affine=affine.tolist(), atlas=extent,
                   groups=dict(eligible=metrics["eligible_components"], retained=len(records),
                               cutoffMm3=metrics["volume_p90_mm3"], totalComponents=count,
                               meanMaxWidthMm=metrics["mean_maximum_diameter_mm"],
                               meanWidthMm=metrics["mean_diameter_mm"]),
                   locator=locator, whiteMatter=envelope(wm, affine), components=records)
    (args.output / "components.json").write_text(json.dumps(payload, separators=(",", ":"),
                                                            allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--t2", required=True, type=Path, help="OpenNeuro sub-001 native T2-weighted MRI")
    parser.add_argument("--pvs", required=True, type=Path, help="Released matching PVS mask")
    parser.add_argument("--wm", type=Path, default=ACQUIRED / "wm-hemispheres.nii.gz")
    parser.add_argument("--qc", type=Path, default=ACQUIRED / "qc.json")
    parser.add_argument("--measurements", type=Path, default=ACQUIRED / "retained-components.csv")
    parser.add_argument("--output", type=Path, default=HERE / "data")
    build(parser.parse_args())
