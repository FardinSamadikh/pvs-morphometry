"""Render the open HCP-Aging PVS example in anatomical coordinates."""

import argparse
import csv
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import nibabel as nib
import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage
from scipy.spatial.distance import pdist
from skimage.measure import marching_cubes

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from analyze import PVS_SHA, T2_SHA, digest

DARK = np.array([17, 30, 40])
SHELL = np.array([73, 99, 113])
CYAN = np.array([94, 204, 204])
GOLD = np.array([255, 190, 91])
CREDIT = "Acquired MRI and annotations: Chai et al. · HCP-Aging · OpenNeuro ds005595 v1.0.0 · CC0"
FACES = [
    ((-1, 0, 0), [(0, 0, 0), (0, 0, 1), (0, 1, 1), (0, 1, 0)]),
    ((1, 0, 0), [(1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 0, 1)]),
    ((0, -1, 0), [(0, 0, 0), (1, 0, 0), (1, 0, 1), (0, 0, 1)]),
    ((0, 1, 0), [(0, 1, 0), (0, 1, 1), (1, 1, 1), (1, 1, 0)]),
    ((0, 0, -1), [(0, 0, 0), (0, 1, 0), (1, 1, 0), (1, 0, 0)]),
    ((0, 0, 1), [(0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]),
]


def normalized(values):
    return values / np.maximum(np.linalg.norm(values, axis=-1, keepdims=True), 1e-9)


def camera(azimuth, elevation):
    az, el = np.deg2rad([azimuth, elevation])
    toward = np.array([np.cos(el) * np.sin(az), np.cos(el) * np.cos(az), np.sin(el)])
    right = normalized(np.cross([0.0, 0.0, 1.0], toward))
    up = np.cross(toward, right)
    return np.column_stack([right, up, toward])


def shell_mesh(wm, affine):
    # A coarse, mildly smoothed surface supplies context around the unaltered PVS voxels.
    stride = 3
    reduced = ndimage.gaussian_filter(wm[::stride, ::stride, ::stride].astype(float), 0.9)
    vertices, triangles, normals, _ = marching_cubes(reduced, 0.5)
    world = nib.affines.apply_affine(affine, vertices * stride)
    normal_matrix = np.linalg.inv(affine[:3, :3])
    normals = normalized(normals @ normal_matrix)
    return world[triangles], normalized(normals[triangles].mean(axis=1))


def voxel_mesh(mask, affine, values):
    """Return exposed voxel faces in physical coordinates and their display values."""
    coords = np.argwhere(mask)
    padded = np.pad(mask, 1)
    polygons, directions, colors = [], [], []
    for delta, corners in FACES:
        exposed = ~padded[tuple((coords + 1 + delta).T)]
        kept = coords[exposed]
        if not len(kept):
            continue
        vertices = kept[:, None, :] + np.asarray(corners)[None, :, :] - 0.5
        polygons.append(nib.affines.apply_affine(affine, vertices))
        normal = normalized(np.asarray(delta) @ np.linalg.inv(affine[:3, :3]))
        directions.append(np.tile(normal, (len(kept), 1)))
        colors.append(values[tuple(kept.T)])
    return np.concatenate(polygons), np.concatenate(directions), np.concatenate(colors)


def paint(draw, polygons, normals, rgb, center, basis, px_per_mm, screen, depth_range=None):
    values = (polygons - center) @ basis
    depth = values[..., 2].mean(1)
    light = normalized(np.array([-0.3, 0.62, 0.72]))
    lambert = np.maximum(0.0, (normals @ basis) @ light)
    intensity = 0.68 + 0.32 * lambert
    if depth_range:
        near_factor = np.clip(0.5 + depth / depth_range, 0, 1)
        intensity *= 0.72 + 0.28 * near_factor
    colors = np.asarray(np.clip(rgb * intensity[:, None], 0, 255), dtype=np.uint8)
    xy = values[..., :2] * np.array([px_per_mm, -px_per_mm]) + screen
    pixels = np.asarray(np.rint(xy), dtype=np.int32)
    # PIL expects flat Python coordinates for each simple polygon.
    shapes = pixels.reshape(len(pixels), -1).tolist()
    palette = [tuple(c) for c in colors.tolist()]
    for k in np.argsort(depth):
        draw.polygon(shapes[k], fill=palette[k])


def scene(shell, pvs, center, azimuth, elevation, size, span, center_view=False):
    width, height = size
    image = Image.new("RGB", size, tuple(DARK))
    draw = ImageDraw.Draw(image)
    basis = camera(azimuth, elevation)
    scale = width / span
    corner = np.array([width * 0.5, height * 0.50])
    if center_view:
        projected = (shell[0].reshape(-1, 3) - center) @ basis[:, :2]
        midpoint = (projected.min(axis=0) + projected.max(axis=0)) / 2
        corner -= midpoint * np.array([scale, -scale])
    paint(draw, *shell, SHELL, center, basis, scale, corner)
    points, normals, retained = pvs
    colors = np.where(retained[:, None], GOLD, CYAN)
    # Allow the full PVS volume to be seen through the muted anatomical shell.
    paint(draw, points, normals, colors, center, basis, scale, corner, depth_range=165)
    return image


def orientation(ax, azimuth, elevation):
    basis = camera(azimuth, elevation)
    for vector, name in zip(np.eye(3), ["R", "A", "S"]):
        uv = (vector @ basis)[:2]
        # Place a legible orthographic orientation triad in an image corner.
        origin = np.array([0.108, 0.15])
        end = origin + uv * 0.078
        ax.annotate(
            "",
            xy=end,
            xytext=origin,
            xycoords="axes fraction",
            arrowprops={"arrowstyle": "-", "color": "#afc3cb", "lw": 1.3},
        )
        text = origin + uv * 0.113
        ax.text(
            *text,
            name,
            ha="center",
            va="center",
            color="white",
            fontsize=8,
            transform=ax.transAxes,
            weight="bold",
        )


def poster(shell, pvs, center, destination):
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 6.1), facecolor="white")
    fig.subplots_adjust(left=0.03, right=0.97, top=0.78, bottom=0.20, wspace=0.035)
    fig.text(
        0.04, 0.919, "White-matter PVS in three dimensions", size=24, weight="bold", color="#122b35"
    )
    fig.text(
        0.04,
        0.847,
        "Acquired 0.8 mm T2 scan   /   manually refined PVS annotations   /   sub-001",
        size=11,
        color="#3e5862",
    )
    for ax, (az, el, title) in zip(
        axes, [(40, 14, "Right anterior oblique"), (215, 44, "Left posterior oblique, elevated")]
    ):
        image = scene(shell, pvs, center, az, el, (884, 630), 227, center_view=True)
        ax.imshow(image)
        ax.set_axis_off()
        ax.text(
            0.032,
            0.96,
            title,
            transform=ax.transAxes,
            ha="left",
            va="top",
            fontsize=10,
            color="white",
        )
        orientation(ax, az, el)
        ax.plot([0.77, 0.77 + 20 / 227], [0.08, 0.08], lw=2, color="white", transform=ax.transAxes)
        ax.text(
            0.77 + 10 / 227,
            0.105,
            "20 mm",
            fontsize=8,
            color="white",
            ha="center",
            transform=ax.transAxes,
        )
    labels = [
        "Cerebral white-matter surface",
        "Below bilateral selection",
        "Retained at bilateral P90",
    ]
    handles = [Patch(facecolor=c / 255, label=t) for c, t in zip([SHELL, CYAN, GOLD], labels)]
    fig.legend(
        handles=handles,
        loc="lower left",
        bbox_to_anchor=(0.034, 0.105),
        ncol=3,
        frameon=False,
        fontsize=10,
    )
    fig.text(
        0.04,
        0.065,
        "Both views project every annotated component inside the white-matter mask.",
        color="#3e5862",
        size=9.5,
    )
    fig.text(0.04, 0.024, CREDIT, color="#526973", size=8)
    fig.savefig(destination / "white-matter-pvs-3d.png", dpi=145)
    plt.close(fig)


def spin(shell, pvs, center, destination):
    frames = []
    for az in np.arange(0, 360, 12) + 40:
        frame = scene(shell, pvs, center, az, 20, (600, 440), 222)
        frame = frame.resize((420, 308), Image.Resampling.LANCZOS)
        frames.append(frame.quantize(colors=64, dither=Image.Dither.NONE))
    frames[0].save(
        destination / "pvs-turntable.gif",
        save_all=True,
        append_images=frames[1:],
        loop=0,
        duration=140,
        disposal=1,
        optimize=False,
    )


def crop_for(component, pad=2):
    coords = np.argwhere(component)
    low = np.maximum(coords.min(0) - pad, 0)
    high = np.minimum(coords.max(0) + pad + 1, component.shape)
    return low, tuple(slice(a, b) for a, b in zip(low, high))


def component_view(local, affine, widths, center, az, el):
    polys, normals, distances = voxel_mesh(local, affine, widths)
    rgb = np.where(distances[:, None] > 1.8, GOLD, CYAN)
    size = (610, 376)
    image = Image.new("RGB", size, tuple(DARK))
    draw = ImageDraw.Draw(image)
    basis = camera(az, el)
    scale = size[0] / 21
    paint(draw, polys, normals, rgb, center, basis, scale, np.asarray(size) / 2)
    # A center with distance greater than one voxel to background has no exposed face.
    # Explicitly project those interior centers through the displayed surface.
    inside = nib.affines.apply_affine(affine, np.argwhere(local & (widths > 1.8)))
    points = ((inside - center) @ basis[:, :2]) * [scale, -scale] + np.asarray(size) / 2
    for x, y in points:
        draw.ellipse(
            [x - 7, y - 7, x + 7, y + 7], fill=tuple(GOLD), outline=(253, 247, 225), width=2
        )
    return image


def triptych(scan, labels, summary, affine, spacing, output):
    ids = sorted(summary, key=lambda i: (int(summary[i]["in_region_voxels"]), i))[:3]
    counts = [int(summary[i]["in_region_voxels"]) for i in ids]
    tied = len(set(counts)) == 1
    title = "Three shapes at the same volume cutoff" if tied else "Three components near the volume cutoff"
    detail = (f"Each component contains {counts[0]} annotated WM voxels "
              f"({counts[0] * np.prod(spacing):.3f} mm³). " if tied else "")
    detail += "All 3-D views share one camera and scale."
    fig, axes = plt.subplots(2, 3, figsize=(11.3, 6.5), height_ratios=[1, 0.96])
    fig.subplots_adjust(left=0.04, right=0.96, top=0.79, bottom=0.18, hspace=0.21, wspace=0.06)
    fig.text(
        0.04,
        0.931,
        title,
        color="#122b35",
        size=22,
        weight="bold",
    )
    fig.text(
        0.04,
        0.871,
        detail,
        size=10.4,
        color="#3e5862",
    )
    boxes = ndimage.find_objects(labels)
    for column, identifier in enumerate(ids):
        box = boxes[identifier - 1]
        start = np.array([sl.start for sl in box]) - 2
        stop = np.array([sl.stop for sl in box]) + 2
        slices = tuple(slice(i, j) for i, j in zip(start, stop))
        local = labels[slices] == identifier
        local_affine = affine.copy()
        local_affine[:3, 3] = nib.affines.apply_affine(affine, start)
        pts = nib.affines.apply_affine(local_affine, np.argwhere(local))
        width = 2 * ndimage.distance_transform_edt(local, sampling=spacing)
        top = axes[0, column]
        top.imshow(
            component_view(local, local_affine, width, (pts.min(0) + pts.max(0)) / 2, 38, 25)
        )
        top.set_title(
            f"Component {identifier}", fontsize=11, loc="left", weight="bold", color="#203a44"
        )
        top.set_axis_off()
        top.plot([0.73, 0.73 + 4 / 21], [0.10, 0.10], lw=2, color="white", transform=top.transAxes)
        top.text(
            0.73 + 2 / 21,
            0.13,
            "4 mm",
            ha="center",
            fontsize=8,
            color="white",
            transform=top.transAxes,
        )
        # Select the native slice exposing the greatest number of voxels; keep 22.4 mm field of view.
        areas = [local.sum(axis=tuple(i for i in range(3) if i != axis)) for axis in range(3)]
        axis = int(np.argmax([a.max() for a in areas]))
        pos = int(np.argmax(areas[axis]) + start[axis])
        plane = np.take(scan, pos, axis=axis)
        ink = np.take(labels, pos, axis=axis) == identifier
        mid = np.rint(np.argwhere(ink).mean(0)).astype(int)
        field = tuple(slice(v - 14, v + 14) for v in mid)
        im = plane[field].T
        mask = ink[field].T
        bottom = axes[1, column]
        bottom.imshow(
            im,
            origin="lower",
            cmap="gray",
            interpolation="nearest",
            vmin=np.percentile(im, 1),
            vmax=np.percentile(im, 99),
        )
        bottom.contour(mask.astype(float), levels=[0.5], colors=["#59d9d2"], linewidths=1.0)
        bottom.set_xticks([])
        bottom.set_yticks([])
        for spine in bottom.spines.values():
            spine.set_visible(False)
        plane_name = ["Sagittal", "Coronal", "Axial"][axis]
        bottom.set_title(
            f"{plane_name} T2  ·  slice {pos}", fontsize=9, loc="left", color="#3e5862"
        )
        span = pdist(pts).max()
        bottom.set_xlabel(
            f"3-D span {span:.1f} mm\nPeak width {width.max():.2f} mm",
            ha="center",
            color="#203a44",
            fontsize=9,
        )
        if not np.isclose(width.max(), float(summary[identifier]["maximum_diameter_mm"])):
            raise ValueError("Component peak width does not match the measurements table")
    fig.text(
        0.04,
        0.071,
        "Amber marks interior voxel centers wider than 1.8 mm, projected through the component surface.",
        color="#3e5862",
        size=9.5,
    )
    fig.text(0.04, 0.029, CREDIT, color="#526973", size=8)
    fig.savefig(output / "p90-shapes.png", dpi=145)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--t2", required=True, type=Path)
    parser.add_argument("--pvs", required=True, type=Path)
    parser.add_argument("--wm", type=Path, default=HERE.parent / "wm-hemispheres.nii.gz")
    parser.add_argument("--measurements", type=Path, default=HERE.parent / "retained-components.csv")
    parser.add_argument("--output", type=Path, default=HERE)
    args = parser.parse_args()
    if digest(args.t2) != T2_SHA or digest(args.pvs) != PVS_SHA:
        raise ValueError("Expected version 1.0.0 of the original sub-001 input files.")
    images = [nib.load(p) for p in (args.t2, args.pvs, args.wm)]
    if not all(
        im.shape == images[0].shape and np.allclose(im.affine, images[0].affine) for im in images
    ):
        raise ValueError("T2, PVS and cerebral white matter must have matching grids")
    scan, annotation, hemispheres = [np.asarray(im.dataobj) for im in images]
    wm = hemispheres > 0
    mask = (annotation > 0) & wm
    affine = images[0].affine
    spacing = np.linalg.norm(affine[:3, :3], axis=0)
    labels, _ = ndimage.label(mask, np.ones((3, 3, 3)))
    with args.measurements.open() as f:
        selected = {
            int(row["component"]): row for row in csv.DictReader(f) if row["region"] == "Bilateral"
        }
    sizes = np.bincount(labels.ravel())[1:]
    independent = set(1 + np.flatnonzero(sizes >= np.percentile(sizes[sizes >= 2], 90)))
    if independent != set(selected):
        raise ValueError("Retained IDs disagree with the current acquired-data measurements")
    low, bounds = crop_for(wm)
    local_affine = affine.copy()
    local_affine[:3, 3] = nib.affines.apply_affine(affine, low)
    shell = shell_mesh(wm[bounds], local_affine)
    selected_voxels = np.isin(labels[bounds], list(selected))
    pvs = voxel_mesh(mask[bounds], local_affine, selected_voxels)
    surface = shell[0]
    center = (surface.min(axis=(0, 1)) + surface.max(axis=(0, 1))) / 2
    args.output.mkdir(parents=True, exist_ok=True)
    poster(shell, pvs, center, args.output)
    triptych(scan, labels, selected, affine, spacing, args.output)
    spin(shell, pvs, center, args.output)


if __name__ == "__main__":
    main()
