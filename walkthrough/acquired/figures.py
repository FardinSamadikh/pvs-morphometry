"""Figures for the paired acquired T2 and published white-matter PVS annotation."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors
import numpy as np
from scipy import ndimage as ndi
from skimage.morphology import skeletonize

INK = "#192731"
MUTED = "#476270"
CYAN = "#53dad6"
GOLD = "#ffbf4e"
CREDIT = "Chai et al. · HCP-Aging T2 and white-matter PVS annotation · OpenNeuro ds005595 v1.0.0 (CC0)"


def layout(title, subtitle, cols, size):
    fig, axes = plt.subplots(1, cols, figsize=size)
    fig.subplots_adjust(left=0.055, right=0.975, bottom=0.19, top=0.77, wspace=0.18)
    fig.text(0.055, 0.934, title, fontsize=18, fontweight="bold", color=INK)
    fig.text(0.055, 0.864, subtitle, fontsize=10.5, color=MUTED)
    fig.text(0.055, 0.043, CREDIT, fontsize=8, color=MUTED)
    return fig, axes


def save(fig, output, name):
    fig.savefig(Path(output) / name, dpi=140, facecolor="white")
    plt.close(fig)


def paint(ax, mask, color, opacity):
    rgba = np.zeros((*mask.shape, 4), dtype=np.float32)
    rgba[mask] = colors.to_rgba(color, opacity)
    ax.imshow(rgba, origin="lower", interpolation="nearest")


def gray(ax, plane, limits):
    ax.imshow(
        plane,
        origin="lower",
        cmap="gray",
        vmin=limits[0],
        vmax=limits[1],
        interpolation="nearest",
    )
    ax.set_axis_off()


def stamp(ax):
    for x, side in [(0.014, "L"), (0.94, "R")]:
        ax.text(
            x,
            0.95,
            side,
            transform=ax.transAxes,
            color="white",
            fontsize=9,
            weight="bold",
            bbox=dict(facecolor=INK, edgecolor="none", alpha=0.7, pad=1),
        )


def draw_anatomy(scan, pvs, hemispheres, labels, retained, z, output):
    fig, axes = layout(
        "White-matter PVS on acquired T2 MRI",
        f"OpenNeuro sub-001 · paired anatomical slice and annotation · native axial index {z} · 0.8 mm voxels",
        3,
        (12.1, 4.75),
    )
    full = hemispheres[:, :, z] > 0
    xy = np.argwhere(full)
    area = tuple(
        slice(max(0, low - 14), min(n, high + 15))
        for low, high, n in zip(xy.min(0), xy.max(0), full.shape)
    )
    plane = scan[:, :, z][area].T
    window = np.percentile(scan[hemispheres > 0], [1, 99.9])
    window = (window[0] * 0.55, window[1] * 1.45)
    selected = np.isin(labels[:, :, z][area].T, list(retained))
    accepted = ((pvs[:, :, z] & full)[area]).T
    for ax, title in zip(
        axes, ["Measured T2", "PVS and WM boundary", "Volume-selected PVS"]
    ):
        gray(ax, plane, window)
        ax.set_title(title, loc="left", size=11, weight="bold", color=INK)
        stamp(ax)
    axes[1].contour(
        full[area].T.astype(float), levels=[0.5], colors=["#81b6e9"], linewidths=0.42
    )
    paint(axes[1], accepted, CYAN, 0.98)
    paint(axes[2], accepted, CYAN, 0.55)
    paint(axes[2], selected, GOLD, 1.0)
    fig.text(
        0.055,
        0.115,
        "Blue outlines cerebral white matter. Turquoise marks PVS inside WM. Amber marks components retained by the bilateral volume cutoff.",
        color=MUTED,
        fontsize=9,
    )
    save(fig, output, "01-acquired-mask.png")


def draw_selection(ledger, summary, output):
    fig, axes = layout(
        "Which connected components reach P90?",
        "Bilateral cerebral white matter · each point is one eligible 26-connected PVS component",
        2,
        (10.6, 4.8),
    )
    fig.subplots_adjust(left=0.09, right=0.98, bottom=0.23, top=0.73, wspace=0.33)
    eligible = sorted(
        (r for r in ledger if r["eligible"]), key=lambda r: r["volume_mm3"]
    )
    values = np.array([r["volume_mm3"] for r in eligible])
    chosen = np.array([r["retained"] for r in eligible], bool)
    base = summary[0]
    rank = np.arange(1, len(values) + 1)
    ax = axes[0]
    ax.scatter(rank[~chosen], values[~chosen], s=8, c="#487687", alpha=0.8)
    ax.scatter(rank[chosen], values[chosen], s=13, c="#bc7411")
    cutoff = base["volume_p90_mm3"]
    ax.axhline(cutoff, c="#bc7411", ls="--", lw=1)
    ax.text(
        0.03, 0.9, f"P90 = {cutoff:.2f} mm³", transform=ax.transAxes, color="#825000"
    )
    ax.set_xlabel("Rank by component volume")
    ax.set_ylabel("Component volume (mm³)")
    ax.set_title("Eligible volumes", loc="left", size=12, weight="bold")
    ax = axes[1]
    idx = np.arange(len(summary))
    w = 0.31
    for offset, col, title, color in [
        (-w / 2, "all_pvs_fraction_percent", "All in mask", "#428c96"),
        (w / 2, "retained_fraction_percent", "Volume-selected", "#dda03e"),
    ]:
        ax.bar(
            idx + offset, [r[col] for r in summary], width=w, label=title, color=color
        )
    ax.set_xticks(idx, [r["region"] for r in summary])
    ax.set_ylabel("PVS volume / regional WM (%)")
    ax.set_title("Regional fractions", loc="left", size=12, weight="bold")
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    upper = max(r["all_pvs_fraction_percent"] for r in summary) * 1.35
    ax.set_ylim(0, upper)
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="y", alpha=0.16)
    fig.text(
        0.055,
        0.11,
        "The left and right bars each use their own regional P90 and white-matter denominator.",
        fontsize=9,
        color=MUTED,
    )
    save(fig, output, "02-volume-selection.png")


def draw_diameter(scan, labels, idx, spacing, result, output):
    coords = np.argwhere(labels == idx)
    lo = np.maximum(coords.min(0) - 3, 0)
    hi = np.minimum(coords.max(0) + 4, scan.shape)
    box = tuple(slice(i, j) for i, j in zip(lo, hi))
    obj = labels[box] == idx
    local = scan[box]
    edt = ndi.distance_transform_edt(obj, sampling=spacing)
    skel = skeletonize(obj, method="lee").astype(bool)
    assert np.isclose(2 * edt.max(), result["maximum_diameter_mm"])
    assert skel.sum() == result["skeleton_voxels"]
    # Show the actual slice with the greatest visible cross-section; collapse
    # distance and skeleton along that same view axis for the labelled projection.
    axes_areas = [
        obj.sum(axis=tuple(i for i in range(3) if i != axis)) for axis in range(3)
    ]
    axis = int(np.argmax([a.max() for a in axes_areas]))
    pos = int(np.argmax(axes_areas[axis]))
    plane = np.take(local, pos, axis=axis).T
    mask = np.take(obj, pos, axis=axis).T
    projection = (2 * edt).max(axis=axis).T
    points = np.argwhere(skel.any(axis=axis).T)
    fig, axes = layout(
        "Diameter inside one retained PVS component",
        f"Component {idx} · largest in bilateral analysis · {result['volume_mm3']:.2f} mm³ · {result['skeleton_voxels']} skeleton voxels",
        3,
        (11, 4.6),
    )
    for ax, title in zip(
        axes[:2], ["Acquired T2 detail", "Published annotation in WM"]
    ):
        gray(ax, plane, np.percentile(local, [1, 99]))
        ax.set_title(title, loc="left", size=10.5, weight="bold")
    paint(axes[1], mask, CYAN, 0.38)
    axes[1].contour(mask.astype(float), levels=[0.5], colors=[CYAN], linewidths=0.9)
    ax = axes[2]
    heat = np.ma.masked_where(projection == 0, projection)
    im = ax.imshow(
        heat,
        origin="lower",
        cmap=plt.colormaps["viridis"].with_extremes(bad="#14202a"),
        vmin=0,
        vmax=result["maximum_diameter_mm"],
        interpolation="nearest",
    )
    if points.size:
        ax.scatter(
            points[:, 1],
            points[:, 0],
            s=8,
            color="white",
            edgecolor="#192731",
            linewidth=0.35,
        )
    ax.set_title(
        "3-D width and skeleton projection", loc="left", size=10.5, weight="bold"
    )
    ax.set_axis_off()
    cb = fig.colorbar(im, ax=ax, shrink=0.78, fraction=0.05, pad=0.035)
    cb.ax.set_title("mm", fontsize=8, pad=5)
    cb.ax.tick_params(labelsize=8)
    fig.subplots_adjust(right=0.95)
    plane_name = ["sagittal", "coronal", "axial"][axis]
    fig.text(
        0.055,
        0.113,
        f"Left and center show native {plane_name} index {lo[axis] + pos}. The projection shows maximum width along each ray and the skeleton in white.",
        fontsize=8.7,
        color=MUTED,
    )
    save(fig, output, "03-distance-and-skeleton.png")


def draw_custom_qc(scan, pvs, hemispheres, affine, output):
    """Show three cardinal views through an annotated WM voxel (or the WM center)."""
    import nibabel as nib

    orient = nib.orientations.io_orientation(affine)
    t2, annotation, wm = [nib.orientations.apply_orientation(x, orient)
                          for x in (scan, pvs, hemispheres)]
    spacing = nib.affines.voxel_sizes(affine)[np.argsort(orient[:, 0])]
    target = np.argwhere(annotation & (wm > 0))
    if not len(target):
        anchor = np.rint(ndi.center_of_mass(wm > 0)).astype(int)
    else:
        center = np.median(target, axis=0)
        anchor = target[np.argmin(np.sum((target - center) ** 2, axis=1))]
    # Include cortex and adjacent CSF so a WM-only intensity window does not
    # saturate the anatomical landmarks used to check registration.
    coarse = np.s_[::2, ::2, ::2]
    context = ndi.binary_dilation(wm[coarse] > 0, iterations=5)
    intensities = t2[coarse][context] if context.any() else t2[wm > 0]
    window = np.percentile(intensities, [2, 99])
    fig, axes = plt.subplots(1, 3, figsize=(11, 4.8))
    for ax, axis, title, directions in zip(axes, (2, 1, 0), ("Axial", "Coronal", "Sagittal"),
                                          (("L", "R"), ("L", "R"), ("P", "A"))):
        a = np.take(t2, anchor[axis], axis=axis).T
        m = np.take(wm, anchor[axis], axis=axis).T
        v = np.take(annotation, anchor[axis], axis=axis).T
        ax.imshow(a, cmap="gray", origin="lower", vmin=window[0], vmax=window[1])
        for mask, color in [(m == 1, "#6cd2ee"), (m == 2, "#92d5a4")]:
            if mask.any() and not mask.all():
                ax.contour(mask.astype(float), [.5], colors=[color], linewidths=.55)
        paint(ax, v & (m > 0), "#ffae46", .8)
        for pos, label in zip((.03, .93), directions):
            ax.text(pos, .95, label, transform=ax.transAxes, color="white",
                    bbox=dict(facecolor="#18222b", alpha=.65, edgecolor="none"), fontsize=8)
        horizontal, vertical = [i for i in range(3) if i != axis]
        ax.set_aspect(spacing[vertical] / spacing[horizontal])
        ax.set_title(title, loc="left")
        ax.axis("off")
    fig.suptitle("Cerebral white matter and PVS annotation on the input T2", weight="bold")
    fig.text(.05, .055, "Left cerebral WM (blue)     Right cerebral WM (green)     Annotated PVS inside WM (amber)",
             color="#304c58", fontsize=10)
    fig.subplots_adjust(left=.035, right=.98, wspace=.08, top=.86, bottom=.13)
    fig.savefig(output / "regions-qc.png", dpi=145, facecolor="white")
    plt.close(fig)
