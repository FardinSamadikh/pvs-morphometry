"""Build all illustrations and numerical outputs for the synthetic PVS walkthrough."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np
from scipy import ndimage
from skimage.morphology import skeletonize

from pvs_morphometry import measure


SPACING = np.array([0.5, 0.75, 1.0])
VOXEL_VOLUME = float(np.prod(SPACING))
INK = "#182f42"
MUTED = "#48606c"
TEAL = "#007575"
RUST = "#a84b23"
BLUE = "#45679b"
PALE = "#e6edf0"
LIGHT = "#eef8f5"
GOLD = "#ffcc5c"


def phantom():
    pvs = np.zeros((72, 49, 9), dtype=bool)
    wm = np.zeros_like(pvs)
    wm[2:69, 1:47, 1:8] = True
    roi = np.zeros_like(pvs)
    roi[:36] = True
    anchors = {}
    for j in range(3):
        pvs[3 + j, 2 + j, 3 + j] = True
    anchors["Diagonal"] = (3, 2, 3)
    for i, length in enumerate(range(6, 25, 3)):
        y = 7 + 3 * i
        pvs[3:3 + length, y, 4] = True
        anchors[f"Rod {i + 2}"] = (3, y, 4)
    pvs[8:53, 29, 4] = True
    anchors["Crossing rod"] = (8, 29, 4)
    pvs[8:13, 33:36, 3:6] = True
    anchors["Thick rod"] = (8, 34, 4)
    pvs[32:40, 39, 4] = True
    anchors["Half overlap"] = (32, 39, 4)
    pvs[45:52, 6:9, 3:6] = True
    anchors["Outer 63"] = (45, 7, 4)
    pvs[54:63, 17:20, 3:6] = True
    anchors["Outer 81"] = (54, 18, 4)
    pvs[18, 43, 4] = True
    anchors["Singleton"] = (18, 43, 4)
    pvs[0:2, 44, 4] = True
    return pvs, wm, roi, anchors


def inspect_components(labels, anchors, region, report):
    counts = np.bincount(labels.ravel())
    overlap = np.bincount(labels[region], minlength=len(counts))
    selected = {c["component"] for c in report["retained_components"]}
    rows = []
    for name, ix in anchors.items():
        label = int(labels[ix])
        n, m = int(counts[label]), int(overlap[label])
        rows.append(dict(name=name, label=label, voxels=n, in_roi_voxels=m,
                         volume_mm3=n * VOXEL_VOLUME,
                         eligible=n >= 2 and 2 * m > n, retained=label in selected))
    assert len({r["label"] for r in rows}) == labels.max() == len(rows)
    assert sum(r["eligible"] for r in rows) == report["eligible_components"]
    return rows


def component_maps(labels, label, report):
    box = ndimage.find_objects(labels)[label - 1]
    component = np.pad(labels[box] == label, 1)
    distance = ndimage.distance_transform_edt(component, sampling=SPACING)
    skeleton = skeletonize(component, method="lee").astype(bool)
    rec = next(r for r in report["retained_components"] if r["component"] == label)
    np.testing.assert_allclose([distance.max() * 2, distance[skeleton].mean() * 2],
                               [rec["maximum_diameter_mm"], rec["mean_diameter_mm"]])
    assert skeleton.sum() == rec["skeleton_voxels"]
    return component, distance, skeleton


def canvas(title, subtitle, height=4.8):
    fig = plt.figure(figsize=(11.2, height), facecolor="white")
    fig.text(.055, .92, title, fontsize=18.5, weight="bold", color=INK)
    fig.text(.055, .849, subtitle, fontsize=10.1, color=MUTED)
    return fig


def title(ax, s):
    ax.set_title(s, loc="left", fontsize=11, pad=8, color=INK, weight="bold")


def plane(ax, data, colors):
    sx, sy = SPACING[:2]
    extent = [0, data.shape[0] * sx, 0, data.shape[1] * sy]
    ax.imshow(data.T, origin="lower", extent=extent, cmap=ListedColormap(colors),
              vmin=0, vmax=len(colors) - 1, interpolation="nearest", aspect="equal")
    ax.set(xlabel="x (mm)", xlim=extent[:2], ylim=extent[2:])
    ax.set_xticks([0, 10, 20, 30])
    ax.set_yticks([0, 10, 20, 30])
    ax.tick_params(length=2, labelsize=8)


def masks_figure(pvs, wm, region, labels, rows):
    fig = canvas("From three input masks to a regional assignment",
                 "Synthetic 3-D geometry projected along z. Each map shares the same physical scale.")
    axes = fig.subplots(1, 3, gridspec_kw={"left": .058, "right": .975, "bottom": .18,
                                          "top": .73, "wspace": .30})
    p = pvs.any(axis=2)
    w = wm.any(axis=2)
    rr = region.any(axis=2)
    inside = (labels > 0).any(axis=2)
    plane(axes[0], p, ["white", INK])
    title(axes[0], "1   Input PVS mask")
    axes[0].set_ylabel("y (mm)")
    axes[0].annotate("Outside WM", xy=(.55, 33.35), xytext=(5, 35.1), fontsize=8,
                     color=RUST, arrowprops=dict(arrowstyle="->", color=RUST, lw=.9))
    plane(axes[1], w.astype(int) + inside, ["white", PALE, INK])
    title(axes[1], "2   Intersect with white matter")
    image = w.astype(int) + rr
    for rec in rows:
        image[(labels == rec["label"]).any(axis=2)] = 3 if rec["eligible"] else 4
    plane(axes[2], image, ["white", PALE, LIGHT, TEAL, RUST])
    axes[2].axvline(18, ls="--", lw=.9, color=BLUE)
    title(axes[2], "3   Assign by ROI overlap")
    handles = [Patch(color=c, label=l) for c, l in
               [(PALE, "White matter (WM)"), (LIGHT, "Region within WM (ROI)"),
                (TEAL, "Eligible in ROI"), (RUST, "Ineligible in ROI")]]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=9,
               bbox_to_anchor=(.5, .015))
    return fig


def connectivity_figure(labels, rows):
    fig = canvas("Which voxels belong to one component?",
                 "Label the full white-matter intersection in 3-D. A face, edge or corner contact joins neighboring voxels.")
    ax = fig.add_axes([.07, .18, .37, .56])
    palette = ["white"] + [matplotlib.colors.to_hex(c) for c in plt.get_cmap("tab20").colors[:14]]
    plane(ax, labels.max(axis=2), palette)
    ax.set_ylabel("y (mm)")
    title(ax, "Component IDs in the phantom")
    for rec in rows:
        xx, yy = np.where((labels == rec["label"]).any(axis=2))
        ax.text((xx.max() + 1.5) * SPACING[0], (yy.mean() + .5) * SPACING[1], str(rec["label"]),
                ha="left", va="center", fontsize=6.7, color=INK)
    fig.text(.49, .73, "A corner contact across slices", fontsize=11, color=INK, weight="bold")
    for i, z in enumerate([3, 4, 5]):
        ax = fig.add_axes([.49 + .158 * i, .36, .128, .285])
        zoom = labels[2:7, 1:6, z] == labels[3, 2, 3]
        ax.imshow(zoom.T, origin="lower", interpolation="nearest", vmin=0, vmax=1,
                  cmap=ListedColormap([LIGHT, TEAL]))
        ax.set_xticks(np.arange(-.5, 5, 1), minor=True)
        ax.set_yticks(np.arange(-.5, 5, 1), minor=True)
        ax.grid(which="minor", color="#bdcfd1", lw=.65)
        ax.tick_params(which="both", bottom=False, left=False, labelbottom=False, labelleft=False)
        ax.set_xlabel(f"z index {z}", fontsize=9)
    fig.text(.49, .261, "Three voxels move by (+1, +1, +1) index steps.", fontsize=10.1)
    fig.text(.49, .194, "26-connectivity gives one label. Face-only gives three.", fontsize=9.7, color=MUTED)
    fig.text(.055, .060, "The map shows all 14 labels after masking. Each square in the zoom represents one voxel in a slice.",
             fontsize=9, color=MUTED)
    return fig


def selection_figure(rows, reports):
    fig = canvas("The volume cutoff belongs to the region",
                 "Each point is one eligible component. Linear interpolation sets P90. Every component at or above it passes.")
    axes = fig.subplots(1, 2, gridspec_kw={"left": .076, "right": .97, "bottom": .18,
                                          "top": .73, "wspace": .25}, sharey=True)
    for ax, key, domain in zip(axes, ["roi", "whole_wm"], ["Binary ROI", "Whole white matter"]):
        rep = reports[key]
        if key == "roi":
            pool = [r for r in rows if r["eligible"]]
        else:
            pool = [r for r in rows if r["voxels"] >= rep["minimum_component_voxels"]]
        pool.sort(key=lambda r: r["voxels"])
        v = [r["volume_mm3"] for r in pool]
        selected = {r["component"] for r in rep["retained_components"]}
        col = [TEAL if r["label"] in selected else "#8a9aa4" for r in pool]
        ax.vlines(range(1, len(v) + 1), 0, v, color=col, alpha=.45, lw=2)
        ax.scatter(range(1, len(v) + 1), v, color=col, s=37, zorder=3, edgecolors="white", linewidths=.4)
        cutoff = rep["volume_p90_mm3"]
        ax.axhline(cutoff, color=RUST, ls=(0, (4, 3)), lw=1.2)
        ax.text(.03, cutoff + 1, f"P90 = {cutoff:g} mm³", transform=ax.get_yaxis_transform(),
                fontsize=9.5, color=RUST, weight="bold")
        title(ax, f"{domain}  ·  {len(pool)} eligible, {len(selected)} retained")
        ax.set(xlim=(.5, len(pool) + .5), ylim=(0, 33), xlabel="Component rank by volume")
        ax.set_xticks([1, 4, 7, 10] + ([13] if len(pool) >= 13 else []))
        ax.set_yticks([0, 10, 20, 30])
        ax.grid(axis="y", color=PALE, lw=.8)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Whole component volume (mm³)")
    fig.text(.055, .055, "Green dots are retained. Both panels use the same segmentation and voxel size.",
             fontsize=9, color=MUTED)
    return fig


def diameter_figure(component, distance, skeleton):
    fig = canvas("Measuring diameter on the thick rod",
                 "3-D distances use axis spacings of 0.50 × 0.75 × 1.00 mm. The component is padded by one background voxel.")
    ax1 = fig.add_axes([.055, .24, .235, .44])
    ax2 = fig.add_axes([.365, .24, .235, .44])
    ax3 = fig.add_axes([.695, .24, .275, .44])
    xmid, _, zmid = np.array(component.shape) // 2
    data = distance[xmid]
    sy, sz = SPACING[1:]
    ax1.imshow(data.T, origin="lower", cmap="viridis", vmin=0, vmax=distance.max(),
               extent=(0, data.shape[0]*sy, 0, data.shape[1]*sz), interpolation="nearest")
    for y, z in np.argwhere(component[xmid]):
        val = data[y, z]
        ax1.text((y+.5)*sy, (z+.5)*sz, f"{val:g}", ha="center", va="center", fontsize=8.1,
                 color="white" if val < .8 else INK, weight="bold")
    ax1.set(xlabel="Local y (mm)", ylabel="Local z (mm)")
    ax1.set_xticks([0, 1.5, 3])
    ax1.set_yticks([0, 2, 4])
    title(ax1, "1   Distance map (mm)")
    view = component[:, :, zmid]
    sx = SPACING[0]
    ax2.imshow(view.T, origin="lower", cmap=ListedColormap([PALE, TEAL]), interpolation="nearest",
               extent=(0, view.shape[0]*sx, 0, view.shape[1]*sy), vmin=0, vmax=1)
    xx, yy = np.where(skeleton[:, :, zmid])
    ax2.scatter((xx+.5)*sx, (yy+.5)*sy, color=GOLD, edgecolors=INK, linewidths=.6, s=43)
    ax2.set(xlabel="Local x (mm)", ylabel="Local y (mm)")
    ax2.set_xticks([0, 1.5, 3])
    ax2.set_yticks([0, 1.5, 3])
    title(ax2, "2   Lee skeleton")
    xyz = np.argwhere(skeleton)
    width = 2 * distance[tuple(xyz.T)]
    ax3.plot((xyz[:, 0] + .5) * sx, width, color=TEAL, marker="o", ms=7, lw=1.4)
    ax3.axhline(width.mean(), ls=(0, (4, 3)), color=RUST, lw=1.1)
    ax3.text(.52, width.mean()-.19, f"Mean {width.mean():g} mm", ha="center",
             transform=ax3.get_yaxis_transform(), color=RUST, va="top", fontsize=9)
    ax3.set(xlabel="Local x (mm)", ylabel="Diameter (mm)", ylim=(0, width.max()+.5))
    ax3.set_xticks([.75, 1.75, 2.75])
    ax3.grid(axis="y", color=PALE)
    ax3.spines[["top", "right"]].set_visible(False)
    title(ax3, "3   Skeleton diameters")
    fig.text(.055, .107, "Distance values are from the central y–z section. Gold points show all five 3-D skeleton voxels in the central x–y section.",
             fontsize=9, color=MUTED)
    fig.text(.055, .047, "Local coordinates include the padded border. Connecting the diameter samples helps follow their order along this straight rod.",
             fontsize=9, color=MUTED)
    return fig


def fraction_figure(labels, wm, region, rep):
    fig = canvas("Which voxels count toward the regional fractions?",
                 "Both fractions use the same denominator of white-matter voxels inside the ROI.")
    ids = [c["component"] for c in rep["retained_components"]]
    selected = np.isin(labels, ids)
    raw_inside = (labels > 0) & region
    kept_inside = selected & region
    kept_outside = selected & ~region
    n = int(region.sum())
    counts = [int(raw_inside.sum()), int(kept_inside.sum())]
    percents = [rep["all_pvs_fraction_percent"], rep["retained_fraction_percent"]]
    np.testing.assert_allclose([100 * c / n for c in counts], percents)
    img = wm.any(axis=2).astype(int) + region.any(axis=2)
    for value, mask in [(3, raw_inside), (4, kept_inside), (5, kept_outside)]:
        img[mask.any(axis=2)] = value
    ax = fig.add_axes([.055, .22, .395, .52])
    plane(ax, img, ["white", PALE, LIGHT, BLUE, TEAL, RUST])
    ax.axvline(18, ls="--", lw=.85, color=BLUE)
    ax.set_ylabel("y (mm)")
    title(ax, "Overlap with the measurement region")
    ax = fig.add_axes([.586, .31, .32, .36])
    ax.barh([1, 0], percents, color=[BLUE, TEAL], height=.40)
    ax.set(xlabel="Fraction of regional WM (%)", xlim=(0, 2.18), ylim=(-.52, 1.53))
    ax.set_xticks([0, .5, 1, 1.5, 2])
    ax.set_yticks([1, 0], ["All PVS", "Retained PVS"])
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(length=0)
    for y, v in zip([1, 0], percents):
        ax.text(v + .04, y, f"{v:.3f}%", va="center", color=INK, fontsize=9, weight="bold")
    title(ax, f"Voxel denominator  =  {n:,}")
    fig.text(.50, .188, f"All PVS includes {counts[0]} in-region voxels. The retained pair contributes {counts[1]}.",
             fontsize=9.4, color=INK)
    fig.text(.50, .127, f"The crossing rod has {int(kept_outside.sum())} further voxels outside the ROI.",
             fontsize=9.4, color=MUTED)
    handles = [Patch(color=c, label=l) for c, l in [(BLUE, "Other PVS inside"), (TEAL, "Retained inside"),
                                                      (RUST, "Retained outside")]]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(.055, .023),
               ncol=3, frameon=False, fontsize=8.5)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent)
    out = parser.parse_args().output_dir
    out.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "text.color": INK,
                         "axes.labelcolor": INK, "axes.edgecolor": "#b3bfc6",
                         "xtick.color": MUTED, "ytick.color": MUTED})
    pvs, wm, roi, anchors = phantom()
    labels, _ = ndimage.label(pvs & wm, structure=np.ones((3, 3, 3), dtype=bool))
    region = wm & roi
    sparse = np.zeros_like(pvs)
    sparse[:, 32:37] = True
    reports = {
        "roi": measure(pvs, wm, SPACING, roi),
        "whole_wm": measure(pvs, wm, SPACING),
        "sparse_roi": measure(pvs, wm, SPACING, sparse),
        "empty_roi": measure(pvs, wm, SPACING, np.zeros_like(roi)),
    }
    report = reports["roi"]
    rows = inspect_components(labels, anchors, region, report)
    assert report["retained_count"] == 2 and report["volume_p90_mm3"] == 45 * VOXEL_VOLUME
    assert {r["name"] for r in rows if r["retained"]} == {"Thick rod", "Crossing rod"}
    crossing = next(r for r in rows if r["name"] == "Crossing rod")
    assert (crossing["voxels"], crossing["in_roi_voxels"]) == (45, 28)
    assert reports["sparse_roi"]["status"] == "fewer_than_10_eligible_components"
    assert reports["empty_roi"]["status"] == "empty_region"
    diag = labels == labels[anchors["Diagonal"]]
    assert diag.sum() == 3 and ndimage.label(diag)[1] == 3
    component, distance, skeleton = component_maps(labels, labels[anchors["Thick rod"]], report)
    figs = {
        "01-masks-and-region": masks_figure(pvs, wm, region, labels, rows),
        "02-three-dimensional-labels": connectivity_figure(labels, rows),
        "03-regional-selection": selection_figure(rows, reports),
        "04-distance-and-skeleton": diameter_figure(component, distance, skeleton),
        "05-regional-fractions": fraction_figure(labels, wm, region, report),
    }
    for name, fig in figs.items():
        fig.savefig(out / f"{name}.png", dpi=170, facecolor="white")
        plt.close(fig)
    with (out / "component-ledger.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    (out / "measurements.json").write_text(json.dumps(reports, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
