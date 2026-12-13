"""Reproduce the synthetic volume-selection and diameter example."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
from scipy import ndimage

from pvs_morphometry import measure


THIN_COLOR = "#007776"
THICK_COLOR = "#AD4B21"
OTHER_COLOR = "#ADBAC5"
INK = "#1B3142"
MUTED = "#465C6C"
GRID = "#DAE0E6"
SPACING = (0.5, 0.5, 0.5)


def make_phantom():
    mask = np.zeros((50, 43, 7), dtype=bool)
    names, anchors = [], []
    for i, length in enumerate([3, 6, 9, 12, 15, 18, 21, 24, 45]):
        y = 2 + 4 * i
        mask[2:2 + length, y, 3] = True
        names.append(f"Rod {i + 1}" if i < 8 else "Long, thin rod")
        anchors.append((2, y, 3))
    mask[2:7, 37:40, 2:5] = True
    names.append("Short, thick rod")
    anchors.append((2, 38, 3))
    return mask, names, anchors


def evaluate():
    mask, names, anchors = make_phantom()
    report = measure(mask, np.ones_like(mask), SPACING)
    labels, _ = ndimage.label(mask, structure=np.ones((3, 3, 3), dtype=bool))
    boxes = ndimage.find_objects(labels)
    components = {r["component"]: r for r in report["retained_components"]}
    records = []
    projections = {}
    for name, anchor in zip(names, anchors):
        label = int(labels[anchor])
        component = labels == label
        measured = components.get(label)
        voxels = int(component.sum())
        records.append({
            "name": name, "component_id": label, "voxels": voxels,
            "volume_mm3": float(voxels * np.prod(SPACING)),
            "retained": measured is not None,
            "skeleton_voxels": measured["skeleton_voxels"] if measured else None,
            "mean_diameter_mm": measured["mean_diameter_mm"] if measured else None,
            "maximum_diameter_mm": measured["maximum_diameter_mm"] if measured else None,
        })
        if measured:
            projections[name] = component[boxes[label - 1]].any(axis=2)
    return report, records, projections


def draw(report, records, projections):
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "text.color": INK, "axes.labelcolor": INK,
        "axes.edgecolor": GRID, "xtick.color": MUTED, "ytick.color": MUTED,
        "font.size": 10,
    })
    fig = plt.figure(figsize=(12.8, 7.05), facecolor="white")
    fig.text(.055, .93, "Equal volume, different diameters", fontsize=24, weight="bold")
    fig.text(.055, .877, "Synthetic PVS phantom   /   0.5 mm isotropic voxels   /   10 components",
             fontsize=11.5, color=MUTED)
    fig.add_artist(plt.Line2D([.055, .95], [.835, .835], transform=fig.transFigure, color=GRID))

    fig.text(.055, .765, "A   Component volume", fontsize=16, weight="bold")
    fig.text(.055, .716, "Selection includes all ties at the 90th percentile.", fontsize=10.8, color=MUTED)
    ax = fig.add_axes([.159, .19, .32, .476])
    for i, rec in enumerate(records):
        color = (THIN_COLOR if rec["name"] == "Long, thin rod" else THICK_COLOR) if rec["retained"] else OTHER_COLOR
        ax.barh(i, rec["volume_mm3"], height=.52, color=color, zorder=2)
    cutoff = report["volume_p90_mm3"]
    ax.axvline(cutoff, color=INK, linestyle=(0, (3, 3)), lw=1, zorder=3)
    ax.set_yticks(range(len(records)), [r["name"] for r in records], fontsize=10)
    for tick, color in zip(ax.get_yticklabels()[-2:], (THIN_COLOR, THICK_COLOR)):
        tick.set_color(color)
        tick.set_weight("bold")
    ax.set_xlim(0, 6.1)
    ax.set_ylim(-.64, 9.75)
    ax.set_xticks([0, 1, 2, 3, 4, 5, 6])
    ax.set_xlabel("Component volume (mm³)", labelpad=8)
    ax.grid(axis="x", color=GRID, linewidth=.6)
    ax.tick_params(axis="both", length=0, pad=5)
    ax.spines[["top", "left", "right"]].set_visible(False)
    ax.text(cutoff, 9.97, f"P90 = {cutoff:g}", ha="right", color=INK, fontsize=9)

    fig.text(.548, .765, "B   The two retained rods", fontsize=16, weight="bold")
    fig.text(.548, .716, "Side projections on the same physical scale.", fontsize=10.8, color=MUTED)
    silhouettes = fig.add_axes([.548, .405, .395, .252])
    silhouettes.set(xlim=(-.35, 23.1), ylim=(0, 9.4), aspect="equal")
    silhouettes.axis("off")
    retained = [r for r in records if r["retained"]]
    for rec, y, color in zip(retained, (6.0, 2.25), (THIN_COLOR, THICK_COLOR)):
        projection = projections[rec["name"]]
        silhouettes.text(0, y + 1.36, rec["name"], fontsize=10, color=color, weight="bold")
        for x_index, y_index in np.argwhere(projection):
            silhouettes.add_patch(Rectangle(
                (x_index * SPACING[0], y + (y_index - projection.shape[1] / 2) * SPACING[1]),
                SPACING[0], SPACING[1], facecolor=color, edgecolor="white", linewidth=.35,
            ))
    silhouettes.plot([17.3, 22.3], [2.2, 2.2], lw=1.8, color=INK, solid_capstyle="butt")
    silhouettes.text(19.8, 2.65, "5 mm", ha="center", va="bottom", fontsize=8, color=MUTED)

    table = fig.add_axes([.548, .181, .398, .215])
    table.axis("off")
    columns = [.005, .70, .995]
    headings = ["Measurement", "Long, thin", "Short, thick"]
    for x, val, align, col in zip(columns, headings, ["left", "right", "right"], [INK, THIN_COLOR, THICK_COLOR]):
        table.text(x, .90, val, ha=align, color=col, weight="bold", transform=table.transAxes, fontsize=10)
    for y, title, key, digits in [
        (.63, "Volume (mm³)", "volume_mm3", 3),
        (.38, "Maximum diameter (mm)", "maximum_diameter_mm", 1),
        (.13, "Mean skeleton diameter (mm)", "mean_diameter_mm", 1),
    ]:
        table.plot([0, 1], [y + .17] * 2, transform=table.transAxes, lw=.65, color=GRID)
        table.text(columns[0], y, title, transform=table.transAxes, fontsize=9.8)
        for x, rec in zip(columns[1:], retained):
            table.text(x, y, f"{rec[key]:.{digits}f}", ha="right", transform=table.transAxes, fontsize=10.2)
    fig.add_artist(plt.Line2D([.055, .95], [.108, .108], transform=fig.transFigure, color=GRID))
    fig.text(.055, .059,
             "Diameter uses twice the voxel-center distance to background. The skeleton mean gives equal weight to each skeleton voxel within a component.",
             fontsize=9.6, color=MUTED)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent / "results")
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    report, records, projections = evaluate()
    csv_path = args.output_dir / "synthetic_component_metrics.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)
    fig = draw(report, records, projections)
    fig.savefig(args.output_dir / "synthetic_volume_and_diameter.png", dpi=180, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
