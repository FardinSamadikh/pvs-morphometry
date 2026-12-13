import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import nibabel as nib
import numpy as np

from pvs_morphometry import load_masks, measure, synthetic_scan


class MorphometryTests(unittest.TestCase):
    def test_volume_percentile_selects_longest_rod_with_same_diameter(self):
        pvs, wm, _ = synthetic_scan()
        report = measure(pvs, wm, (0.5, 1, 2))
        self.assertEqual(report["eligible_components"], 10)
        self.assertAlmostEqual(report["volume_p90_mm3"], 10.1)
        self.assertEqual(report["retained_count"], 1)
        self.assertEqual(report["retained_components"][0]["volume_mm3"], 11)
        self.assertAlmostEqual(report["mean_maximum_diameter_mm"], 2)
        self.assertAlmostEqual(report["mean_diameter_mm"], (2 * 1 + 9 * 2) / 11)

    def test_ties_and_diagonal_connectivity(self):
        pvs = np.zeros((6, 43, 4), dtype=bool)
        for y in range(1, 41, 4):
            pvs[1, y, 1] = pvs[2, y + 1, 2] = True
        report = measure(pvs, np.ones_like(pvs), (1, 1, 1))
        self.assertEqual(report["eligible_components"], 10)
        self.assertEqual(report["retained_count"], 10)
        self.assertEqual(report["volume_p90_mm3"], 2)

    def test_binary_region_keeps_whole_component_but_counts_only_overlap(self):
        pvs, wm, spacing = synthetic_scan()
        region = wm.copy()
        region[:5, 28, 2] = False  # Seven of the eleven voxels remain inside.
        report = measure(pvs, wm, spacing, region)
        rod = report["retained_components"][0]
        self.assertEqual(rod["volume_mm3"], 11)
        self.assertEqual(rod["in_region_voxels"], 7)
        self.assertAlmostEqual(report["retained_fraction_percent"], 700 / region.sum())
        region[1:6, 25, 2] = False  # A tied ten-voxel component has no region owner.
        self.assertEqual(measure(pvs, wm, spacing, region)["eligible_components"], 9)

    def test_component_equal_weighting_and_empty_skeleton(self):
        pvs = np.zeros((25, 45, 11), dtype=bool)
        for y in range(1, 28, 4):
            pvs[1:3, y, 1] = True
        pvs[1:19, 31, 3] = True
        pvs[1:3, 35:38, 4:7] = True  # 18 voxels, different local widths.
        pvs[1:3, 41:44, 4:7] = True
        wm = np.ones_like(pvs)
        report = measure(pvs, wm, (0.5, 1.5, 1.5))
        records = report["retained_components"]
        self.assertEqual(len(records), 3)
        nonempty = [r for r in records if r["skeleton_voxels"]]
        self.assertGreater(len(nonempty), 1)
        means = [r["mean_diameter_mm"] for r in nonempty]
        self.assertAlmostEqual(report["mean_diameter_mm"], np.mean(means))
        self.assertNotAlmostEqual(report["mean_diameter_mm"],
                                  np.average(means, weights=[r["skeleton_voxels"] for r in nonempty]))
        # Even-sided digital cubes can have an empty Lee skeleton.
        cubes = np.zeros((6, 45, 6), dtype=bool)
        for y in range(1, 41, 4):
            cubes[1:3, y:y + 2, 1:3] = True
        empty = measure(cubes, np.ones_like(cubes), (1, 1, 1))
        self.assertEqual(empty["empty_skeletons"], 10)
        self.assertIsNone(empty["mean_diameter_mm"])
        self.assertEqual(empty["mean_maximum_diameter_mm"], 2)

    def test_sparse_region_and_singleton_policy(self):
        pvs = np.zeros((3, 3, 32), dtype=bool)
        pvs[0, 0, ::3] = True
        wm = np.ones_like(pvs)
        default = measure(pvs, wm, (1, 1, 1))
        self.assertEqual(default["status"], "fewer_than_10_eligible_components")
        self.assertIsNone(default["retained_count"])
        self.assertGreater(default["all_pvs_fraction_percent"], 0)
        use = measure(pvs, wm, (1, 1, 1), include_singletons=True)
        self.assertEqual(use["retained_count"], 11)
        self.assertEqual(use["mean_diameter_mm"], 2)
        self.assertEqual(measure(pvs, wm, (1, 1, 1), ~wm)["status"], "empty_region")
        self.assertEqual(measure(~wm, wm, (1, 1, 1))["all_pvs_fraction_percent"], 0)

    def test_bad_inputs(self):
        pvs, wm, spacing = synthetic_scan()
        for invalid in [(0, 1, 1), (np.nan, 1, 1), (1, 2)]:
            with self.assertRaises(ValueError):
                measure(pvs, wm, invalid)
        for bad_mask in [pvs[0], np.full(pvs.shape, 0.5), np.full(pvs.shape, np.nan)]:
            with self.assertRaises(ValueError):
                measure(bad_mask, wm, spacing)
        with self.assertRaises(ValueError):
            measure(pvs, wm, spacing, np.zeros((3, 3, 3), dtype=bool))

    def test_nifti_cli_and_affine_checks(self):
        pvs, wm, _ = synthetic_scan()
        with tempfile.TemporaryDirectory() as folder:
            p, w = (Path(folder) / name for name in ["pvs.nii.gz", "wm.nii.gz"])

            def save(data, affine, path, units="mm"):
                im = nib.Nifti1Image(data.astype("uint8"), affine)
                im.header.set_xyzt_units(units)
                nib.save(im, path)

            affine = np.diag([2., 1., 1., 1.])
            save(pvs, affine, p)
            save(wm, affine, w)
            command = [sys.executable, str(Path(__file__).with_name("pvs_morphometry.py")),
                       "--pvs", str(p), "--wm", str(w)]
            saved = json.loads(subprocess.check_output(command, text=True))
            self.assertEqual(saved, measure(pvs, wm, (2, 1, 1)))
            save(wm, np.eye(4), w)
            with self.assertRaisesRegex(ValueError, "same grid"):
                load_masks([p, w])
            shear = np.eye(4)
            shear[0, 1] = 0.2
            save(pvs, shear, p)
            save(wm, shear, w)
            with self.assertRaisesRegex(ValueError, "sheared"):
                load_masks([p, w])
            save(pvs, affine, p, units="unknown")
            with self.assertRaisesRegex(ValueError, "millimeters"):
                load_masks([p])


if __name__ == "__main__":
    unittest.main()
