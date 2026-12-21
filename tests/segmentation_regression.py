"""Fast tests for the optional Step 3 and Step 4 segmentation orchestration."""

import json
import tempfile
import unittest
from pathlib import Path
import importlib.util

import numpy as np
import tifffile

ROOT = Path(__file__).resolve().parents[1]
SCRIPT_ROOT = ROOT / "scripts" / "step03_cell_segmentation" / "scripts"


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


methods = load("segmentation_methods", SCRIPT_ROOT / "segmentation_methods.py")


class SegmentationChecks(unittest.TestCase):
    def test_fair_automatic_selection(self):
        runner=load("runner",SCRIPT_ROOT / "run_segmentation_benchmark.py")
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)
            (p/"segmentation_manifest.csv").write_text("method,relative_path,status\na,X,ok\na,Y,failed\nb,X,ok\nb,Y,ok\n")
            (p/"metrics.csv").write_text("method,relative_path,metric_source,metric_status,f1\na,X,ground_truth,ok,0.98\nb,X,ground_truth,ok,0.7\nb,Y,ground_truth,ok,0.8\n")
            self.assertEqual(runner.choose_best_method(p),"b")
            (p/"metrics.csv").write_text("method,relative_path,metric_source,metric_status,f1\na,X,ground_truth,ok,0.98\n")
            with self.assertRaises(ValueError):
                runner.choose_best_method(p)

    def test_mirrored_labels(self):
        runner = load("runner", SCRIPT_ROOT / "run_segmentation_benchmark.py")
        with tempfile.TemporaryDirectory() as td:
            p = Path(td)
            folder = p/"labels"/"a"
            folder.mkdir(parents=True)
            src = p/"images"/"a"/"core1.tiff"
            (folder/"core10_GTLabelImage.tif").touch()
            (folder/"core10_nucleus_mask.tiff").touch()
            params = (p/"labels", src, p/"images")
            self.assertIsNone(runner.find_matching(*params))
            self.assertIsNone(runner.find_matching_nucleus(*params))
            ref = folder/"core1_GTLabelImage.tif"
            ref.touch()
            self.assertEqual(ref, runner.find_matching(*params))
            (folder/"core1.tiff").touch()
            with self.assertRaisesRegex(ValueError, "Ambiguous"):
                runner.find_matching(*params)

    def test_uint32_overflow(self):
        with self.assertRaises(ValueError):
            methods.validate_mask(np.full((2,2),2**32,dtype=np.uint64),(2,2))

    def test_method_aliases_and_registry(self):
        self.assertEqual(methods.resolve_methods("instansag"), ["instanseg"])
        self.assertEqual(methods.resolve_methods("cellpose"), ["cellpose"])
        self.assertEqual(methods.resolve_methods("all"), list(methods.DEFAULT_METHODS))
        registry = methods.load_registry()["methods"]
        for name in ["mediar", "stardist", "cellpose", "instanseg"]:
            self.assertIn(name, registry)
            self.assertTrue(registry[name]["package"])
            self.assertIn("checkpoint", registry[name])
        self.assertNotIn("mesmer", registry)
        self.assertTrue(registry["instanseg"]["provides_nucleus_mask"])
        self.assertFalse(registry["cellsam"]["provides_nucleus_mask"])
        with self.assertRaises(ValueError):
            methods.resolve_methods("cellotype")

    def test_instance_metrics(self):
        ref = np.zeros((12, 12), dtype=np.uint32)
        pred = np.zeros_like(ref)
        ref[1:5, 1:5] = 8
        ref[7:10, 7:10] = 9
        pred[1:5, 1:5] = 3
        pred[7:10, 7:9] = 4
        got = methods.instance_metrics(ref, pred)
        self.assertEqual(got["tp"], 2)
        self.assertEqual(got["fn"], 0)
        self.assertEqual(got["fp"], 0)
        self.assertGreater(got["f1"], 0.99)
        self.assertLess(got["iou"], 1.0)
        self.assertEqual(got["mean_iou"], got["matched_iou_mean"])
        self.assertEqual(got["foreground_iou"], got["iou"])
        self.assertIn("split_ref", got)
        self.assertIn("merged_pred", got)

    def test_mask_stats_and_validation(self):
        mask = np.zeros((5, 6), dtype=np.uint32)
        mask[1:3, 1:4] = 9
        self.assertEqual(methods.mask_stats(mask)["cell_count"], 1)
        np.testing.assert_array_equal(methods.validate_mask(mask, mask.shape), mask)
        with self.assertRaises(ValueError):
            methods.validate_mask(np.ones((3, 4), dtype=np.uint32), mask.shape)

    def test_channel_axis_is_taken_from_tiff_series(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "cyx.ome.tiff"
            expected = np.arange(3 * 8 * 9, dtype=np.uint16).reshape(3, 8, 9)
            tifffile.imwrite(path, expected, ome=True, metadata={"axes": "CYX"})
            nuclear, support, channels = methods.load_image(path, 0, 2)
            np.testing.assert_array_equal(nuclear, expected[0])
            np.testing.assert_array_equal(support, expected[2])
            np.testing.assert_array_equal(channels, expected)

    def test_provenance_file_is_valid_json(self):
        data = json.loads((ROOT / "docs" / "segmentation_methods.json").read_text(encoding="utf-8"))
        self.assertEqual(data["schema_version"], 1)
        self.assertEqual(data["methods"]["cellsam"]["checkpoint_sha256"],
                         "e3e3b5ab41cd35fa80d7442fa83f0c092ddffabe2468c016590b9dfc1b5ddd3e")
        self.assertEqual(data["methods"]["cellsam"]["model_version"], "1.2")

    def test_cellsam_rejects_unrecognized_weights(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)/"cellsam_general.pt"
            with self.assertRaises(FileNotFoundError):
                methods.verified_cellsam(path)
            path.write_bytes(b"invalid")
            with self.assertRaisesRegex(ValueError, "v1.2"):
                methods.verified_cellsam(path)

    def test_partial_benchmark_then_final_completion(self):
        import subprocess, sys
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            inp, gt, bench, final = (root / x for x in ["input", "gt", "bench", "final"])
            inp.mkdir(); gt.mkdir()
            for i in range(3):
                y, x = np.ogrid[:64, :64]
                image = np.stack([((y - 20) ** 2 + (x - 20) ** 2 < 10 ** 2) * 50000,
                                  ((y - 20) ** 2 + (x - 20) ** 2 < 14 ** 2) * 40000]).astype(np.uint16)
                reference = (((y - 20) ** 2 + (x - 20) ** 2 < 10 ** 2) * 3).astype(np.uint32)
                tifffile.imwrite(inp / f"f{i}.tiff", image, metadata={"axes": "CYX"})
                tifffile.imwrite(gt / f"f{i}.tiff", reference)
            runner = SCRIPT_ROOT / "run_segmentation_benchmark.py"
            subprocess.run([sys.executable, str(runner), "--input-dir", str(inp), "--output-dir", str(bench),
                            "--methods", "watershed", "--sample-size", "1", "--seed", "17",
                            "--ground-truth-dir", str(gt), "--metrics", "ground_truth"], check=True)
            subprocess.run([sys.executable, str(runner), "--mode", "final", "--input-dir", str(inp), "--output-dir", str(final),
                            "--final-method", "auto", "--reuse-from", str(bench), "--metrics", "none"], check=True)
            manifest = (final / "segmentation_manifest.csv").read_text(encoding="utf-8")
            self.assertEqual(sum("reused_from_step03" in line for line in manifest.splitlines()), 1)
            summary = json.loads((final / "step03_or_step04_summary.json").read_text(encoding="utf-8"))
            self.assertEqual(summary["ok"], 3)

    def test_external_method_name_for_precomputed_masks(self):
        import subprocess, sys
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            inp, masks, out = (root / x for x in ["input", "masks", "out"])
            inp.mkdir(); masks.mkdir()
            image = np.zeros((2, 32, 32), dtype=np.uint16)
            tifffile.imwrite(inp / "field.tiff", image, metadata={"axes": "CYX"})
            mask = np.zeros((32, 32), dtype=np.uint16)
            mask[5:15, 6:18] = 7
            tifffile.imwrite(masks / "field_external_mask.tiff", mask)
            runner = SCRIPT_ROOT / "run_segmentation_benchmark.py"
            subprocess.run([
                sys.executable, str(runner), "--input-dir", str(inp), "--output-dir", str(out),
                "--methods", "napari_manual", "--precomputed", f"napari_manual={masks}",
                "--metrics", "none",
            ], check=True)
            manifest = (out / "segmentation_manifest.csv").read_text(encoding="utf-8")
            self.assertIn("napari_manual", manifest)
            self.assertIn("precomputed", manifest)
            provenance = json.loads((out / "segmentation_provenance.json").read_text(encoding="utf-8"))
            self.assertEqual(provenance["registry"]["napari_manual"]["backend"], "precomputed")


if __name__ == "__main__":
    unittest.main(verbosity=2)
