import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from analyze import analyze, bh_adjust, metadata_rows


ROOT = Path(__file__).resolve().parents[1]


class AnalysisTests(unittest.TestCase):
    def test_benjamini_hochberg_known_values(self):
        actual = bh_adjust([0.5, 0.001, 0.03, 0.02])
        np.testing.assert_allclose(actual, [0.5, 0.004, 0.04, 0.04])

    def test_matching_uses_patient_id_not_column_order(self):
        manifest = pd.DataFrame([
            {"pair_id": str(i), "condition": condition, "gsm_accession": f"{condition}_{i}"}
            for i in range(1, 5) for condition in ("tumor", "adjacent_normal")
        ])
        expression = pd.DataFrame({
            "adjacent_normal_4": [4.0], "tumor_2": [7.0],
            "tumor_4": [8.0], "adjacent_normal_1": [4.0],
            "tumor_1": [5.0], "adjacent_normal_3": [4.0],
            "tumor_3": [6.0], "adjacent_normal_2": [4.0],
        }, index=["probe_1"])
        annotation = pd.DataFrame({"Gene symbol": ["TEST"], "Gene title": ["test gene"]},
                                  index=["probe_1"])
        results, invalid_count = analyze(expression, manifest, annotation)
        self.assertEqual(invalid_count, 0)
        self.assertAlmostEqual(results.iloc[0]["mean_paired_log2_difference"], 2.5)
        self.assertEqual(results.iloc[0]["gene_symbol"], "TEST")

    def test_public_metadata_has_complete_pairs(self):
        manifest = metadata_rows(ROOT / "data" / "GSE19804_series_matrix.txt.gz")
        self.assertEqual(len(manifest), 120)
        self.assertEqual(manifest["pair_id"].nunique(), 60)
        self.assertEqual(manifest["condition"].value_counts().to_dict(),
                         {"tumor": 60, "adjacent_normal": 60})


if __name__ == "__main__":
    unittest.main()
