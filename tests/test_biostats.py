"""Unit tests for clinical_research_toolkit biostatistics & CLI."""

from __future__ import annotations

import csv
import io
import json
import unittest
from contextlib import redirect_stdout
from pathlib import Path

from clinres_toolkit import (
    StudyEffect,
    diagnostic_2x2,
    meta_analyze,
    sample_size_two_means,
    sample_size_two_proportions,
    smd_binary,
    smd_continuous,
)
from clinres_toolkit.cli import main

REPO_ROOT = Path(__file__).resolve().parent.parent


class BiostatsTestCase(unittest.TestCase):
    def test_diagnostic_2x2_wilson_and_stard(self) -> None:
        res = diagnostic_2x2(tp=90, fp=10, fn=10, tn=90)
        self.assertAlmostEqual(res.sensitivity[0], 0.90, places=4)
        self.assertAlmostEqual(res.specificity[0], 0.90, places=4)
        self.assertLess(res.sensitivity[1], 0.90)
        self.assertGreater(res.sensitivity[2], 0.90)
        self.assertAlmostEqual(res.lr_positive, 9.0, places=3)
        self.assertAlmostEqual(res.youden_j, 0.80, places=4)
        self.assertIn("90.0%", res.stard_sentence)

    def test_dersimonian_laird_meta_analysis(self) -> None:
        studies = [
            StudyEffect("S1", -0.50, 0.20),
            StudyEffect("S2", -0.30, 0.15),
            StudyEffect("S3", -0.45, 0.18),
        ]
        res = meta_analyze(studies, model="random")
        self.assertEqual(res.k, 3)
        self.assertLess(res.pooled_effect, 0.0)
        self.assertLess(res.ci_lower, res.pooled_effect)
        self.assertGreater(res.ci_upper, res.pooled_effect)
        self.assertGreaterEqual(res.i2_percent, 0.0)
        self.assertGreaterEqual(res.tau2, 0.0)

    def test_psm_smd_balance(self) -> None:
        balanced = smd_continuous(62.1, 10.0, 61.8, 10.2)
        self.assertLess(abs(balanced), 0.10)
        imbalanced = smd_binary(0.45, 0.25)
        self.assertGreater(abs(imbalanced), 0.10)

    def test_sample_size_calculators(self) -> None:
        prop = sample_size_two_proportions(0.40, 0.25, alpha=0.05, power=0.80, dropout_rate=0.10)
        self.assertGreater(prop["n_per_group_with_dropout"], prop["n_per_group_evaluatable"])
        self.assertEqual(prop["total_enrollment_target"], prop["n_per_group_with_dropout"] * 2)

        means = sample_size_two_means(delta=5.0, sd=10.0, alpha=0.05, power=0.80, dropout_rate=0.10)
        self.assertGreaterEqual(means["n_per_group_evaluatable"], 60)

    def test_templates_and_data_dictionary_exist(self) -> None:
        dd_path = REPO_ROOT / "templates" / "05_Specialty_Disease_Cohort_Data_Dictionary.csv"
        self.assertTrue(dd_path.exists())
        with dd_path.open(encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        self.assertGreaterEqual(len(rows), 12)
        self.assertEqual(rows[0]["variable_name"], "study_subject_id")

    def test_cli_entrypoints(self) -> None:
        buf = io.StringIO()
        with redirect_stdout(buf):
            rc = main(["diag2x2", "--tp", "80", "--fp", "20", "--fn", "10", "--tn", "90", "--json"])
        self.assertEqual(rc, 0)
        payload = json.loads(buf.getvalue())
        self.assertEqual(payload["tp"], 80)


if __name__ == "__main__":
    unittest.main()
