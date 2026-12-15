"""Unit tests for v1.1.0 Real-World Evidence (RWE) modeling pipeline."""

from __future__ import annotations

import unittest

from clinres_toolkit.synthetic_cohort import calc_ckd_epi_2021, generate_synthetic_cohort

try:
    import lifelines  # noqa: F401
    import sklearn  # noqa: F401
    HAS_RWE_DEPS = True
except ImportError:
    HAS_RWE_DEPS = False


class RweSuiteTestCase(unittest.TestCase):
    def test_synthetic_cohort_deterministic_and_ckd_epi(self) -> None:
        egfr = calc_ckd_epi_2021(88.4, 60, "男")
        self.assertGreater(egfr, 70.0)
        cohort = generate_synthetic_cohort(n_ckd=60, n_lung=30, n_cross=10, seed=202612)
        self.assertEqual(len(cohort), 100)

    @unittest.skipUnless(HAS_RWE_DEPS, "Optional [rwe] dependencies (scikit-learn, lifelines) not installed")
    def test_full_rwe_biostatistics_pipeline(self) -> None:
        from clinres_toolkit.rwe_modeling import run_advanced_biostatistics_suite

        cohort = generate_synthetic_cohort(n_ckd=420, n_lung=300, n_cross=80, seed=202612)
        res = run_advanced_biostatistics_suite(cohort)
        self.assertTrue(res["all_passed"])
        self.assertLess(res["mice"]["mean_drift_pct"], 3.0)
        self.assertLess(res["psm"]["max_post_smd"], 0.10)
        self.assertGreaterEqual(res["survival_cox"]["cox_c_index"], 0.75)
        self.assertGreaterEqual(res["external_validation_dca"]["external_auc"], 0.78)


if __name__ == "__main__":
    unittest.main()
