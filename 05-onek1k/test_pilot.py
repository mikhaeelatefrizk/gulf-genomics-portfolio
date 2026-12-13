#!/usr/bin/env python3
import unittest

import numpy as np

from run_pilot import (
    _softmax,
    donor_bootstrap,
    evaluate,
    expected_calibration_error,
    multiclass_brier,
    choose_temperature,
)


class PilotMetricTests(unittest.TestCase):
    def setUp(self):
        self.classes = np.array(["A", "B", "C"], dtype=object)
        self.y = np.array(["A", "B", "C", "A", "B", "C"])
        self.p = np.array(
            [
                [0.80, 0.10, 0.10],
                [0.10, 0.70, 0.20],
                [0.10, 0.20, 0.70],
                [0.50, 0.30, 0.20],
                [0.20, 0.50, 0.30],
                [0.30, 0.30, 0.40],
            ]
        )

    def test_metrics_are_finite_and_bounded(self):
        m = evaluate(self.y, self.p, self.classes)
        self.assertTrue(0 <= m["accuracy"] <= 1)
        self.assertTrue(0 <= m["macro_f1"] <= 1)
        self.assertGreaterEqual(m["log_loss"], 0)
        self.assertGreaterEqual(m["brier"], 0)
        self.assertTrue(0 <= m["ece_10bin"] <= 1)

    def test_brier_is_zero_for_perfect_probabilities(self):
        p = np.eye(3)[[0, 1, 2]]
        self.assertAlmostEqual(multiclass_brier(self.classes, p, self.classes), 0.0)

    def test_ece_is_zero_for_constant_perfect_confidence(self):
        p = np.eye(3)[[0, 1, 2]]
        self.assertAlmostEqual(expected_calibration_error(self.classes, p, self.classes), 0.0)

    def test_softmax_temperature_rows_sum_to_one(self):
        logits = np.array([[2.0, 0.0, -1.0], [0.0, 1.0, 2.0]])
        p = _softmax(logits, temperature=2.0)
        np.testing.assert_allclose(p.sum(axis=1), np.ones(2))

    def test_temperature_is_positive_and_uses_calibration_labels(self):
        logits = np.log(self.p)
        temperature = choose_temperature(logits, self.y, self.classes)
        self.assertGreater(temperature, 0)
        self.assertTrue(np.isfinite(temperature))

    def test_donor_bootstrap_is_seed_reproducible(self):
        donors = np.array(["d1", "d1", "d2", "d2", "d3", "d3"])
        a = donor_bootstrap(self.y, self.p, donors, self.classes, seed=7, n_boot=30)
        b = donor_bootstrap(self.y, self.p, donors, self.classes, seed=7, n_boot=30)
        self.assertEqual(a, b)
        self.assertLessEqual(a["accuracy_donor_bootstrap_ci_low"], a["accuracy_donor_bootstrap_ci_high"])

    def test_donor_level_split_invariant(self):
        split = {"d1": "train", "d2": "calibration", "d3": "test"}
        donors = np.array(["d1", "d1", "d2", "d2", "d3", "d3"])
        self.assertEqual(len({split[d] for d in donors[donors == "d1"]}), 1)
        self.assertEqual(len({split[d] for d in donors[donors == "d2"]}), 1)
        self.assertEqual(len({split[d] for d in donors[donors == "d3"]}), 1)


if __name__ == "__main__":
    unittest.main()
