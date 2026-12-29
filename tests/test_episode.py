"""From the repository root, run python -m unittest discover -s tests -v."""

from pathlib import Path
import unittest
import numpy as np
import pandas as pd
from intuition import crossing_minutes, rewind
from get_data import ROOT, prepare


class Examples(unittest.TestCase):
    def test_car(self):
        self.assertEqual(
            crossing_minutes([100, 60, 40, 120, 100]), [12, 20, 30, 10, 12]
        )

    def test_coasting(self):
        self.assertAlmostEqual(rewind(30), rewind(60))
        self.assertAlmostEqual(rewind(30), 13.968, places=3)

    def test_release(self):
        prepare(check=True)


class Reproduction(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.out = ROOT / "results"
        if not (cls.out / "posterior.csv").is_file():
            raise FileNotFoundError("Run python lab.py before testing.")

    def test_selection(self):
        df = pd.read_csv(self.out / "measurements.csv")
        self.assertEqual(len(df), 1657)
        self.assertEqual(df.IS_CALIBRATOR.sum(), 77)
        self.assertTrue((df.loc[df.IS_CALIBRATOR == 0, "zHD"] > 0.01).all())
        self.assertTrue((np.diff(df.release_index) > 0).all())
        np.testing.assert_allclose(
            df.m_b_corr - df.prediction, df.residual_mag, atol=1e-10
        )

    def test_fit(self):
        g = pd.read_csv(self.out / "grid.csv")
        self.assertEqual(len(g), 781)
        self.assertAlmostEqual(g.weight.sum(), 1)
        self.assertAlmostEqual(g.chi2.min(), 1452.01606, places=3)
        self.assertTrue((g.weight >= 0).all())

    def test_draws(self):
        df = pd.read_csv(self.out / "posterior.csv")
        self.assertEqual(len(df), 50000)
        self.assertTrue(np.isfinite(df.to_numpy()).all())
        self.assertTrue((df.age_Gyr > 0).all())
        np.testing.assert_allclose(
            df.age_Gyr.quantile([0.16, 0.5, 0.84]), [12.224, 12.459, 12.701], atol=0.012
        )
        self.assertAlmostEqual(df.Omega_m.median(), 0.332, places=2)
        self.assertAlmostEqual(df.H0.median(), 73.52, places=1)

    def test_models(self):
        df = pd.read_csv(self.out / "expansion.csv")
        np.testing.assert_allclose(df.iloc[-1, 1:], [13.968, 9.312, 13.467], atol=0.001)
        self.assertTrue((df.diff().iloc[1:] > 0).to_numpy().all())
