"""Binary structure checks and the continuous benchmark score."""

import unittest

from nmranalyzer import smiles, verify


class TestRankingScore(unittest.TestCase):
    def test_hungarian_assignment_finds_global_minimum(self):
        costs = [[10.0, 1.0, 1.0], [1.0, 10.0, 1.0], [1.0, 1.0, 10.0]]
        self.assertEqual(verify._minimum_assignment(costs), 3.0)

    def test_ethanol_outranks_same_formula_dimethyl_ether(self):
        signals = [(3.65, 2), (2.5, 1), (1.20, 3)]
        ethanol = verify.score(smiles.parse("CCO"), signals)
        ether = verify.score(smiles.parse("COC"), signals)
        self.assertLess(ethanol, ether)

    def test_environment_signature_ignores_shift_predictions(self):
        self.assertEqual(verify.environment_signature(smiles.parse("CCO")),
                         (1, 2, 3))
        self.assertEqual(verify.environment_signature(smiles.parse("COC")),
                         (6,))

    def test_empty_score_is_defined(self):
        self.assertEqual(verify.score(smiles.parse("[Na+]"), []), 0.0)


if __name__ == "__main__":
    unittest.main()
