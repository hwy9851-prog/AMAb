"""Offline checks with synthetic inputs only."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import pandas as pd

from benchmark import area, correlation, verify_population
from collect_predictions import coordinates
from finalize_reference import atom_digest, contacts, study_spec
from score_ledger import KEY, PRIMARY, aligned_scores, replace_corrected, unique
from sensitivity import signed_rank


class StatisticsTests(unittest.TestCase):
    def test_reverse_and_tied_ranks(self):
        self.assertAlmostEqual(correlation([2, 2, 3], [3, 3, 2]), -1.0)
        self.assertAlmostEqual(correlation([1, 1, 2], [1, 2, 3]), np.sqrt(0.75))

    def test_constant_predictions_are_not_zero_correlation(self):
        self.assertTrue(np.isnan(correlation([3, 4, 5], [1, 1, 1])))

    def test_missing_values_do_not_disappear(self):
        with self.assertRaises(ValueError):
            correlation([0, 1], [1, np.nan])
        with self.assertRaises(ValueError):
            area([2], [np.inf])

    def test_area_direction_and_ties(self):
        self.assertEqual(area([5, 7], [0, 1]), 1)
        self.assertEqual(area([0], [1]), 0)
        self.assertEqual(area([2, 3], [1, 2]), 0.875)
        self.assertEqual(area([1], [1, 1]), 0.5)

    def test_missing_weak_group(self):
        with self.assertRaises(ValueError):
            area([3], [])

    def test_signed_rank_drops_undefined_and_handles_ties(self):
        result = signed_rank(pd.Series([np.nan, 1, 1, 2, 0]))
        self.assertEqual((result['n_pairs'], result['wins'], result['exact_p']), (4, 3, 0.25))


class LedgerTests(unittest.TestCase):
    def setUp(self):
        self.data = pd.DataFrame({'dataset': ['toy', 'toy'], 'split': ['parent', 'parent'],
                                  'model_variant_id': ['a', 'b'], 'mutation_count': [0, 1],
                                  'experimental_strength': [0, 3], 'strength_score': [0, -1]})
        self.frame = unique(self.data, KEY)

    def test_keyed_join_ignores_input_order(self):
        result = aligned_scores(self.frame, self.data.iloc[::-1], PRIMARY[0])
        self.assertEqual(result.tolist(), [0, -1])

    def test_duplicate_and_unknown_predictions_rejected(self):
        with self.assertRaises(ValueError):
            aligned_scores(self.frame, self.data.iloc[[1, 1]], PRIMARY[0])
        with self.assertRaises(ValueError):
            aligned_scores(self.frame, self.data.assign(dataset='wrong'), PRIMARY[0])

    def test_only_known_identity_omissions_are_allowed(self):
        with self.assertRaises(ValueError):
            aligned_scores(self.frame, self.data.iloc[:1], PRIMARY[4])
        with self.assertRaises(ValueError):
            aligned_scores(self.frame, self.data.iloc[1:], PRIMARY[0])
        self.assertEqual(aligned_scores(self.frame, self.data.iloc[1:], PRIMARY[4]).tolist(), [0, -1])

    def test_changed_measurements_rejected(self):
        with self.assertRaises(ValueError):
            aligned_scores(self.frame, self.data.assign(experimental_strength=[0, 4]), PRIMARY[2])

    def test_incomplete_corrected_run_rejected(self):
        with self.assertRaises(ValueError):
            replace_corrected(self.data, self.data, PRIMARY)
        with self.assertRaises(ValueError):
            verify_population(self.data)


class ReferenceTests(unittest.TestCase):
    def test_assembly_contacts(self):
        self.assertEqual(study_spec('AbAgym_VEGF_2017b_G6')['expected'], 'CD')
        self.assertEqual(study_spec('AbDesign_1BJ1')['expected'], 'VW')
        self.assertEqual(study_spec('AbDesign_7KF0')['expected'], 'CV')
        with self.assertRaises(ValueError):
            study_spec('unknown')

    def test_contact_cutoff(self):
        antibody = np.array([[0, 0, 0]])
        target = np.array([[4.99, 0, 0], [5.01, 0, 0]])
        self.assertEqual(contacts(antibody, target), 1)

    def test_insertion_codes_are_not_collapsed(self):
        with TemporaryDirectory() as folder:
            path = Path(folder)/'test.pdb'
            path.write_text('ATOM      1  CA  ALA H  10 \nATOM      2  CA  GLY H  10A\n')
            self.assertEqual(coordinates(path), {('H', 10, ' '): 'A', ('H', 10, 'A'): 'G'})

    def test_atom_digest_does_not_ignore_residue_changes(self):
        first = atom_digest({'H': ['ATOM      1  CA  ALA H  10 ']})
        self.assertEqual(first, atom_digest({'H': ['ATOM      2  CA  ALA H  10 ']}))
        self.assertNotEqual(first, atom_digest({'H': ['ATOM      1  CA  GLY H  10 ']}))


if __name__ == '__main__':
    unittest.main()
