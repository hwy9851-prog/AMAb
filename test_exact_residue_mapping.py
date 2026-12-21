#!/usr/bin/env python3
"""Regression tests for RIOT-exact IMGT-to-structure residue mapping."""

import sys
import unittest
from pathlib import Path



from cleanup_structures import (
    build_residue_map,
    find_exact_sequence_overlap,
    find_v_region_alignment_boundaries,
    select_physical_assignment,
)
from pdb_utils import AA3_TO_1


AA1_TO_3 = {aa1: aa3 for aa3, aa1 in AA3_TO_1.items()}


class FakeResidue:
    def __init__(self, aa, resseq):
        self.id = (' ', resseq, ' ')
        self._resname = AA1_TO_3[aa]

    def get_resname(self):
        return self._resname


def fake_chain(sequence):
    return [FakeResidue(aa, index + 10) for index, aa in enumerate(sequence)]


def numbering(sequence, insertion_index=None):
    result = []
    for index, aa in enumerate(sequence):
        label = f'{index + 1}A' if index == insertion_index else str(index + 1)
        result.append({'domain_index': index, 'imgt': label, 'aa': aa})
    return result


class ExactResidueMappingTests(unittest.TestCase):
    def setUp(self):
        alphabet = 'ACDEFGHIKLMNPQRSTVWY'
        self.vh = alphabet * 5
        self.vl = alphabet[::-1] * 5

    def test_exact_overlap_accepts_terminal_truncation_only(self):
        self.assertEqual(find_exact_sequence_overlap(self.vh, 'GG' + self.vh + 'TT'),
                         (0, 2, 100))
        self.assertEqual(find_exact_sequence_overlap(self.vh, self.vh[5:]),
                         (5, 0, 95))
        mutated = self.vh[:50] + 'A' + self.vh[51:]
        self.assertIsNone(find_exact_sequence_overlap(self.vh, mutated))

    def test_v_region_boundaries_tolerate_a_missing_modeled_residue(self):
        structural = 'CC' + self.vh[:40] + self.vh[41:] + 'CONSTANT'
        self.assertEqual(
            find_v_region_alignment_boundaries(self.vh, structural),
            (2, 101),
        )

    def test_builds_full_vh_map_and_preserves_insertion_label(self):
        structural = 'GG' + self.vh + 'TT'
        entry = {
            'vh_v_region_sequence': self.vh,
            'vh_imgt_numbering': numbering(self.vh, insertion_index=51),
        }
        result = build_residue_map(
            'X_Ab001', 'H', None, [], {'H': fake_chain(structural)}, {},
            None, None, {'H': structural}, entry=entry,
            antibody_type='vh_only',
        )
        self.assertEqual(result['vh_numbering_source'], 'riot_exact')
        self.assertEqual(len(result['vh_residue_map']), 100)
        self.assertIn('52A', result['vh_residue_map'])
        self.assertEqual(result['vh_residue_map']['1']['canonical_index'], 2)

    def test_realigns_numbering_with_extra_terminal_residue(self):
        structural = self.vh + 'TT'
        shifted_numbering = numbering('A' + self.vh)
        entry = {
            'vh_v_region_sequence': self.vh,
            'vh_imgt_numbering': shifted_numbering,
        }
        result = build_residue_map(
            'Z_Ab001', 'H', None, [], {'H': fake_chain(structural)}, {},
            None, None, {'H': structural}, entry=entry,
            antibody_type='vh_only',
        )
        self.assertEqual(result['vh_numbering_source'], 'riot_exact')
        self.assertEqual(len(result['vh_residue_map']), 100)
        self.assertIn('2', result['vh_residue_map'])
        self.assertNotIn('1', result['vh_residue_map'])
        self.assertEqual(result['vh_residue_map']['2']['domain_index'], 0)

    def test_scfv_maps_vh_and_vl_on_same_fused_chain(self):
        fused = self.vh + 'GGGGSGGGGS' + self.vl
        entry = {
            'vh_v_region_sequence': self.vh,
            'vl_v_region_sequence': self.vl,
            'vh_imgt_numbering': numbering(self.vh),
            'vl_imgt_numbering': numbering(self.vl),
        }
        result = build_residue_map(
            'Y_Ab001', 'A', None, [], {'A': fake_chain(fused)}, {},
            None, None, {'A': fused}, entry=entry, antibody_type='scfv',
        )
        self.assertEqual(result['vh_numbering_source'], 'riot_exact')
        self.assertEqual(result['vl_numbering_source'], 'riot_exact')
        self.assertEqual(len(result['vh_residue_map']), 100)
        self.assertEqual(len(result['vl_residue_map']), 100)
        self.assertEqual(result['vl_residue_map']['1']['canonical_index'], 110)

    def test_uses_stage2_physical_candidate_retained_by_stage3(self):
        entry = {
            'antibody_type': 'fab',
            'physical_chain_candidates': [
                {'h_chain': 'missing', 'l_chain': 'L'},
                {'h_chain': 'H', 'l_chain': 'L', 'antigen_chains': ['A']},
            ],
            'candidate_antigen_chains': ['wrong_copy', 'A'],
        }
        vh, vl, antigen, error = select_physical_assignment(
            entry, {'H': object(), 'L': object(), 'A': object()}
        )
        self.assertEqual((vh, vl, antigen, error), ('H', 'L', ['A'], None))

    def test_rejects_physical_candidate_without_antigen(self):
        entry = {
            'antibody_type': 'vh_only',
            'physical_chain_candidates': [
                {'h_chain': 'H', 'l_chain': None, 'antigen_chains': []},
            ],
        }
        self.assertEqual(
            select_physical_assignment(entry, {'H': object()}),
            (None, None, [], 'No Stage 2 physical chain candidate has a validated antigen chain'),
        )


if __name__ == '__main__':
    unittest.main()
