#!/usr/bin/env python3
"""Regression tests for RIOT domain sequence propagation into scFv AbEntries."""

import sys
import unittest
from pathlib import Path
from types import SimpleNamespace



from build_entries import _domain_result_to_dict
from classify_and_pair import (
    build_fingerprint,
    get_imgt_numbering,
    get_v_region_sequence,
)


class ScfvSequencePropagationTests(unittest.TestCase):
    def test_riot5_domain_sequence_and_imgt_mapping_are_preserved(self):
        result = SimpleNamespace(
            locus="igk",
            v_call="IGKV2-28*01",
            j_call="IGKJ4*01",
            sequence_alignment_aa="DIVMTQ" + "L" * 106,
            primary_sequence_aa="",
            sequence_aa="GGSDIVMTQ" + "L" * 106,
            positional_scheme_mapping={3: "1", 4: "2", 5: "3"},
            query_coverage=None,
            v_coverage=None,
            score=None,
        )

        domain = _domain_result_to_dict(result, "vl", chain_offset=133)

        self.assertEqual(domain["type"], "VL")
        self.assertTrue(domain["riot_query_aligned"].startswith("DIVMTQ"))
        self.assertEqual(domain["imgt_numbering"][0], {
            "aa": "D",
            "imgt": "1",
            "query_index": 3,
            "chain_sequence_index": 136,
        })
        self.assertEqual(domain["chain_sequence_start"], 136)

    def test_stage2_uses_separate_vh_and_vl_domains_for_scfv(self):
        vh_sequence = "V" * 121
        vl_sequence = "L" * 112
        chain_entry = {
            "rcsb_sequence": vh_sequence + "GGGGSGGGGS" + vl_sequence,
            "riot_result": {
                "is_antibody": True,
                "domains": [
                    {
                        "type": "VH",
                        "v_allele": "IGHV3-48*01",
                        "j_allele": "IGHJ6*02",
                        "riot_query_aligned": vh_sequence,
                    },
                    {
                        "type": "VL",
                        "v_allele": "IGKV2-28*01",
                        "j_allele": "IGKJ4*01",
                        "riot_query_aligned": vl_sequence,
                    },
                ],
            },
        }

        self.assertEqual(get_v_region_sequence(chain_entry, "vh"), vh_sequence)
        self.assertEqual(get_v_region_sequence(chain_entry, "vl"), vl_sequence)
        fingerprint = build_fingerprint(chain_entry, chain_entry)
        self.assertEqual(fingerprint[2], vh_sequence)
        self.assertEqual(fingerprint[5], vl_sequence)
        self.assertNotEqual(fingerprint[2], fingerprint[5])

    def test_numbering_is_aligned_when_riot_includes_terminal_residue(self):
        sequence = 'VQLVQSGSELKK' + 'A' * 107
        numbered_sequence = 'A' + sequence
        entry = {
            'riot_result': {
                'is_antibody': True,
                'domains': [{
                    'type': 'VH',
                    'riot_query_aligned': sequence,
                    'imgt_numbering': [
                        {'aa': aa, 'imgt': str(index + 1),
                         'chain_sequence_index': index}
                        for index, aa in enumerate(numbered_sequence)
                    ],
                }],
            },
        }
        result = get_imgt_numbering(entry, 'vh')
        self.assertEqual(len(result), len(sequence))
        self.assertEqual(result[0], {'domain_index': 0, 'imgt': '2', 'aa': 'V'})
        self.assertEqual(''.join(item['aa'] for item in result), sequence)


if __name__ == "__main__":
    unittest.main()
