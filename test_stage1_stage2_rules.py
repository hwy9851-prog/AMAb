#!/usr/bin/env python3
"""Regression tests for Stage 1 antigen and Stage 2 VH/VL pairing rules."""

import os
import sys
import unittest



from build_entries import antigen_exclusion_reason
from classify_and_pair import deduplicate_antigen_sequences, find_vl_partner_by_proximity
from group_and_dedup import group_by_structure
from pdb_utils import rcsb_fasta_records
import numpy as np


VH_A = "V" * 100


def antibody_chain(pdb_code, chain_id, domain_type, sequence):
    locus = "IGH" if domain_type == "VH" else "IGK"
    return {
        "pdb_code": pdb_code,
        "chain_id": chain_id,
        "rcsb_sequence": sequence,
        "rcsb_seq_length": len(sequence),
        "is_antibody_chain": True,
        "riot_result": {
            "is_antibody": True,
            "domains": [{
                "type": domain_type,
                "v_allele": f"{locus}V1*01",
                "j_allele": f"{locus}J1*01",
                "locus": locus,
                "riot_query_aligned": sequence,
            }],
        },
    }


def antigen_chain(pdb_code, chain_id, length):
    return {
        "pdb_code": pdb_code,
        "chain_id": chain_id,
        "rcsb_sequence": "A" * length,
        "rcsb_seq_length": length,
        "is_antibody_chain": False,
        "riot_result": {"is_antibody": False, "domains": []},
    }


class Stage1AntigenRulesTests(unittest.TestCase):
    def test_excludes_when_every_antigen_is_shorter_than_five(self):
        chains = [antibody_chain("TEST", "H", "VH", VH_A), antigen_chain("TEST", "A", 4)]
        self.assertEqual(antigen_exclusion_reason(chains), "all_antigen_chains_under_5_aa")

    def test_keeps_antigen_of_exactly_five_residues(self):
        chains = [antibody_chain("TEST", "H", "VH", VH_A), antigen_chain("TEST", "A", 5)]
        self.assertIsNone(antigen_exclusion_reason(chains))


class Stage2PairingRulesTests(unittest.TestCase):
    def test_nearest_light_chain(self):
        points = np.zeros((7, 3))
        cache = {'H': {'ca': points}, 'L': {'ca': points + 2}, 'B': {'ca': points + 30}}
        self.assertEqual(find_vl_partner_by_proximity('H', ['B', 'L'], cache), ('L', 49))

    def test_no_distant_partner(self):
        points = np.zeros((7, 3))
        cache = {'H': {'ca': points}, 'L': {'ca': points + 30}}
        self.assertIsNone(find_vl_partner_by_proximity('H', ['L'], cache))

    def test_repeated_copy_not_repeated_chain(self):
        self.assertEqual(deduplicate_antigen_sequences(['D', 'C', 'C'], {'C': 'Q'*96, 'D': 'Q'*99}), ['D', 'C'])

    def test_different_structures_do_not_merge(self):
        groups = group_by_structure([{'pdb_code': 'DEPA'}, {'pdb_code': 'DEPB'}])
        self.assertEqual(len(groups), 2)

    def test_current_cache_preserves_author_ids(self):
        records = rcsb_fasta_records({'fasta_records': [dict(sequence='ABCDE', chain_ids=['B[auth C]', 'D'])]})
        self.assertEqual(records[0]['chain_ids'], ['C', 'D'])
