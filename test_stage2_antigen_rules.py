"""Regression tests for Stage 2 alternative SAAINT antigen criteria."""

import os
import sys
import unittest
from unittest.mock import patch



from classify_and_pair import (
    deduplicate_antigen_sequences,
    find_antigen_chains,
)


class Stage2AntigenRulesTests(unittest.TestCase):
    candidate = [{
        "chain_id": "A",
        "sequence": "A" * 20,
        "seq_length": 20,
        "is_antibody_chain": False,
    }]

    def validated_candidates(self, total_interface, cdr_interface):
        with (
            patch(
                "classify_and_pair.chains_in_contact_cached",
                return_value=True,
            ),
            patch(
                "classify_and_pair.count_interface_residues",
                return_value=total_interface,
            ),
            patch(
                "classify_and_pair.count_cdr_interface_residues",
                return_value=cdr_interface,
            ),
        ):
            return find_antigen_chains(["H", "L"], self.candidate, {}, None, None)

    def test_total_interface_rule_alone_is_sufficient(self):
        self.assertEqual(self.validated_candidates(5, 0), ["A"])

    def test_cdr_interface_rule_alone_is_sufficient(self):
        self.assertEqual(self.validated_candidates(0, 5), ["A"])

    def test_cdr_fraction_rule_alone_is_sufficient(self):
        self.assertEqual(self.validated_candidates(4, 1), ["A"])

    def test_candidate_fails_when_no_interface_rule_is_met(self):
        self.assertEqual(self.validated_candidates(4, 0), [])

    def test_antigen_dedup_keeps_one_repeated_physical_chain_id(self):
        self.assertEqual(
            deduplicate_antigen_sequences(["A", "A"], {"A": "ACDEFG"}),
            ["A"],
        )

    def test_cdr_mask_uses_physical_chain_id_not_fasta_chain_id(self):
        vh_entry = {"chain_id": "FASTA_H", "riot_result": {"domains": []}}
        with (
            patch(
                "classify_and_pair.chains_in_contact_cached",
                return_value=True,
            ),
            patch(
                "classify_and_pair.count_interface_residues",
                return_value=4,
            ),
            patch(
                "classify_and_pair.build_cdr_mask_by_residue_index",
                return_value=[True],
            ),
            patch(
                "classify_and_pair.count_cdr_interface_residues",
                return_value=1,
            ) as cdr_count,
        ):
            self.assertEqual(
                find_antigen_chains(["H"], self.candidate, {}, vh_entry, None),
                ["A"],
            )
        self.assertIn("H", cdr_count.call_args.args[3])
        self.assertNotIn("FASTA_H", cdr_count.call_args.args[3])


if __name__ == "__main__":
    unittest.main()
