"""Regression tests for the Stage 2 physical-chain mismatch cutoff."""

import os
import sys
import unittest
from unittest.mock import patch


from classify_and_pair import (
    match_fasta_to_physical_chains,
    smith_waterman_local_with_alignment,
)


def vh_entry(sequence):
    return {
        "chain_id": "H",
        "riot_result": {
            "domains": [{"type": "VH", "riot_query_aligned": sequence}],
        },
    }


class SequenceMatchThresholdTests(unittest.TestCase):
    def test_more_than_two_substitutions_is_rejected(self):
        sequence = "A" * 60
        alignment = (65.3, 60, 39, 21, 0, sequence, sequence)
        with patch(
            "classify_and_pair.smith_waterman_local_with_alignment",
            return_value=alignment,
        ):
            result = match_fasta_to_physical_chains(
                {sequence: [vh_entry(sequence)]}, {"B": sequence}, {}, {}, "vh"
            )
        self.assertEqual(result[0]["chain_matches"], [])

    def test_two_substitutions_with_gaps_is_retained(self):
        sequence = "A" * 60
        alignment = (80.0, 60, 48, 2, 10, sequence, sequence)
        with patch(
            "classify_and_pair.smith_waterman_local_with_alignment",
            return_value=alignment,
        ):
            result = match_fasta_to_physical_chains(
                {sequence: [vh_entry(sequence)]}, {"B": sequence}, {}, {}, "vh"
            )
        self.assertEqual([match["chain_id"] for match in result[0]["chain_matches"]], ["B"])

    def test_local_alignment_treats_7lxw_style_deletion_as_gaps_not_substitutions(self):
        import random
        fasta = "".join(random.Random(43).choices("ACDEFGHIKLMNPQRSTVWY", k=88))
        structure = fasta[:9] + fasta[24:45] + fasta[48:]

        result = smith_waterman_local_with_alignment(fasta, structure)

        self.assertEqual(result[3], 0)  # substitutions
        self.assertGreaterEqual(result[2], 60)  # exact matched residues
        self.assertGreater(result[4], 0)  # structural deletion is represented as gaps


if __name__ == "__main__":
    unittest.main()
