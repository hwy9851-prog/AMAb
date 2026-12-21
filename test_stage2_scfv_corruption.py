#!/usr/bin/env python3
"""Regression tests for scFv CDR-corruption detection."""

import sys
import unittest
from pathlib import Path



from classify_and_pair import check_chain_corruption


class ScfvCorruptionTests(unittest.TestCase):
    def test_counts_cdr_residues_outside_local_alignment(self):
        """Local alignment must not hide unmodeled CDR residues at its ends."""
        cdr_mask = [True, True, True, True] + [False] * 10

        corrupted, missing = check_chain_corruption(
            "EFGHIJKLMN", "EFGHIJKLMN", cdr_mask,
            fasta_start=4, fasta_end=14, fasta_length=14,
        )

        self.assertTrue(corrupted)
        self.assertEqual(missing, 4)


if __name__ == "__main__":
    unittest.main()
