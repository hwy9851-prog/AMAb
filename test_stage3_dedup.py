#!/usr/bin/env python3
"""Regression tests for Stage 3 exact V-region deduplication."""

import random
import sys
import unittest
from pathlib import Path
from unittest.mock import patch



from seq_compare import exact_v_region_match
from group_and_dedup import (
    deduplicate_within_group,
    validate_output_partition,
)


AA = "ACDEFGHIKLMNPQRSTVWY"


def entry(entry_id, vh, vl, review=False):
    return {
        "ab_entry_id": entry_id,
        "vh_v_region_sequence": vh,
        "vl_v_region_sequence": vl,
        "needs_manual_review": review,
    }


class Stage3DedupTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        rng = random.Random(17)
        cls.base_vh = "".join(rng.choice(AA) for _ in range(130))
        cls.base_vl = "".join(rng.choice(AA) for _ in range(115))

    def test_fab_requires_both_vh_and_vl(self):
        changed_vl = self.base_vl[:55] + "A" + self.base_vl[56:]
        if changed_vl == self.base_vl:
            changed_vl = self.base_vl[:55] + "C" + self.base_vl[56:]
        entries = [
            entry("A", self.base_vh, self.base_vl),
            entry("B", self.base_vh, changed_vl),
        ]

        groups, unique, poor = deduplicate_within_group(entries, "fab")

        self.assertEqual(groups, [])
        self.assertEqual({item["ab_entry_id"] for item in unique}, {"A", "B"})
        self.assertEqual(poor, [])

    def test_terminal_truncations_are_duplicates(self):
        entries = [
            entry("full", self.base_vh, self.base_vl),
            entry("truncated", self.base_vh[5:-3], self.base_vl[4:-2]),
        ]

        groups, unique, _ = deduplicate_within_group(entries, "fab")

        self.assertEqual(len(groups), 1)
        self.assertEqual(groups[0]["members"], ["full", "truncated"])
        self.assertEqual([item["ab_entry_id"] for item in unique], ["full"])

    def test_scfv_v_regions_match_with_local_alignment(self):
        """The 7EW3/7W55/8G05 pattern has terminal construct offsets only."""
        vh = self.base_vh[:120]
        vl = self.base_vl[:110]
        entries = [
            entry("7EW3_Ab001", vh, vl),
            entry("7W55_Ab001", vh, vl),
            entry("8G05_Ab001", "D" + vh, "D" + vl),
        ]

        groups, unique, poor = deduplicate_within_group(entries, "scfv")

        self.assertEqual(len(groups), 1)
        self.assertEqual(groups[0]["members"], [
            "7EW3_Ab001", "7W55_Ab001", "8G05_Ab001",
        ])
        self.assertEqual([item["ab_entry_id"] for item in unique], ["7EW3_Ab001"])
        self.assertEqual(poor, [])

    def test_exact_sequences_below_minimum_alignment_are_not_deduplicated(self):
        short_vh = self.base_vh[:70]
        short_vl = self.base_vl[:70]
        entries = [entry("A", short_vh, short_vl), entry("B", short_vh, short_vl)]

        groups, unique, poor = deduplicate_within_group(entries, "fab")

        self.assertEqual(groups, [])
        self.assertEqual({item["ab_entry_id"] for item in unique}, {"A", "B"})
        self.assertEqual(poor, [])

    def test_nontransitive_matches_form_disjoint_groups(self):
        rng = random.Random(23)
        base = "".join(rng.choice(AA) for _ in range(100))
        sequences = [base[0:90], base[5:95], base[10:100]]
        entries = [entry(name, seq, seq) for name, seq in zip("ABC", sequences)]

        self.assertTrue(exact_v_region_match(sequences[0], sequences[1], diagnostics=False)[0])
        self.assertTrue(exact_v_region_match(sequences[1], sequences[2], diagnostics=False)[0])
        self.assertFalse(exact_v_region_match(sequences[0], sequences[2], diagnostics=False)[0])

        groups, unique, poor = deduplicate_within_group(entries, "fab")

        flat_members = [member for group in groups for member in group["members"]]
        self.assertEqual(len(flat_members), len(set(flat_members)))
        self.assertEqual(groups[0]["members"], ["A", "B"])
        self.assertEqual({item["ab_entry_id"] for item in unique}, {"A", "C"})
        validate_output_partition(entries, unique, groups, poor)

    def test_large_unrelated_group_avoids_pairwise_comparator(self):
        rng = random.Random(29)
        entries = [
            entry(
                str(i),
                "".join(rng.choice(AA) for _ in range(120)),
                "".join(rng.choice(AA) for _ in range(110)),
            )
            for i in range(570)
        ]

        with patch(
            "group_and_dedup.exact_v_region_match",
            wraps=exact_v_region_match,
        ) as comparator:
            groups, unique, poor = deduplicate_within_group(entries, "fab")

        self.assertEqual(groups, [])
        self.assertEqual(len(unique), 570)
        self.assertEqual(poor, [])
        self.assertEqual(comparator.call_count, 0)

    def test_large_exact_group_is_collapsed_before_comparison(self):
        entries = [entry(str(i), self.base_vh, self.base_vl) for i in range(570)]

        with patch(
            "group_and_dedup.exact_v_region_match",
            wraps=exact_v_region_match,
        ) as comparator:
            groups, unique, poor = deduplicate_within_group(entries, "fab")

        self.assertEqual(len(groups), 1)
        self.assertEqual(groups[0]["member_count"], 570)
        self.assertEqual(len(unique), 1)
        self.assertEqual(poor, [])
        self.assertEqual(comparator.call_count, 0)

    def test_partition_validation_rejects_overlapping_groups(self):
        entries = [
            entry("A", self.base_vh, self.base_vl),
            entry("B", self.base_vh, self.base_vl),
            entry("C", self.base_vh, self.base_vl),
        ]
        groups = [
            {"representative": "A", "members": ["A", "B"]},
            {"representative": "B", "members": ["B", "C"]},
        ]

        with self.assertRaisesRegex(ValueError, "multiple duplicate groups"):
            validate_output_partition(entries, [entries[0], entries[1]], groups, [])


if __name__ == "__main__":
    unittest.main()
