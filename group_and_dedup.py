#!/usr/bin/env python3
"""Stage 3: V/J grouping, exact deduplication, and antigen grouping proposals.

Reads stage2_ab_entries.json (authoritative AbEntries from Stage 2).
Groups within a PDB by normalized V/J alleles, performs exact duplicate detection using the
sliding-window algorithm in seq_compare.py, and proposes antigen-based grouping
for manual review when antibody sequences differ but antigens are similar.

Key v8 design:
  - Allele normalization: strip *XX suffixes so IGHV3-23*01 and *02 group together
  - Exact dedup uses seq_compare.exact_v_region_match() — sliding window, not Biopython
  - Type-specific comparison pools: Fab/VHH/scFv/VL-only never compared across types
  - Antigen similarity >90% → grouping proposal for manual review (NOT auto-exclude)
  - Complete-linkage clustering prevents transitive false-grouping
  - Count invariant enforced: every Stage 2 AbEntry appears in exactly one output

Output:
  stage3_unique_entries.json       — unique reps + independent singletons + proposal members
  stage3_duplicate_groups.json     — exact duplicate groups with alignment metadata
  stage3_grouping_proposals.json   — antigen-similarity proposals for manual review
  stage3_allele_assignment_conflicts.json — conflicting allele calls on identical sequences
  stage3_sequence_quality_manual_review.json — entries with missing/failed sequences
  stage3_stats.json               — count invariant verification
"""

import argparse
import json
import os
import sys
from collections import defaultdict

from pdb_utils import write_json
from seq_compare import (
    exact_v_region_match,
    antigen_set_similarity,
    complete_linkage_proposal_groups,
    normalize_allele,
    build_vj_group_key,
)


# ─── Allele Conflict Detection ────────────────────────────────────────

def detect_allele_conflicts(entries_in_group):
    """Cross-group audit: identical sequences but different V/J allele calls.

    If two entries have the same VH AND VL sequences but RIOT assigned them
    different alleles, this is an allele assignment conflict → manual review.

    Returns list of conflict records.
    """
    conflicts = []
    seq_to_alleles = defaultdict(list)

    for entry in entries_in_group:
        vh_seq = entry.get('vh_v_region_sequence', '') or ''
        vl_seq = entry.get('vl_v_region_sequence', '') or ''
        seq_key = (vh_seq, vl_seq)

        allele_call = (
            entry.get('vh_v_allele', ''),
            entry.get('vh_j_allele', ''),
            entry.get('vl_v_allele', ''),
            entry.get('vl_j_allele', ''),
        )
        seq_to_alleles[seq_key].append({
            'entry': entry,
            'allele_call': allele_call,
        })

    for seq_key, callers in seq_to_alleles.items():
        unique_calls = set(c['allele_call'] for c in callers)
        if len(unique_calls) > 1:
            # Same sequence, different allele calls — conflict!
            vh_seq, vl_seq = seq_key
            conflicts.append({
                'vh_sequence': vh_seq[:80] + '...' if len(vh_seq) > 80 else vh_seq,
                'vl_sequence': vl_seq[:80] + '...' if len(vl_seq) > 80 else vl_seq,
                'distinct_allele_calls': [list(c['allele_call']) for c in callers],
                'entries_involved': [c['entry']['ab_entry_id'] for c in callers],
                'conflict_type': 'identical_sequence_different_alleles',
            })

    return conflicts


# ─── V/J Grouping ─────────────────────────────────────────────────────

def group_by_vj_alleles(ab_entries):
    """Group AbEntries by normalized V/J alleles.

    Normalization strips *XX suffixes: IGHV3-23*01 and IGHV3-23*02 → IGHV3-23.
    Also separates by antibody type so Fab/VHH/scFv never mix.

    Returns dict mapping (type, vj_key) -> list of entries.
    """
    groups = defaultdict(list)
    ungroupable = []

    for entry in ab_entries:
        ab_type = entry.get('antibody_type', 'fab')
        try:
            vj_key = build_vj_group_key(entry)
        except Exception:
            ungroupable.append(entry)
            continue

        group_id = (ab_type, vj_key)
        groups[group_id].append(entry)

    if ungroupable:
        # Entries with no V/J info go into a special group
        for entry in ungroupable:
            ab_type = entry.get('antibody_type', 'unknown')
            groups[(ab_type, ('UNKNOWN', 'UNKNOWN', 'UNKNOWN', 'UNKNOWN'))].append(entry)

    return dict(groups)


# ─── Exact Deduplication Within Each V/J Group ────────────────────────

def _deduplicate_within_group_legacy(entries, ab_type):
    """Perform exact duplicate detection within one V/J group.

    Uses seq_compare.exact_v_region_match() for sliding-window comparison.
    Fab entries require BOTH VH and VL to pass. VHH requires only VH.

    Returns:
        duplicate_groups: list of dicts with representative, members, alignment info
        non_duplicates: list of entries that are genuine unique variants
    """
    # Separate entries by sequence quality — never auto-dedup entries with missing sequences
    good_entries = []
    poor_quality = []

    for entry in entries:
        # Entries flagged for manual review must NOT enter automatic deduplication
        if entry.get('needs_manual_review'):
            poor_quality.append(entry)
            continue

        vh_seq = entry.get('vh_v_region_sequence', '') or ''
        vl_seq = entry.get('vl_v_region_sequence', '') or ''

        if ab_type == 'fab':
            # Both VH and VL must be present and reasonably long
            if len(vh_seq) >= 50 and len(vl_seq) >= 40:
                good_entries.append(entry)
            else:
                poor_quality.append(entry)
        elif ab_type in ('vhh', 'vh_only'):
            if len(vh_seq) >= 50:
                good_entries.append(entry)
            else:
                poor_quality.append(entry)
        elif ab_type == 'vl_only':
            if len(vl_seq) >= 40:
                good_entries.append(entry)
            else:
                poor_quality.append(entry)
        elif ab_type == 'scfv':
            if len(vh_seq) >= 50 and len(vl_seq) >= 40:
                good_entries.append(entry)
            else:
                poor_quality.append(entry)
        else:
            poor_quality.append(entry)

    # ── Pairwise comparison within good entries ────────────────────────
    # Phase 1: Exact string match via hash grouping — O(n), catches trivial dups
    n = len(good_entries)
    is_dup_of = {}  # entry_idx -> rep_idx

    def get_seqs(entry):
        vh = (entry.get('vh_v_region_sequence', '') or '')
        vl = (entry.get('vl_v_region_sequence', '') or '')
        return vh, vl

    if ab_type == 'fab':
        seq_key = lambda e: get_seqs(e)
    elif ab_type in ('vhh', 'vh_only'):
        seq_key = lambda e: (get_seqs(e)[0],)
    elif ab_type == 'vl_only':
        seq_key = lambda e: (get_seqs(e)[1],)
    elif ab_type == 'scfv':
        seq_key = lambda e: get_seqs(e)
    else:
        seq_key = lambda e: ('', '')

    # Hash-based exact match — O(n)
    seq_to_idx = {}
    for i in range(n):
        key = seq_key(good_entries[i])
        if key[0] and key[-1]:  # non-empty
            if key in seq_to_idx:
                is_dup_of[i] = seq_to_idx[key]
            else:
                seq_to_idx[key] = i

    # Phase 2: Sliding window only for entries NOT already matched by exact hash
    # Build length buckets to pre-filter impossible pairs
    remaining = [i for i in range(n) if i not in is_dup_of]

    # Pre-filter: two sequences can overlap by >=80 only if
    # len(a) + len(b) >= 160 (for same type V-regions ~120 AA this almost always holds,
    # but it catches truncated fragments cheaply)
    def vh_len(i):   return len(good_entries[i].get('vh_v_region_sequence', '') or '')
    def vl_len(i):   return len(good_entries[i].get('vl_v_region_sequence', '') or '')

    comparisons = 0
    for ii in range(len(remaining)):
        i = remaining[ii]
        for jj in range(ii + 1, len(remaining)):
            j = remaining[jj]

            # Length pre-filter: max overlap = min(len_a, len_b), must be >= 80
            if ab_type == 'fab':
                if min(vh_len(i), vh_len(j)) < 80 or min(vl_len(i), vl_len(j)) < 80:
                    continue
                vh_match, _ = exact_v_region_match(
                    good_entries[i].get('vh_v_region_sequence', '') or '',
                    good_entries[j].get('vh_v_region_sequence', '') or '',
                    diagnostics=False)
                if not vh_match:
                    continue
                vl_match, _ = exact_v_region_match(
                    good_entries[i].get('vl_v_region_sequence', '') or '',
                    good_entries[j].get('vl_v_region_sequence', '') or '',
                    diagnostics=False)
                pair_ok = vh_match and vl_match

            elif ab_type in ('vhh', 'vh_only'):
                if min(vh_len(i), vh_len(j)) < 80:
                    continue
                vh_match, _ = exact_v_region_match(
                    good_entries[i].get('vh_v_region_sequence', '') or '',
                    good_entries[j].get('vh_v_region_sequence', '') or '',
                    diagnostics=False)
                pair_ok = vh_match

            elif ab_type == 'vl_only':
                if min(vl_len(i), vl_len(j)) < 80:
                    continue
                vl_match, _ = exact_v_region_match(
                    good_entries[i].get('vl_v_region_sequence', '') or '',
                    good_entries[j].get('vl_v_region_sequence', '') or '',
                    diagnostics=False)
                pair_ok = vl_match

            elif ab_type == 'scfv':
                if min(vh_len(i), vh_len(j)) < 80 or min(vl_len(i), vl_len(j)) < 80:
                    continue
                vh_match, _ = exact_v_region_match(
                    good_entries[i].get('vh_v_region_sequence', '') or '',
                    good_entries[j].get('vh_v_region_sequence', '') or '',
                    diagnostics=False)
                if not vh_match:
                    continue
                vl_match, _ = exact_v_region_match(
                    good_entries[i].get('vl_v_region_sequence', '') or '',
                    good_entries[j].get('vl_v_region_sequence', '') or '',
                    diagnostics=False)
                pair_ok = vh_match and vl_match
            else:
                pair_ok = False

            comparisons += 1
            if pair_ok:
                rep_i = i
                while rep_i in is_dup_of:
                    rep_i = is_dup_of[rep_i]
                rep_j = j
                while rep_j in is_dup_of:
                    rep_j = is_dup_of[rep_j]
                if rep_i != rep_j:
                    is_dup_of[rep_j] = rep_i

    if comparisons > 0:
        print(f"    {ab_type} group size={n}: hash phase caught {len(is_dup_of)} exact dups, "
              f"{comparisons} sliding-window comparisons for rest")

    # ── Build duplicate group records ──────────────────────────────────
    # Resolve all indices to their final representative
    def resolve_rep(idx):
        while idx in is_dup_of:
            idx = is_dup_of[idx]
        return idx

    group_map = defaultdict(list)  # rep_idx -> [idx, ...]
    for i in range(n):
        rep = resolve_rep(i)
        group_map[rep].append(i)

    duplicate_groups = []
    non_duplicates = []

    for rep_idx, member_indices in group_map.items():
        if len(member_indices) > 1:
            # This is a potential duplicate group — apply complete-linkage clustering.
            # Every pair within a group must pass the V-region match test. Transitive
            # merging (A~B, B~C → A,B,C grouped) can include members that don't actually
            # match each other (A-C fails).

            candidate_entries = [good_entries[idx] for idx in member_indices]

            # Build pairwise adjacency: which pairs are exact duplicates?
            n_cand = len(candidate_entries)
            adjacent = set()
            for i in range(n_cand):
                for j in range(i + 1, n_cand):
                    ei = candidate_entries[i]
                    ej = candidate_entries[j]
                    pair_match = False

                    if ab_type == 'fab':
                        vh_m, _ = exact_v_region_match(
                            ei.get('vh_v_region_sequence', '') or '', ej.get('vh_v_region_sequence', '') or '',
                            diagnostics=False)
                        vl_m, _ = exact_v_region_match(
                            ei.get('vl_v_region_sequence', '') or '', ej.get('vl_v_region_sequence', '') or '',
                            diagnostics=False)
                        pair_match = vh_m and vl_m
                    elif ab_type in ('vhh', 'vh_only'):
                        vh_m, _ = exact_v_region_match(
                            ei.get('vh_v_region_sequence', '') or '', ej.get('vh_v_region_sequence', '') or '',
                            diagnostics=False)
                        pair_match = vh_m
                    elif ab_type == 'vl_only':
                        vl_m, _ = exact_v_region_match(
                            ei.get('vl_v_region_sequence', '') or '', ej.get('vl_v_region_sequence', '') or '',
                            diagnostics=False)
                        pair_match = vl_m
                    elif ab_type == 'scfv':
                        vh_m, _ = exact_v_region_match(
                            ei.get('vh_v_region_sequence', '') or '', ej.get('vh_v_region_sequence', '') or '',
                            diagnostics=False)
                        vl_m, _ = exact_v_region_match(
                            ei.get('vl_v_region_sequence', '') or '', ej.get('vl_v_region_sequence', '') or '',
                            diagnostics=False)
                        pair_match = vh_m and vl_m

                    if pair_match:
                        adjacent.add((i, j))

            # Find maximal clique (complete-linkage group) via Bron-Kerbosch.
            # Every member of the resulting group matches every other member.
            clique_candidates = _find_complete_linkage_groups(n_cand, adjacent)

            # Assign to largest clique first; unassigned → independent singletons
            assigned = set()
            for clique in sorted(clique_candidates, key=len, reverse=True):
                if len(clique) >= 2:
                    valid_members = [candidate_entries[i] for i in clique]
                    dup_group = {
                        'representative': valid_members[0]['ab_entry_id'],
                        'fallback_order': [m['ab_entry_id'] for m in valid_members[1:]],
                        'members': [m['ab_entry_id'] for m in valid_members],
                        'antibody_type': ab_type,
                        'member_count': len(valid_members),
                    }
                    duplicate_groups.append(dup_group)
                    non_duplicates.append(valid_members[0])  # Representative → unique list
                    assigned.update(clique)

            # Unassigned candidates become independent singletons (non-duplicates)
            for i in range(n_cand):
                if i not in assigned:
                    non_duplicates.append(candidate_entries[i])
        else:
            # Singleton — not a duplicate of anything
            non_duplicates.append(good_entries[rep_idx])

    return duplicate_groups, non_duplicates, poor_quality


def _find_complete_linkage_groups(n, adjacent):
    """Find maximal cliques using Bron-Kerbosch algorithm.

    Each clique is a complete-linkage group: every pair within the group
    has an edge (i.e., passes the V-region match test).

    Args:
        n: Number of candidate entries (0 to n-1).
        adjacent: Set of (i, j) tuples for pairs that match.

    Returns:
        List of cliques as sets of indices, sorted by size descending.
    """
    from collections import defaultdict as _dd

    adj = _dd(set)
    for i, j in adjacent:
        adj[i].add(j)
        adj[j].add(i)

    cliques = []

    def bron_kerbosch(r, p, x):
        if not p and not x:
            if len(r) >= 2:
                cliques.append(frozenset(r))
            return
        pivot = max(iter(p | x), key=lambda v: len(adj[v] & p), default=None)
        if pivot is None:
            return
        candidates = p - adj[pivot]
        for v in list(candidates):
            bron_kerbosch(r | {v}, p & adj[v], x & adj[v])
            p.remove(v)
            x.add(v)

    bron_kerbosch(set(), set(range(n)), set())
    return [set(c) for c in cliques]


# ─── Antigen Grouping Proposals ────────────────────────────────────────

MIN_DEDUP_ALIGNED = 80
def _candidate_pairs_for_sequence(entries, indices, field, window_size=MIN_DEDUP_ALIGNED):
    """Return pairs sharing an exact window, a necessary condition for a match."""
    window_to_indices = defaultdict(list)
    candidate_pairs = set()
    for idx in indices:
        sequence = entries[idx].get(field, '') or ''
        if len(sequence) < window_size:
            continue
        windows = {
            sequence[start:start + window_size]
            for start in range(len(sequence) - window_size + 1)
        }
        for window in windows:
            for prior_idx in window_to_indices[window]:
                candidate_pairs.add((prior_idx, idx))
            window_to_indices[window].append(idx)
    return candidate_pairs


def _required_sequences(entry, ab_type):
    vh = entry.get('vh_v_region_sequence', '') or ''
    vl = entry.get('vl_v_region_sequence', '') or ''
    if ab_type == 'fab':
        return (vh, vl)
    if ab_type == 'scfv':
        return (vh, vl)
    if ab_type in ('vhh', 'vh_only'):
        return (vh,)
    if ab_type == 'vl_only':
        return (vl,)
    return ()


def validate_output_partition(ab_entries, unique_entries, duplicate_groups, poor_quality):
    """Raise ValueError unless every input has exactly one Stage 3 dedup role."""
    input_ids = [entry['ab_entry_id'] for entry in ab_entries]
    if len(input_ids) != len(set(input_ids)):
        raise ValueError('Stage 2 contains duplicate ab_entry_id values')

    unique_ids = {entry['ab_entry_id'] for entry in unique_entries}
    poor_ids = {entry['ab_entry_id'] for entry in poor_quality}
    representatives = set()
    duplicate_non_reps = set()
    member_to_group = {}
    for group_index, group in enumerate(duplicate_groups):
        representative = group.get('representative', '')
        members = group.get('members', [])
        if representative not in members:
            raise ValueError(f'duplicate group {group_index} does not contain its representative')
        if len(members) != len(set(members)):
            raise ValueError(f'duplicate group {group_index} contains repeated members')
        representatives.add(representative)
        for member in members:
            if member in member_to_group:
                raise ValueError(
                    f'{member} appears in multiple duplicate groups '
                    f'({member_to_group[member]} and {group_index})'
                )
            member_to_group[member] = group_index
            if member != representative:
                duplicate_non_reps.add(member)

    if representatives - unique_ids:
        raise ValueError('one or more duplicate representatives are missing from unique entries')
    if unique_ids & duplicate_non_reps:
        raise ValueError('duplicate non-representatives also appear in unique entries')
    if poor_ids & (unique_ids | set(member_to_group)):
        raise ValueError('manual-review entries overlap automatic deduplication outputs')

    input_set = set(input_ids)
    accounted_for = unique_ids | duplicate_non_reps | poor_ids
    if accounted_for != input_set:
        missing = sorted(input_set - accounted_for)
        unexpected = sorted(accounted_for - input_set)
        raise ValueError(
            f'Stage 3 partition mismatch: missing={missing[:10]}, '
            f'unexpected={unexpected[:10]}'
        )
    return True


def deduplicate_within_group(entries, ab_type):
    """Deduplicate one V/J group using the type-specific sequence policy.

    All architectures use Smith-Waterman local alignment. scFv entries compare
    their VH and VL V-region sequences separately and require 100% identity for
    both domains; linker and constant-region sequence never participates.
    """
    good_entries = []
    poor_quality = []
    for entry in entries:
        if entry.get('needs_manual_review'):
            poor_quality.append(entry)
            continue
        vh_seq = entry.get('vh_v_region_sequence', '') or ''
        vl_seq = entry.get('vl_v_region_sequence', '') or ''
        if ab_type in ('fab', 'scfv'):
            is_good = len(vh_seq) >= 50 and len(vl_seq) >= 40
        elif ab_type in ('vhh', 'vh_only'):
            is_good = len(vh_seq) >= 50
        elif ab_type == 'vl_only':
            is_good = len(vl_seq) >= 40
        else:
            is_good = False
        (good_entries if is_good else poor_quality).append(entry)

    n = len(good_entries)
    exact_key_to_rep = {}
    rep_to_members = defaultdict(list)
    representative_indices = []
    for i, entry in enumerate(good_entries):
        sequences = _required_sequences(entry, ab_type)
        eligible = sequences and all(len(seq) >= MIN_DEDUP_ALIGNED for seq in sequences)
        key = sequences if eligible else ('SHORT_OR_INVALID', i)
        if key in exact_key_to_rep:
            rep_to_members[exact_key_to_rep[key]].append(i)
        else:
            exact_key_to_rep[key] = i
            representative_indices.append(i)
            rep_to_members[i].append(i)

    vh_candidates = _candidate_pairs_for_sequence(
        good_entries, representative_indices, 'vh_v_region_sequence'
    )
    vl_candidates = _candidate_pairs_for_sequence(
        good_entries, representative_indices, 'vl_v_region_sequence'
    )
    if ab_type in ('fab', 'scfv'):
        candidate_pairs = vh_candidates & vl_candidates
    elif ab_type in ('vhh', 'vh_only'):
        candidate_pairs = vh_candidates
    elif ab_type == 'vl_only':
        candidate_pairs = vl_candidates
    else:
        candidate_pairs = set()

    adjacent = defaultdict(set)
    comparisons = 0
    for i, j in sorted(candidate_pairs):
        pair_ok = True
        for seq_i, seq_j in zip(
            _required_sequences(good_entries[i], ab_type),
            _required_sequences(good_entries[j], ab_type),
        ):
            sequence_match, _ = exact_v_region_match(
                seq_i,
                seq_j,
                min_aligned=MIN_DEDUP_ALIGNED,
                diagnostics=False,
            )
            comparisons += 1
            if not sequence_match:
                pair_ok = False
                break
        if pair_ok:
            adjacent[i].add(j)
            adjacent[j].add(i)

    duplicate_groups = []
    non_duplicates = []
    unassigned = set(representative_indices)
    for seed in representative_indices:
        if seed not in unassigned:
            continue
        group_reps = [seed]
        for candidate in sorted(adjacent[seed] & unassigned):
            if all(candidate in adjacent[member] for member in group_reps):
                group_reps.append(candidate)
        unassigned.difference_update(group_reps)

        member_indices = [
            member_idx
            for rep_idx in group_reps
            for member_idx in rep_to_members[rep_idx]
        ]
        member_entries = [good_entries[idx] for idx in member_indices]
        if len(member_entries) > 1:
            duplicate_groups.append({
                'representative': member_entries[0]['ab_entry_id'],
                'fallback_order': [entry['ab_entry_id'] for entry in member_entries[1:]],
                'members': [entry['ab_entry_id'] for entry in member_entries],
                'antibody_type': ab_type,
                'member_count': len(member_entries),
            })
        non_duplicates.append(member_entries[0])

    exact_duplicates = n - len(representative_indices)
    if n > 100 or exact_duplicates or comparisons:
        print(
            f"    {ab_type} group size={n}: exact-hash duplicates={exact_duplicates}, "
            f"indexed candidate pairs={len(candidate_pairs)}, "
            f"sequence comparisons={comparisons}"
        )
    return duplicate_groups, non_duplicates, poor_quality


def build_chain_seq_map(entries):
    """Build chain_id -> sequence map for antigen comparison.

    At this stage we don't have structure-level antigen sequences yet.
    We use candidate_antigen_chains from Stage 2 SAbDab annotations as placeholders.
    The actual antigen similarity computation happens with real sequences in Stage 5.

    For now, return an empty map — proposal grouping is deferred to Stage 5
    where we have verified contacting antigen chains with real sequences.
    """
    # Placeholder: at Stage 3, we don't yet have per-chain antigen sequences
    # from structures. The candidate_antigen_chains field has chain IDs but not
    # sequences. Real antigen comparison happens in Stage 5 after proximity verification.
    return {}


def propose_antigen_groupings(non_duplicates):
    """Identify entries with potentially similar antigens for downstream review.

    At Stage 3, we flag entries that share V/J alleles and have candidate antigen
    chains listed — the actual sequence comparison is deferred to Stage 5 where
    we have verified structural data.

    Returns list of proposal records.
    """
    # Group non-duplicates by normalized V/J key for proposal purposes
    vj_to_entries = defaultdict(list)
    for entry in non_duplicates:
        try:
            vj_key = build_vj_group_key(entry)
        except Exception:
            continue

        # Only propose grouping when there are multiple entries with candidate antigens
        if entry.get('candidate_antigen_chains'):
            vj_to_entries[vj_key].append(entry)

    def v_region_fasta(entry):
        """Return the available V-region sequence(s) in review-ready FASTA."""
        records = []
        for chain_label, field_name in (
            ('VH', 'vh_v_region_sequence'),
            ('VL', 'vl_v_region_sequence'),
        ):
            sequence = entry.get(field_name, '') or ''
            if sequence:
                records.append(
                    f">{entry['ab_entry_id']}|{entry.get('pdb_code', '')}|{chain_label}\n{sequence}"
                )
        return '\n'.join(records)

    proposals = []
    for vj_key, entries in vj_to_entries.items():
        if len(entries) < 2:
            continue

        # Multiple unique entries with same V/J and antigen chains → proposal
        proposals.append({
            'vj_group_key': '|'.join(str(x) for x in vj_key),
            'member_count': len(entries),
            'members': [e['ab_entry_id'] for e in entries],
            'member_v_region_fastas': {
                e['ab_entry_id']: v_region_fasta(e) for e in entries
            },
            'pdb_codes': list(set(e['pdb_code'] for e in entries)),
            'proposal_type': 'same_vj_with_antigen',
            'note': 'Antigen similarity to be verified in Stage 5 with structural data',
        })

    return proposals


# ─── Main Pipeline ──────────────────────────────────────────────────────

def group_by_structure(entries):
    """Do not merge the same antibody across complexes with different antigens."""
    deposits = defaultdict(list)
    for entry in entries:
        deposits[entry['pdb_code']].append(entry)
    result = {}
    for code, subset in deposits.items():
        for (kind, alleles), group in group_by_vj_alleles(subset).items():
            result[kind, (code, *alleles)] = group
    return result


def main():
    parser = argparse.ArgumentParser(description='Stage 3: V/J Grouping + Exact Dedup')
    parser.add_argument('--input', '-i', required=True,
                        help='Path to stage2_ab_entries.json')
    parser.add_argument('--output', '-o', required=True,
                        help='Output directory')
    args = parser.parse_args()

    os.makedirs(args.output, exist_ok=True)

    print("=" * 70)
    print("Stage 3: V/J Grouping, Exact Deduplication, Antigen Proposals")
    print("=" * 70)

    # ── Load Stage 2 AbEntries ──────────────────────────────────────────
    ab_entries = json.load(open(args.input))
    total_input = len(ab_entries)
    print(f"\nLoaded {total_input} AbEntries from Stage 2")

    # Quick type breakdown
    type_counts = defaultdict(int)
    for entry in ab_entries:
        type_counts[entry.get('antibody_type', 'unknown')] += 1
    print("Type breakdown:")
    for t, c in sorted(type_counts.items()):
        print(f"  {t}: {c}")

    # ── Step 3A: V/J Grouping with allele normalization ─────────────────
    print("\n── Step 3A: V/J Grouping (allele-normalized) ──")
    vj_groups = group_by_structure(ab_entries)
    print(f"  Formed {len(vj_groups)} V/J groups")

    # Detect allele assignment conflicts within each group
    all_allele_conflicts = []
    for group_id, entries in vj_groups.items():
        conflicts = detect_allele_conflicts(entries)
        if conflicts:
            for c in conflicts:
                c['vj_group_key'] = '|'.join(str(x) for x in group_id[1])
            all_allele_conflicts.extend(conflicts)

    if all_allele_conflicts:
        print(f"  WARNING: {len(all_allele_conflicts)} allele assignment conflict(s) detected")

    # ── Step 3B: Exact Deduplication Within Each Group ──────────────────
    print("\n── Step 3B: Exact Deduplication (sliding-window comparison) ──")

    all_duplicate_groups = []
    all_unique_entries = []
    all_poor_quality = []
    dedup_stats = defaultdict(int)

    group_count = 0
    for group_id, entries in vj_groups.items():
        ab_type, vj_key = group_id
        group_count += 1

        if len(entries) == 1:
            # Singleton — no comparison needed
            all_unique_entries.append(entries[0])
            continue

        # Log before processing large groups so we don't look stuck
        if len(entries) > 100:
            vj_key_str = '|'.join(str(x) for x in vj_key)
            print(f"    [group {group_count}/{len(vj_groups)}] LARGE: {ab_type}/{vj_key_str} "
                  f"→ {len(entries)} entries")

        dup_groups, non_dups, poor_qual = deduplicate_within_group(entries, ab_type)

        # Tag each duplicate group with its V/J key IMMEDIATELY (not after the loop)
        vj_key_str = '|'.join(str(x) for x in vj_key)
        for dg in dup_groups:
            dg['vj_group_key'] = vj_key_str

        all_duplicate_groups.extend(dup_groups)
        all_unique_entries.extend(non_dups)
        all_poor_quality.extend(poor_qual)

        dedup_stats['groups_with_comparisons'] += 1
        dedup_stats['duplicate_groups_found'] += len(dup_groups)
        dedup_stats['unique_after_dedup'] += len(non_dups)
        dedup_stats['poor_quality_skipped'] += len(poor_qual)

        # Progress logging
        if group_count % 50 == 0 or group_count == len(vj_groups):
            print(f"  Processed {group_count}/{len(vj_groups)} V/J groups "
                  f"(dups: {dedup_stats['duplicate_groups_found']}, "
                  f"unique: {dedup_stats['unique_after_dedup']})")

    # Fail closed before writing any downstream input. This checks disjoint
    # duplicate groups and exactly-one Stage 3 role for every Stage 2 entry.
    validate_output_partition(
        ab_entries,
        all_unique_entries,
        all_duplicate_groups,
        all_poor_quality,
    )

    # Assign duplicate group IDs
    for idx, dg in enumerate(all_duplicate_groups):
        dg['duplicate_group_id'] = f"DUP{idx:06d}"

    print(f"\n  Deduplication complete:")
    print(f"    V/J groups processed: {dedup_stats['groups_with_comparisons']}")
    print(f"    Exact duplicate groups: {dedup_stats['duplicate_groups_found']}")
    print(f"    Unique entries after dedup: {dedup_stats['unique_after_dedup']}")
    print(f"    Poor quality (skipped): {dedup_stats['poor_quality_skipped']}")

    # ── Step 3C: Antigen Grouping Proposals ─────────────────────────────
    print("\n── Step 3C: Antigen Grouping Proposals ──")
    proposals = propose_antigen_groupings(all_unique_entries)
    print(f"  Generated {len(proposals)} grouping proposals for Stage 5 verification")

    # ── Count Invariant Verification ────────────────────────────────────
    print("\n── Count Invariant Check ──")

    # Every Stage 2 AbEntry must appear in exactly one output category:
    #   unique representatives + duplicate non-representatives + proposal members + manual review
    unique_ids = {e['ab_entry_id'] for e in all_unique_entries}
    dup_non_rep_ids = set()
    for dg in all_duplicate_groups:
        rep = dg.get('representative', '')
        for m in dg.get('members', []):
            if m != rep:
                dup_non_rep_ids.add(m)

    proposal_member_ids = {m for p in proposals for m in p.get('members', [])}
    poor_quality_ids = {e['ab_entry_id'] for e in all_poor_quality}
    conflict_ids = set()
    for c in all_allele_conflicts:
        conflict_ids.update(c.get('entries_involved', []))

    accounted_for = unique_ids | dup_non_rep_ids | poor_quality_ids
    missing_from_accounting = set(e['ab_entry_id'] for e in ab_entries) - accounted_for

    print(f"  Stage 2 input:          {total_input}")
    print(f"  Unique representatives: {len(unique_ids)}")
    print(f"  Duplicate non-reps:     {len(dup_non_rep_ids)}")
    print(f"  Poor quality (skipped): {len(poor_quality_ids)}")

    if missing_from_accounting:
        print(f"  WARNING: {len(missing_from_accounting)} entries not accounted for!")
        for mid in sorted(missing_from_accounting)[:10]:
            print(f"    Missing: {mid}")
    else:
        print("  ✓ Count invariant satisfied — all entries accounted for")

    # ── Build stage3_unique_entries.json ────────────────────────────────
    # Contains: unique reps + independent singletons + poor-quality entries (for tracking)
    # This is the input to Stage 4 germline reversion.
    final_unique = []
    seen_ids = set()

    for entry in all_unique_entries:
        if entry['ab_entry_id'] not in seen_ids:
            final_unique.append(entry)
            seen_ids.add(entry['ab_entry_id'])

    # Also include poor-quality entries so Stage 4 can attempt germline on them
    for entry in all_poor_quality:
        if entry['ab_entry_id'] not in seen_ids:
            final_unique.append(entry)
            seen_ids.add(entry['ab_entry_id'])

    # ── Write Outputs ───────────────────────────────────────────────────
    print(f"\n{'=' * 70}")
    print("Writing outputs...")

    write_json(final_unique, os.path.join(args.output, 'stage3_unique_entries.json'))
    print(f"  Unique entries: {len(final_unique)} -> stage3_unique_entries.json")

    # Duplicate groups with full metadata
    dup_output = {
        'total_duplicate_groups': len(all_duplicate_groups),
        'groups': all_duplicate_groups,
    }
    write_json(dup_output, os.path.join(args.output, 'stage3_duplicate_groups.json'))
    print(f"  Duplicate groups: {len(all_duplicate_groups)} -> stage3_duplicate_groups.json")

    # Grouping proposals
    proposal_output = {
        'total_proposals': len(proposals),
        'proposals': proposals,
    }
    write_json(proposal_output, os.path.join(args.output, 'stage3_grouping_proposals.json'))
    print(f"  Grouping proposals: {len(proposals)} -> stage3_grouping_proposals.json")

    # Allele assignment conflicts
    if all_allele_conflicts:
        write_json(all_allele_conflicts, os.path.join(args.output, 'stage3_allele_assignment_conflicts.json'))
        print(f"  Allele conflicts: {len(all_allele_conflicts)} -> stage3_allele_assignment_conflicts.json")

    # Poor quality entries (sequence too short or missing)
    if all_poor_quality:
        write_json(all_poor_quality, os.path.join(args.output, 'stage3_sequence_quality_manual_review.json'))
        print(f"  Poor quality entries: {len(all_poor_quality)} -> stage3_sequence_quality_manual_review.json")

    # ── Stats ───────────────────────────────────────────────────────────
    stats = {
        'stage2_input_count': total_input,
        'vj_groups_formed': len(vj_groups),
        'exact_duplicate_groups': len(all_duplicate_groups),
        'unique_after_dedup': len(unique_ids),
        'poor_quality_skipped': len(poor_quality_ids),
        'grouping_proposals': len(proposals),
        'allele_conflicts': len(all_allele_conflicts),
        'count_invariant_satisfied': len(missing_from_accounting) == 0,
        'entries_written_to_stage4': len(final_unique),
    }
    write_json(stats, os.path.join(args.output, 'stage3_stats.json'))

    print(f"\n{'=' * 70}")
    print("Stage 3 Complete!")
    print(f"  V/J groups:              {stats['vj_groups_formed']}")
    print(f"  Exact duplicate groups:  {stats['exact_duplicate_groups']}")
    print(f"  Unique entries:          {stats['unique_after_dedup']}")
    print(f"  Poor quality (skipped):  {stats['poor_quality_skipped']}")
    print(f"  Grouping proposals:      {stats['grouping_proposals']}")
    print(f"  Allele conflicts:        {stats['allele_conflicts']}")
    print(f"  Count invariant OK:      {stats['count_invariant_satisfied']}")


if __name__ == "__main__":
    main()
