#!/usr/bin/env python3
"""Shared sequence comparison module for pipeline v8.

Single source of truth for all sequence comparison operations:
- exact_v_region_match(): V-region duplicate detection (Stage 3)
- antigen_set_similarity(): Antigen chain set comparison (Stage 3 proposals)

Design principles from spec:
1. Terminal overhangs/truncation are acceptable — different crystal structures
   capture different portions of the same antibody.
2. Internal mismatches, insertions, or deletions mean NOT duplicate — they
   represent genuine sequence variation (different SHM mutations).
3. Both VH AND VL must pass for Fab entries to be considered duplicates.
4. Minimum coverage and alignment length guard against spurious matches on
   very short fragments.
"""

import os
from collections import defaultdict


def smith_waterman_local_with_alignment(seq1, seq2, match_score=2,
                                        mismatch_penalty=-1, gap_penalty=-1):
    """Return a Smith-Waterman local alignment and its positions in both inputs."""
    s1, s2 = seq1.upper(), seq2.upper()
    if len(s1) < 5 or len(s2) < 5:
        return None

    dp = [[0] * (len(s2) + 1) for _ in range(len(s1) + 1)]
    best_score = end_i = end_j = 0
    for i in range(1, len(s1) + 1):
        for j in range(1, len(s2) + 1):
            diagonal = dp[i - 1][j - 1] + (match_score if s1[i - 1] == s2[j - 1]
                                             else mismatch_penalty)
            dp[i][j] = max(0, diagonal, dp[i - 1][j] + gap_penalty,
                           dp[i][j - 1] + gap_penalty)
            if dp[i][j] > best_score:
                best_score, end_i, end_j = dp[i][j], i, j

    aligned1, aligned2 = [], []
    i, j = end_i, end_j
    while i and j and dp[i][j] > 0:
        diagonal = dp[i - 1][j - 1] + (match_score if s1[i - 1] == s2[j - 1]
                                         else mismatch_penalty)
        if dp[i][j] == diagonal:
            aligned1.append(s1[i - 1])
            aligned2.append(s2[j - 1])
            i, j = i - 1, j - 1
        elif dp[i][j] == dp[i - 1][j] + gap_penalty:
            aligned1.append(s1[i - 1])
            aligned2.append('-')
            i -= 1
        else:
            aligned1.append('-')
            aligned2.append(s2[j - 1])
            j -= 1

    aligned1, aligned2 = ''.join(reversed(aligned1)), ''.join(reversed(aligned2))
    matches = sum(a == b and a != '-' for a, b in zip(aligned1, aligned2))
    mismatches = sum(a != b and a != '-' and b != '-' for a, b in zip(aligned1, aligned2))
    gaps = sum(a == '-' or b == '-' for a, b in zip(aligned1, aligned2))
    aligned_length = matches + mismatches + gaps
    identity = matches / aligned_length * 100 if aligned_length else 0.0
    return (identity, aligned_length, matches, mismatches, gaps,
            aligned1, aligned2, i, j)


# ─── V-Region Exact Duplicate Detection ──────────────────────────────

def exact_v_region_match(seq1, seq2, min_aligned=80, min_coverage=0.9, diagnostics=True):
    """Determine if two V-region sequences are exact duplicates.

    Uses a purpose-built sliding-window algorithm: slide one sequence over the
    other to find offsets where the overlapping region is 100% identical with no
    internal gaps. Terminal overhangs (different crystal truncations) are allowed;
    internal mismatches or insertions/deletions disqualify a match.

    Biopython PairwiseAligner is NOT used for this task — it optimizes for score,
    not for the binary "are terminal differences purely truncation?" question that
    V-region dedup requires.

    Args:
        seq1, seq2: Amino acid sequences to compare.
        min_aligned: Minimum aligned residues required (default 80).
        min_coverage: Minimum coverage of shorter domain (default 0.9 = 90%).
        diagnostics: If True (default), compute approximate alignment info for
            non-matching pairs. Set to False for batch processing to skip the
            second sliding-window pass and save ~50% CPU time.

    Returns:
        (is_duplicate: bool, alignment_info: dict)
        alignment_info contains: identity, aligned_length, overhangs [n, c],
        internal_gaps, coverage_of_shorter, pass_reason/fail_reason.
    """
    info = {
        'identity': 0.0,
        'aligned_length': 0,
        'overhangs': [0, 0],       # [N-term overhang, C-term overhang]
        'internal_gaps': 0,
        'coverage_of_shorter': 0.0,
        'pass_reason': '',
    }

    # Quick exact match — no alignment needed
    if seq1 == seq2:
        info['identity'] = 100.0
        info['aligned_length'] = len(seq1)
        info['coverage_of_shorter'] = 1.0

        # Still enforce minimum length — equal short strings are NOT duplicates
        if len(seq1) < min_aligned:
            info['pass_reason'] = f'exact_match_but_too_short ({len(seq1)} < {min_aligned})'
            return False, info

        info['pass_reason'] = 'exact_string_match'
        return True, info

    if not seq1 or not seq2:
        info['pass_reason'] = 'empty_sequence'
        return False, info

    # Smith-Waterman makes terminal and internal modeled-residue gaps explicit.
    result = smith_waterman_local_with_alignment(seq1, seq2)
    if result:
        identity, aligned_len, matches, mismatches, gaps, _, _, start1, start2 = result
        shorter_len = min(len(seq1), len(seq2))
        coverage = aligned_len / shorter_len if shorter_len else 0

        info['identity'] = round(identity, 1)
        info['aligned_length'] = aligned_len
        info['overhangs'] = [max(start1, start2), 0]
        info['internal_gaps'] = gaps
        info['coverage_of_shorter'] = round(coverage, 3)

        if aligned_len < min_aligned:
            info['pass_reason'] = f'insufficient_aligned_length ({aligned_len} < {min_aligned})'
            return False, info
        if coverage < min_coverage:
            info['pass_reason'] = f'insufficient_coverage ({coverage:.1%} < {min_coverage:.0%})'
            return False, info
        if identity == 100.0:
            info['pass_reason'] = 'smith_waterman_100pct_match'
            return True, info
        info['pass_reason'] = f'substitutions_or_gaps (mismatches={mismatches}, gaps={gaps})'
        return False, info

    info['pass_reason'] = 'no_sufficient_overlap'
    return False, info


def _sliding_window_exact_overlap(seq1, seq2, min_aligned=80):
    """Find the largest offset where seq1 and seq2 overlap with 0 mismatches.

    Slide seq2 across seq1 from every possible offset. For each offset, compute
    the overlapping region and check if it's 100% identical. Return the largest
    exact overlap that meets min_aligned.

    Returns (aligned_length, n_overhang, c_overhang) or None if no exact overlap
    meets the threshold.
    """
    len1 = len(seq1)
    len2 = len(seq2)

    # Offsets range from -(len2-1) to (len1-1):
    # Negative offset → seq2 starts before seq1 (seq2 has N-term overhang)
    # Positive offset → seq2 starts after seq1 (seq1 has N-term overhang)
    best_exact = None

    for offset in range(-len2 + 1, len1):
        # Overlap region: seq1[start1:end1] compared with seq2[start2:end2]
        start1 = max(0, offset)
        end1 = min(len1, len2 + offset)
        overlap_len = end1 - start1

        if overlap_len < min_aligned:
            continue

        start2 = max(0, -offset)

        # Check exact match in overlap region — early exit on mismatch
        is_exact = True
        for i in range(overlap_len):
            if seq1[start1 + i] != seq2[start2 + i]:
                is_exact = False
                break

        if is_exact:
            if best_exact is None or overlap_len > best_exact[0]:
                # N-terminal overhang: how many residues before the overlap region
                n_over_s1 = start1  # residues of seq1 before overlap
                n_over_s2 = start2  # residues of seq2 before overlap
                n_overhang = max(n_over_s1, n_over_s2)

                # C-terminal overhang: how many residues after the overlap region
                c_over_s1 = len1 - end1
                c_over_s2 = len2 - (start2 + overlap_len)
                c_overhang = max(c_over_s1, c_over_s2)

                best_exact = (overlap_len, n_overhang, c_overhang)

    return best_exact


def _sliding_window_best_identity(seq1, seq2):
    """Find the offset giving highest identity in the overlap region.

    Used for diagnostics when no exact match is found. Scans all offsets and
    returns the one with maximum matches / minimum mismatches.

    Returns (aligned_length, matches, mismatches, n_overhang, c_overhang) or None.
    """
    len1 = len(seq1)
    len2 = len(seq2)

    best = None  # (score, aligned_len, matches, mismatches, n_oh, c_oh)

    for offset in range(-len2 + 1, len1):
        start1 = max(0, offset)
        end1 = min(len1, len2 + offset)
        overlap_len = end1 - start1

        if overlap_len < 20:
            continue

        start2 = max(0, -offset)

        matches = 0
        mismatches = 0
        for i in range(overlap_len):
            if seq1[start1 + i] == seq2[start2 + i]:
                matches += 1
            else:
                mismatches += 1
                if mismatches > 20:
                    break  # Early exit for clearly bad offsets

        score = matches - mismatches * 10
        n_overhang = max(start1, start2)
        c_overhang = max(len1 - end1, len2 - (start2 + overlap_len))

        if best is None or score > best[0]:
            best = (score, overlap_len, matches, mismatches, n_overhang, c_overhang)

    if best:
        return (best[1], best[2], best[3], best[4], best[5])
    return None


# ─── Antigen Chain Set Similarity ────────────────────────────────────

def antigen_set_similarity(ag_chains_a, ag_chains_b, chain_seq_map):
    """Compare two antigen chain sets by maximum pairwise sequence similarity.

    Rather than blindly concatenating sequences (which loses per-chain identity),
    this matches chains from set A to chains in set B by max similarity, weights
    the score by aligned length, and records unmatched chains.

    Args:
        ag_chains_a: List of chain IDs for antigen set A.
        ag_chains_b: List of chain IDs for antigen set B.
        chain_seq_map: Dict mapping chain_id -> sequence string (per PDB).

    Returns:
        dict with keys: similarity_pct, matched_pairs, unmatched_a, unmatched_b,
                        pair_details (list of per-pair alignment info)
    """
    result = {
        'similarity_pct': 0.0,
        'matched_pairs': [],
        'unmatched_a': list(ag_chains_a),
        'unmatched_b': list(ag_chains_b),
        'pair_details': [],
    }

    if not ag_chains_a or not ag_chains_b:
        return result

    # Get sequences for each chain set
    seqs_a = {}
    for cid in ag_chains_a:
        seq = chain_seq_map.get(cid, '')
        if seq and len(seq) >= 10:  # Skip very short chains
            seqs_a[cid] = seq

    seqs_b = {}
    for cid in ag_chains_b:
        seq = chain_seq_map.get(cid, '')
        if seq and len(seq) >= 10:
            seqs_b[cid] = seq

    if not seqs_a or not seqs_b:
        return result

    # Compute pairwise similarity matrix
    sim_matrix = {}
    for cid_a in seqs_a:
        for cid_b in seqs_b:
            ident, aligned_len = _pairwise_seq_identity(seqs_a[cid_a], seqs_b[cid_b])
            if aligned_len >= 20:  # Minimum meaningful alignment
                sim_matrix[(cid_a, cid_b)] = (ident, aligned_len)

    if not sim_matrix:
        return result

    # Greedy max-weight matching: pick highest-similarity pair, remove those chains, repeat
    matched_a = set()
    matched_b = set()
    total_weighted_sim = 0.0
    total_aligned_len = 0

    while sim_matrix:
        # Find best pair by similarity * length weight
        best_key = max(sim_matrix, key=lambda k: sim_matrix[k][0] * sim_matrix[k][1])
        cid_a, cid_b = best_key
        ident, aligned_len = sim_matrix.pop(best_key)

        if cid_a in matched_a or cid_b in matched_b:
            continue  # Already matched to another chain

        matched_a.add(cid_a)
        matched_b.add(cid_b)
        weight = aligned_len / max(len(seqs_a[cid_a]), len(seqs_b[cid_b]), 1)
        total_weighted_sim += ident * weight
        total_aligned_len += aligned_len

        result['matched_pairs'].append((cid_a, cid_b))
        result['pair_details'].append({
            'chain_a': cid_a,
            'chain_b': cid_b,
            'identity_pct': round(ident, 1),
            'aligned_length': aligned_len,
            'len_a': len(seqs_a[cid_a]),
            'len_b': len(seqs_b[cid_b]),
        })

        # Remove all pairs involving these chains from consideration
        sim_matrix = {k: v for k, v in sim_matrix.items()
                      if k[0] not in matched_a and k[1] not in matched_b}

    result['unmatched_a'] = [c for c in ag_chains_a if c not in matched_a]
    result['unmatched_b'] = [c for c in ag_chains_b if c not in matched_b]

    # Overall similarity: weighted average across all matched pairs
    max_possible_len = sum(len(seqs_a.get(c, '')) for c in matched_a) + \
                       sum(len(seqs_b.get(c, '')) for c in matched_b)
    if total_aligned_len > 0 and max_possible_len > 0:
        result['similarity_pct'] = round(total_weighted_sim / (len(result['matched_pairs']) or 1), 1)

    return result


def _pairwise_seq_identity(seq1, seq2):
    """Compute percent identity between two sequences using local alignment.

    Returns (identity_pct, aligned_length).

    Uses Smith-Waterman local alignment because:
    1. Properly handles internal gaps (missing electron density) in antigen sequences.
    2. Free terminal gaps allow substring matching without penalty.
    3. Consistent with chain identification method used throughout the pipeline.
    """
    if not seq1 or not seq2:
        return 0.0, 0

    result = smith_waterman_local_with_alignment(seq1, seq2)
    if result is None:
        # Sequences too short for NW — fall back to simple comparison
        if seq1.upper() == seq2.upper():
            return 100.0, len(seq1)
        return 0.0, 0

    identity_pct, aligned_length, matches, mismatches, gaps = result
    return round(identity_pct, 1), aligned_length


# ─── Complete-Linkage Clustering for Antigen Proposals ────────────────

def complete_linkage_proposal_groups(entries, chain_seq_map, threshold=90.0):
    """Group entries into proposal groups using complete-linkage clustering.

    Complete linkage: every pair within a group must exceed the threshold.
    This prevents transitive grouping where A~B and B~C but not A~C.

    Args:
        entries: List of entry dicts, each with 'complex_id', 'antigen_chains' keys.
        chain_seq_map: Dict mapping chain_id -> sequence (for the relevant PDB).
        threshold: Minimum antigen similarity % for grouping (default 90%).

    Returns:
        list of groups, where each group is a list of entry dicts.
        Singletons are returned as single-entry groups.
    """
    n = len(entries)
    if n <= 1:
        return [entries] if entries else []

    # Compute pairwise similarity matrix
    pair_sim = {}
    for i in range(n):
        for j in range(i + 1, n):
            ag_a = entries[i].get('antigen_chains', [])
            ag_b = entries[j].get('antigen_chains', [])
            if not ag_a or not ag_b:
                continue
            sim_result = antigen_set_similarity(ag_a, ag_b, chain_seq_map)
            pair_sim[(i, j)] = sim_result['similarity_pct']

    # Build adjacency: which pairs exceed threshold?
    adjacent = set()
    for (i, j), sim in pair_sim.items():
        if sim > threshold:
            adjacent.add((i, j))

    # Find complete subgraphs (cliques) — every pair must be connected.
    # For small groups this is tractable; cap at reasonable sizes.
    # Use Bron-Kerbosch algorithm for clique enumeration, then pick maximal ones.
    cliques = _find_maximal_cliques(n, adjacent)

    # Assign each entry to the largest clique it belongs to; unassigned → singleton
    assigned = set()
    groups = []
    # Sort cliques by size descending — greedily assign to largest first
    cliques.sort(key=len, reverse=True)

    for clique in cliques:
        new_members = [i for i in clique if i not in assigned]
        if len(new_members) >= 2:
            groups.append([entries[i] for i in new_members])
            assigned.update(new_members)

    # Unassigned entries become singletons
    for i in range(n):
        if i not in assigned:
            groups.append([entries[i]])

    return groups


def _find_maximal_cliques(n, adjacent):
    """Find maximal cliques using Bron-Kerbosch algorithm.

    Args:
        n: Number of nodes (0 to n-1).
        adjacent: Set of (i, j) tuples representing edges.

    Returns:
        List of cliques (each clique is a set of node indices).
    """
    # Build adjacency list
    adj = defaultdict(set)
    for i, j in adjacent:
        adj[i].add(j)
        adj[j].add(i)

    cliques = []

    def bron_kerbosch(r, p, x):
        if not p and not x:
            if len(r) >= 2:  # Only interested in groups of 2+
                cliques.append(frozenset(r))
            return
        # Choose pivot to minimize branching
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


# ─── Allele Normalization ─────────────────────────────────────────────

def normalize_allele(allele):
    """Normalize V/J allele name by stripping version suffix.

    'IGHV3-23*01' -> 'IGHV3-23'
    'IGKV1-5*02'  -> 'IGKV1-5'

    Used for grouping: entries with same base allele but different versions
    should be grouped together (they share the same germline framework).
    """
    if not allele:
        return allele
    # Strip *XX suffix
    parts = allele.split('*')
    return parts[0]


def build_vj_group_key(entry):
    """Build normalized V/J group key from an AbEntry.

    Returns tuple of (vh_v, vh_j, vl_v, vl_j) with alleles normalized.
    For single-chain formats (VHH), VL fields are 'NO_VL'.
    """
    vh_v = normalize_allele(entry.get('vh_v_allele', '?'))
    vh_j = normalize_allele(entry.get('vh_j_allele', '?'))

    ab_type = entry.get('antibody_type', 'fab')
    if ab_type in ('vhh', 'vh_only'):
        return (vh_v, vh_j, 'NO_VL', 'NO_J')

    vl_v = normalize_allele(entry.get('vl_v_allele', '?'))
    vl_j = normalize_allele(entry.get('vl_j_allele', '?'))
    return (vh_v, vh_j, vl_v, vl_j)


# ─── IMGT-to-FASTA Position Conversion ─────────────────────

def imgt_to_fasta_index(mutations, observed_seq, v_region_end_idx):
    """Convert mutation IMGT positions to 1-based indices in the observed FASTA sequence.

    Primary method (arithmetic): Compute starting IMGT offset from v_region_end and
    sequence length: imgt_start = v_region_end - len(observed_seq) + 1. Then
    fasta_index = imgt_pos - imgt_start + 1. This works for >95% of entries because
    antibody V-regions have virtually no internal indels — SHM introduces point
    mutations, not insertions/deletions.

    Validation: Checks all computed indices fall within [1, len(observed_seq)] and
    that the observed AA at each index matches the mutation's mature AA.

    Args:
        mutations: List of dicts with 'imgt_pos' (IMGT position), 'mature' (observed AA),
            'germline' (germline AA), 'region'.
        observed_seq: The observed V-region FASTA sequence (uppercase).
        v_region_end_idx: Exclusive end index of the V-region in 0-based coords.
            If None, falls back to len(observed_seq).

    Returns:
        List of mutation dicts with added 'fasta_index' key (1-based position in
        observed_seq). Mutations where conversion fails get fasta_index=-1.
    """
    if not mutations or not observed_seq:
        return mutations

    seq_len = len(observed_seq)
    v_end = v_region_end_idx if v_region_end_idx is not None else seq_len

    # Compute IMGT position of the first residue in our sequence
    imgt_start = v_end - seq_len + 1

    converted = []
    for mut in mutations:
        mut_copy = dict(mut)
        imgt_pos = mut.get('imgt_pos')
        if imgt_pos is None:
            mut_copy['fasta_index'] = -1
            converted.append(mut_copy)
            continue

        # Arithmetic conversion
        fasta_idx = imgt_pos - imgt_start + 1

        # Validate: index within bounds AND observed AA matches mutation's mature AA
        if 1 <= fasta_idx <= seq_len and observed_seq[fasta_idx - 1].upper() == mut.get('mature', '').upper():
            mut_copy['fasta_index'] = fasta_idx
        else:
            # Mark as unverified — still provide computed value for inspection
            mut_copy['fasta_index'] = fasta_idx
            mut_copy['fasta_verified'] = False
        converted.append(mut_copy)

    return converted


# ─── Needleman-Wunsch Global Alignment ─────────────────────────────

def needleman_wunsch_identity(seq1, seq2, match_score=2, mismatch_penalty=-1, gap_penalty=-1):
    """Compute global alignment identity using Needleman-Wunsch dynamic programming.

    Properly handles terminal truncation, internal gaps (missing electron density),
    and insertions when comparing RCSB FASTA sequences against deposited structural file chains.

    Pure Python implementation (no Biopython dependency). Uses standard DP with
    linear gap penalty. For antibody V-region sequences (~100-250aa), this is
    fast enough without optimization.

    Args:
        seq1, seq2: Amino acid sequences to align (uppercase).
        match_score: Score for matching residues (default +2).
        mismatch_penalty: Penalty for mismatching residues (default -1).
        gap_penalty: Penalty per gap column (linear, default -1).

    Returns:
        Tuple of (identity_pct, aligned_length, matches, mismatches, gaps) where
        identity_pct = matches / (matches + mismatches + gaps) * 100.
        Returns None if either sequence is empty or too short (<5aa).
    """
    s1 = seq1.upper()
    s2 = seq2.upper()

    if not s1 or not s2:
        return None
    if len(s1) < 5 or len(s2) < 5:
        return None

    n, m = len(s1), len(s2)

    # Build DP matrix
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        dp[i][0] = i * gap_penalty
    for j in range(m + 1):
        dp[0][j] = j * gap_penalty

    for i in range(1, n + 1):
        for j in range(1, m + 1):
            if s1[i - 1] == s2[j - 1]:
                diag = dp[i - 1][j - 1] + match_score
            else:
                diag = dp[i - 1][j - 1] + mismatch_penalty
            up = dp[i - 1][j] + gap_penalty
            left = dp[i][j - 1] + gap_penalty
            dp[i][j] = max(diag, up, left)

    # Traceback to count matches, mismatches, gaps
    i, j = n, m
    matches = 0
    mismatches = 0
    gaps = 0

    while i > 0 or j > 0:
        if i > 0 and j > 0:
            if s1[i - 1] == s2[j - 1]:
                score = match_score
            else:
                score = mismatch_penalty
            if dp[i][j] == dp[i - 1][j - 1] + score:
                if s1[i - 1] == s2[j - 1]:
                    matches += 1
                else:
                    mismatches += 1
                i -= 1
                j -= 1
                continue

        if i > 0 and dp[i][j] == dp[i - 1][j] + gap_penalty:
            gaps += 1
            i -= 1
            continue

        if j > 0 and dp[i][j] == dp[i][j - 1] + gap_penalty:
            gaps += 1
            j -= 1
            continue

        # Fallback (should not happen with consistent scoring)
        if i > 0 and j > 0:
            mismatches += 1
            i -= 1
            j -= 1
        elif i > 0:
            gaps += 1
            i -= 1
        else:
            gaps += 1
            j -= 1

    aligned_length = matches + mismatches + gaps
    identity_pct = (matches / aligned_length * 100) if aligned_length > 0 else 0.0

    return (identity_pct, aligned_length, matches, mismatches, gaps)


def needleman_wunsch_semi_global(seq1, seq2, match_score=2, mismatch_penalty=-1, gap_penalty=-1):
    """Semi-global NW alignment: free gaps at all four ends.

    Use this when comparing a short expected V-region fingerprint against a longer
    structural chain that may include constant region or terminal extensions. The
    semi-global variant finds the best alignment of seq1 within seq2 without
    penalizing terminal overhangs on either side.

    Returns:
        Same as needleman_wunsch_identity: (identity_pct, aligned_length, matches, mismatches, gaps)
        or None if sequences too short.
    """
    s1 = seq1.upper()
    s2 = seq2.upper()

    if not s1 or not s2:
        return None
    if len(s1) < 5 or len(s2) < 5:
        return None

    n, m = len(s1), len(s2)

    # Build DP matrix with free initial gaps (first row/col initialized to 0)
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        dp[i][0] = 0
    for j in range(1, m + 1):
        dp[0][j] = 0

    for i in range(1, n + 1):
        for j in range(1, m + 1):
            if s1[i - 1] == s2[j - 1]:
                diag = dp[i - 1][j - 1] + match_score
            else:
                diag = dp[i - 1][j - 1] + mismatch_penalty
            up = dp[i - 1][j] + gap_penalty
            left = dp[i][j - 1] + gap_penalty
            dp[i][j] = max(diag, up, left)

    # Find best endpoint (free terminal gaps)
    end_i, end_j = n, m
    best_score = dp[n][m]
    for i in range(1, n + 1):
        if dp[i][m] > best_score:
            best_score = dp[i][m]
            end_i, end_j = i, m
    for j in range(1, m + 1):
        if dp[n][j] > best_score:
            best_score = dp[n][j]
            end_i, end_j = n, j

    # Traceback from best endpoint
    # FIX: Don't terminate at zero cells prematurely. Instead, track whether we can
    # still trace back via diagonal or gap moves. Only stop when i==0 and j==0,
    # or when no valid traceback direction exists.
    i, j = end_i, end_j
    matches = 0
    mismatches = 0
    gaps = 0
    max_steps = n + m + 1  # Safety limit to prevent infinite loops

    while (i > 0 or j > 0) and max_steps > 0:
        max_steps -= 1

        # Try diagonal move (match or mismatch)
        if i > 0 and j > 0:
            if s1[i - 1] == s2[j - 1]:
                score = match_score
            else:
                score = mismatch_penalty
            if dp[i][j] == dp[i - 1][j - 1] + score:
                # For semi-global: if we're at score 0 and diagonal is also 0,
                # this means we've entered the free-gap region — stop tracing
                if dp[i][j] == 0 and dp[i - 1][j - 1] == 0:
                    break
                if s1[i - 1] == s2[j - 1]:
                    matches += 1
                else:
                    mismatches += 1
                i -= 1
                j -= 1
                continue

        # Try gap in seq2 (move up)
        if i > 0 and dp[i][j] == dp[i - 1][j] + gap_penalty:
            if dp[i][j] == 0 and dp[i - 1][j] == 0:
                break
            gaps += 1
            i -= 1
            continue

        # Try gap in seq1 (move left)
        if j > 0 and dp[i][j] == dp[i][j - 1] + gap_penalty:
            if dp[i][j] == 0 and dp[i][j - 1] == 0:
                break
            gaps += 1
            j -= 1
            continue

        # Fallback — no valid traceback direction; stop
        break

    aligned_length = matches + mismatches + gaps
    identity_pct = (matches / aligned_length * 100) if aligned_length > 0 else 0.0

    return (identity_pct, aligned_length, matches, mismatches, gaps)


# ─── Test Helpers ─────────────────────────────────────────────────────

def run_self_tests():
    """Run built-in tests for sequence comparison functions."""
    passed = 0
    failed = 0

    def check(name, condition):
        nonlocal passed, failed
        if condition:
            passed += 1
            print(f"  PASS: {name}")
        else:
            failed += 1
            print(f"  FAIL: {name}")

    # --- exact_v_region_match tests ---
    print("\nTesting exact_v_region_match():")

    # Exact match with sufficient length
    long_seq = "ABCDEFGHIJ" * 8  # 80 AA, meets min_aligned threshold
    is_dup, info = exact_v_region_match(long_seq, long_seq)
    check("exact string match (sufficient length)", is_dup and info['pass_reason'] == 'exact_string_match')

    # Exact match but too short — should be rejected
    is_dup_short, info_short = exact_v_region_match("ABCDE", "ABCDE")
    check("exact match too short rejected", not is_dup_short and 'too_short' in info_short['pass_reason'])

    # Identical with terminal overhang (truncation)
    seq_full = "CDEFGHIJKLMNOPQRSTUVWXYZABCDEFGHIJKLMNOPQRSTUVWXYZ" \
               "ABCDEFGHIJKLMNOPQRSTUVWXYZABCDEFGHIJKLMNOPQRSTUVWX"  # ~80 AA
    seq_truncated = "EFGHIJKLMNOPQRSTUVWXYZABCDEFGHIJKLMNOPQRSTUVWXYZ" \
                    "ABCDEFGHIJKLMNOPQRSTUVWXYZABCDEFGHIJKLMNOPQRSTU"  # truncated N+C term

    is_dup, info = exact_v_region_match(seq_full, seq_truncated)
    check("terminal truncation duplicate", is_dup and 'overhang' in info['pass_reason'])

    # Internal mismatch → NOT duplicate
    seq_a = "ABCDEFGHIJ" * 10  # 100 AA
    seq_b = "ABCDEFGHxJ" * 10  # One internal mismatch per repeat
    is_dup, info = exact_v_region_match(seq_a, seq_b)
    check("internal mismatch not duplicate", not is_dup and 'mismatch' in info['pass_reason'])

    # Internal insertion → NOT duplicate (different length sequences with shift)
    seq_a = "ABCDEFGHIJ" * 10
    seq_b = "ABCDEFGHIXJ" * 9 + "ABCDEFGHIJ"[:1]  # Extra residue inserted
    is_dup, info = exact_v_region_match(seq_a, seq_b)
    check("internal insertion not duplicate", not is_dup and ('gap' in info['pass_reason'] or 'mismatch' in info['pass_reason']))

    # Too short → NOT duplicate
    is_dup, info = exact_v_region_match("ABCDEF", "ABCDEFGH")
    check("too short not duplicate", not is_dup)

    # Empty sequence
    is_dup, info = exact_v_region_match("", "ABCDE")
    check("empty sequence not duplicate", not is_dup)

    # Substring containment: shorter is exact substring of longer (N+C term overhang)
    seq_longer = "XXXXXX" + "ABCDEFGHIJ" * 8 + "YYYYYY"  # 60 AA with padding
    seq_shorter = "ABCDEFGHIJ" * 8  # 80 AA — wait, shorter should be < longer
    # Let's fix: make the core identical region >= 80 AA
    core_80 = "ABCDEFGHIJ" * 8  # 80 AA
    seq_longer2 = "XXXXXX" + core_80 + "YYYYYY"  # 92 AA
    seq_shorter2 = core_80  # 80 AA
    is_dup, info = exact_v_region_match(seq_longer2, seq_shorter2)
    check("substring containment duplicate", is_dup and 'overhang' in info['pass_reason'])

    print(f"\nResults: {passed} passed, {failed} failed out of {passed + failed}")

    # Additional edge case tests for antigen alignment
    print("\nTesting _pairwise_seq_identity():")

    # Perfect offset substring should NOT score 0% — Biopython local aligner handles this
    seq_a = "ABCDEFGHIJKLMNO"
    seq_b = "CDEFGHIJKL"  # Exact substring of seq_a
    ident, alen = _pairwise_seq_identity(seq_a, seq_b)
    check("substring identity via local alignment", ident > 50.0 and alen >= len(seq_b))

    return failed == 0


if __name__ == "__main__":
    import sys
    success = run_self_tests()
    sys.exit(0 if success else 1)
