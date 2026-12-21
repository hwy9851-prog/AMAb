#!/usr/bin/env python3
"""Stage 1: Annotate RCSB FASTA sequences with RIOT.

Philosophy: sequence identity comes from RCSB FASTA, not deposited coordinates.
- Collect unique PDB IDs from SAbDab 2 tables (PDB list source only)
- Load every cached RCSB protein FASTA sequence for those PDBs
- Run RIOT on every FASTA sequence to classify as VH/VL/VHH/scFv/non-Ab
- Count unique VH-VL FASTA sequence pairs per PDB using exact string matching
- Label each chain with ab_pair_number (guide for Stage 2 AbEntry creation)

RCSB's sequence is used, but its antibody/antigen label is not trusted.
RIOT is the sole classifier.

Output: stage1_antibody_entries.json — one record per (PDB, chain) with RIOT results.
Stage 1 does NOT create AbEntries. It records pair counts so Stage 2 creates
exactly N AbEntries where N = number of unique VH-VL sequence pairs per PDB.

Related documentation:
  - docs/pipeline workflow/stage1_chain_annotation.md — detailed step-by-step spec
  - CLAUDE.md — pipeline processing rules, no-RCSB-annotation policy

Related scripts:
  - utils.py — parse_structure(), build_chain_sequence_map(), load_sabdab2_annotations()
  - shared/seq_compare.py — smith_waterman_local_with_alignment() for near-duplicate detection
"""

import argparse
import json
import multiprocessing as mp
import os
import random
import sys
from collections import defaultdict

from pdb_utils import (load_sabdab2_annotations, normalize_chain_id, write_json,
                   get_resolution_from_cif, load_rcsb_fasta_cache,
                   rcsb_fasta_records)
from seq_compare import smith_waterman_local_with_alignment


# ── RIOT Python API Setup ───────────────────────────────────────────────
# Global RIOT instance — initialized per worker process.

def _get_riot_instance():
    """Get or create a global RIOT instance for HOMO_SAPIENS."""
    global _RIOT_INSTANCE
    if _RIOT_INSTANCE is None:
        from riot_na import create_riot_aa, Organism
        _RIOT_INSTANCE = create_riot_aa(allowed_species=(Organism.HOMO_SAPIENS,))
    return _RIOT_INSTANCE


_RIOT_INSTANCE = None


def antigen_exclusion_reason(chains_for_pdb):
    """Return the Stage 1 exclusion reason when no antigen is at least 5 aa.

    RIOT-negative chains, including every chain shorter than RIOT's 50-aa
    minimum, are antigen candidates.  An Ab-Ag dataset cannot retain an entry
    whose antigen candidates are all shorter than five amino acids.
    """
    antigen_chains = [
        entry for entry in chains_for_pdb
        if not entry.get('riot_result', {}).get('is_antibody', False)
    ]
    if not antigen_chains:
        return 'no_antigen_chain'
    if max(entry.get('seq_length', entry.get('rcsb_seq_length', 0)) for entry in antigen_chains) < 5:
        return 'all_antigen_chains_under_5_aa'
    return None




# ── Resolution Screening ────────────────────────────────────────────────────
MAX_RESOLUTION = 4.0  # Angstroms — exclude structures with resolution >= this value


def _resolve_resolution(pdb_code, sabdab2, struct_path):
    """Look up resolution for a PDB from SAbDab (primary) or CIF file (fallback).

    Returns (resolution_float_or_None, source_string).
    """
    # Primary: SAbDab 2 resolution map
    res_map = sabdab2.get('__resolution__', {})
    res_val = res_map.get(pdb_code)
    if res_val is not None:
        try:
            return float(res_val), 'sabdab'
        except (ValueError, TypeError):
            pass

    # Fallback: extract from CIF file
    if struct_path and struct_path.endswith('.cif'):
        cif_res = get_resolution_from_cif(struct_path)
        if cif_res is not None:
            return cif_res, 'cif'

    return None, 'unknown'


def screen_by_resolution(unique_pdbs, sabdab2, structure_base_dirs, max_resolution=4.0):
    """Exclude PDBs whose resolution >= max_resolution.

    Resolution is looked up from SAbDab 2 first, then from CIF files.
    PDBs for which resolution cannot be determined are KEPT (conservative).

    Returns:
        (kept_pdbs, exclusion_records) where exclusion_records is a list of
        dicts with pdb_code, resolution, source, and reason keys.
    """
    kept = []
    excluded = []

    for pdb_code in unique_pdbs:
        # Find structure file for CIF fallback
        struct_path = None
        for struct_dir in (structure_base_dirs or []):
            candidate = os.path.join(struct_dir, pdb_code.upper(), f'{pdb_code.lower()}.cif')
            if os.path.exists(candidate):
                struct_path = candidate
                break

        res_val, source = _resolve_resolution(pdb_code, sabdab2, struct_path)

        if res_val is None:
            # Cannot determine resolution — keep conservatively
            kept.append(pdb_code)
        elif res_val >= max_resolution:
            excluded.append({
                'pdb_code': pdb_code,
                'resolution': res_val,
                'source': source,
                'reason': f'resolution_{res_val:.2f}_above_{max_resolution:.1f}_angstrom_cutoff',
            })
        else:
            kept.append(pdb_code)

    return kept, excluded


def _normalize_v_region_seq(sequence):
    """Normalize a V-region sequence for exact-string comparison."""
    return sequence.replace('-', '').replace('.', '').upper()


def _get_v_region_sequence(entry, domain_type):
    """Extract the V-region FASTA sequence from RIOT domain data.

    Returns the normalized (gaps/stars stripped) observed V-region sequence,
    or empty string if not available.
    """
    for dom in entry.get('riot_result', {}).get('domains', []):
        if dom['type'] == domain_type:
            seq = dom.get('riot_query_aligned', '')
            if seq:
                return _normalize_v_region_seq(seq)
    # Fallback: full RCSB FASTA sequence.
    return _normalize_v_region_seq(entry.get('fasta_sequence', entry.get('sequence', '')))


def count_and_label_ab_pairs(all_entries):
    """Count unique VH-VL FASTA sequence pairs per PDB and label each chain.

    Rule: one unique VH-VL sequence pair = one AbEntry.
    Uses EXACT string matching on normalized V-region sequences — no alignment,
    no thresholds. Crystallographic copies with identical V-region sequences share
    the same pair number; genuinely different antibodies get distinct pair numbers.

    For scFv chains (RIOT detects both VH+VL domains), each unique scFv sequence
    is its own entry, labeled separately from VH/VL pairing.

    Modifies entries in-place, adding:
      - 'ab_pair_number': int (1-based AbEntry index within this PDB)
      - 'ab_pair_type': 'fab', 'scfv', 'vh_only', or 'vl_only'
      - 'pdb_expected_ab_entries': total count of expected AbEntries for this PDB

    Does NOT remove any entries. All physical chains are retained with their
    pair labels so Stage 2 can group by pair_number to create exactly N AbEntries.

    Args:
        all_entries: list of entry dicts (modified in-place, not removed)
    """
    # Group antibody entries by PDB
    pdb_ab_chains = defaultdict(list)
    for entry in all_entries:
        if entry.get('riot_result', {}).get('is_antibody'):
            pdb_ab_chains[entry['pdb_code']].append(entry)

    total_pairs = 0
    total_chains_labeled = 0

    for pdb_code, ab_chains in sorted(pdb_ab_chains.items()):
        # Separate by domain type
        vh_type_chains = []   # VH or VHH
        vl_type_chains = []   # VL
        scfv_chains = []      # Both VH and VL (scFv)

        for entry in ab_chains:
            domain_types = {d['type'] for d in entry.get('riot_result', {}).get('domains', [])}
            has_vh = 'VH' in domain_types or 'VHH' in domain_types
            has_vl = 'VL' in domain_types

            if has_vh and has_vl:
                scfv_chains.append(entry)
            elif has_vh:
                vh_type_chains.append(entry)
            elif has_vl:
                vl_type_chains.append(entry)
            # else: atypical, no pair label assigned

        # Group VH chains by exact V-region sequence
        vh_seq_groups = defaultdict(list)  # normalized_seq -> [chain_entries]
        for entry in vh_type_chains:
            seq = _get_v_region_sequence(entry, 'VH') or _get_v_region_sequence(entry, 'VHH')
            if seq:
                vh_seq_groups[seq].append(entry)

        # Group VL chains by exact V-region sequence
        vl_seq_groups = defaultdict(list)
        for entry in vl_type_chains:
            seq = _get_v_region_sequence(entry, 'VL')
            if seq:
                vl_seq_groups[seq].append(entry)

        n_unique_vh = len(vh_seq_groups)
        n_unique_vl = len(vl_seq_groups)

        # Group scFv chains by exact fused sequence (hash of VH+VL pair)
        scfv_seq_groups = defaultdict(list)
        for entry in scfv_chains:
            vh_seq = _get_v_region_sequence(entry, 'VH')
            vl_seq = _get_v_region_sequence(entry, 'VL')
            scfv_key = (vh_seq, vl_seq)
            scfv_seq_groups[scfv_key].append(entry)

        n_unique_scfv = len(scfv_seq_groups)

        # Pair as many unique VH/VL groups as possible. Any surplus group is
        # expected to become a VH-only or VL-only entry in Stage 2.
        n_fab_pairs = min(n_unique_vh, n_unique_vl)
        n_vh_only = max(0, n_unique_vh - n_unique_vl)
        n_vl_only = max(0, n_unique_vl - n_unique_vh)

        expected_entries = n_fab_pairs + n_vh_only + n_vl_only + n_unique_scfv

        # Label VH groups: paired groups first, then surplus VH-only groups.
        for idx, seq in enumerate(sorted(vh_seq_groups.keys())):
            if idx < n_fab_pairs:
                pair_num = idx + 1
                pair_type = 'fab'
            else:
                pair_num = n_fab_pairs + (idx - n_fab_pairs) + 1
                pair_type = 'vh_only'
            for entry in vh_seq_groups[seq]:
                entry['ab_pair_number'] = pair_num
                entry['ab_pair_type'] = pair_type
                total_chains_labeled += 1

        # Label VL groups: paired groups first, then surplus VL-only groups.
        for idx, seq in enumerate(sorted(vl_seq_groups.keys())):
            if idx < n_fab_pairs:
                pair_num = idx + 1
                pair_type = 'fab'
            else:
                pair_num = n_fab_pairs + n_vh_only + (idx - n_fab_pairs) + 1
                pair_type = 'vl_only'
            for entry in vl_seq_groups[seq]:
                entry['ab_pair_number'] = pair_num
                entry['ab_pair_type'] = pair_type
                total_chains_labeled += 1

        # Label scFv entries
        for idx, (vh_seq, vl_seq) in enumerate(sorted(scfv_seq_groups.keys())):
            pair_num = n_fab_pairs + n_vh_only + n_vl_only + idx + 1
            for entry in scfv_seq_groups[(vh_seq, vl_seq)]:
                entry['ab_pair_number'] = pair_num
                entry['ab_pair_type'] = 'scfv'
                total_chains_labeled += 1

        # Write expected count to every chain in this PDB for reference
        for entry in ab_chains:
            entry['pdb_expected_ab_entries'] = expected_entries

        total_pairs += expected_entries

    # Summary logging
    pdbs_processed = len(pdb_ab_chains)
    ab_chain_total = sum(len(v) for v in pdb_ab_chains.values())
    print(f"\n  VH-VL pair counting: {pdbs_processed} PDBs, "
          f"{ab_chain_total} Ab chains → {total_pairs} expected AbEntries")
    print(f"  Chains labeled with pair numbers: {total_chains_labeled}/{ab_chain_total}")

    # Return all entries unchanged (no removal)
    return all_entries


def _dedup_v_region_representatives(all_entries, near_dup_threshold=95.0):
    """Deduplicate antibody chains by exact V-region sequence; merge near-duplicates.

    For each PDB + domain type (VH/VL), keep only one representative chain per unique
    normalized V-region sequence.  All physical copies are retained in the entry's
    copy_info for downstream stages.

    After exact dedup, run pairwise Smith-Waterman local alignment on all unique V-region
    sequences within each PDB to find near-duplicate pairs exceeding the threshold.
    These ARE merged into groups: the longest sequence (highest quality) becomes the
    primary representative; shorter variants are recorded as fallback chains in
    'v_group_priority_order'. This eliminates false proximity failures when crystallo-
    graphic copies or minor mutants have genuinely different chain IDs.

    Args:
        all_entries: list of entry dicts (modified in-place)
        near_dup_threshold: identity % above which a pair is merged (default 95%)

    Returns:
        (deduped_entries, near_dup_pairs) where:
            - deduped_entries has one representative per merged group per PDB/type
            - near_dup_pairs is list of dicts with keys:
                pdb_code, domain_type, chain_a, chain_b, identity_pct, aligned_len,
                seq_preview_a, seq_preview_b
    """
    # Group antibody entries by PDB
    pdb_ab_chains = defaultdict(list)
    for entry in all_entries:
        if entry.get('riot_result', {}).get('is_antibody'):
            pdb_ab_chains[entry['pdb_code']].append(entry)

    representatives = []   # Chains to keep (one per merged group)
    near_dup_pairs = []    # Pairs exceeding threshold (for reporting)

    for pdb_code, ab_chains in sorted(pdb_ab_chains.items()):
        # Separate by domain type: VH (incl. VHH), VL, scFv
        vh_entries = []
        vl_entries = []
        scfv_entries = []

        for entry in ab_chains:
            domain_types = {d['type'] for d in entry.get('riot_result', {}).get('domains', [])}
            has_vh = 'VH' in domain_types or 'VHH' in domain_types
            has_vl = 'VL' in domain_types

            if has_vh and has_vl:
                scfv_entries.append(entry)
            elif has_vh:
                vh_entries.append(entry)
            elif has_vl:
                vl_entries.append(entry)

        # Exact V-region dedup + near-duplicate merge for VH chains
        vh_merged = _dedup_and_merge_near_dups(vh_entries, 'VH', near_dup_threshold, pdb_code)
        near_dup_pairs.extend(vh_merged['near_dup_pairs'])
        for rep in vh_merged['representatives']:
            representatives.append(rep)

        # Exact V-region dedup + near-duplicate merge for VL chains
        vl_merged = _dedup_and_merge_near_dups(vl_entries, 'VL', near_dup_threshold, pdb_code)
        near_dup_pairs.extend(vl_merged['near_dup_pairs'])
        for rep in vl_merged['representatives']:
            representatives.append(rep)

        # scFv entries kept as-is (each is unique by fused sequence)
        for entry in scfv_entries:
            representatives.append(entry)

    # Build deduped entry list: representatives + all non-antibody entries
    non_ab_entries = [e for e in all_entries if not e.get('riot_result', {}).get('is_antibody')]
    deduped_entries = representatives + non_ab_entries

    return deduped_entries, near_dup_pairs


def _dedup_by_v_region_seq(entries, domain_type):
    """Keep one representative per unique normalized V-region sequence.

    Returns (representatives, extras) where extras are the duplicate chains.
    Each representative gets a 'v_region_rep_chain_ids' list of all physical copies.
    """
    seq_to_chains = defaultdict(list)
    for entry in entries:
        seq = _get_v_region_sequence(entry, domain_type) or _get_v_region_sequence(entry, 'VHH')
        if not seq:
            # No V-region sequence — keep as-is
            seq_to_chains[f'__no_seq_{entry["chain_id"]}__'].append(entry)
        else:
            seq_to_chains[seq].append(entry)

    representatives = []
    extras = []

    for seq, chains in seq_to_chains.items():
        rep = chains[0]
        if len(chains) > 1:
            # Record all physical copy chain IDs on the representative
            rep['v_region_rep_chain_ids'] = [c['chain_id'] for c in chains]
            rep['v_region_rep_count'] = len(chains)
            extras.extend(chains[1:])
        representatives.append(rep)

    return representatives, extras


def _dedup_and_merge_near_dups(entries, domain_type, threshold, pdb_code):
    """Exact dedup + merge near-duplicate V-region sequences into priority groups.

    Two-step process:
    1) Exact string dedup — collapse identical normalized V-region sequences
    2) Smith-Waterman local alignment on representatives — merge any pair with identity
       >= threshold into a single group

    Within each merged group, chains are prioritized by:
      (a) Longest sequence first (more residues = higher quality electron density)
      (b) Lexicographically smallest chain ID for tie-breaking

    The primary representative carries all member chain IDs in 'v_group_priority_order'
    so Stage 2 can iterate through fallback chains if the primary fails proximity checks.

    Args:
        entries: list of chain entry dicts of this domain type
        domain_type: 'VH' or 'VL'
        threshold: local-alignment identity % above which pairs are merged (default 95%)
        pdb_code: PDB code for reporting

    Returns:
        dict with keys:
            - representatives: list of merged representative entries
            - near_dup_pairs: list of near-duplicate pair dicts for reporting
    """
    # Step 1: Exact dedup
    reps, _ = _dedup_by_v_region_seq(entries, domain_type)

    # Filter to typed entries with sequences
    typed_reps = []
    for entry in reps:
        domain_types = {d['type'] for d in entry.get('riot_result', {}).get('domains', [])}
        is_typed = False
        if domain_type == 'VH' and ('VH' in domain_types or 'VHH' in domain_types):
            is_typed = True
        elif domain_type == 'VL' and 'VL' in domain_types:
            is_typed = True
        if is_typed:
            seq = _get_v_region_sequence(entry, domain_type) or \
                  _get_v_region_sequence(entry, 'VHH')
            if seq:
                typed_reps.append(entry)

    # Step 2: Pairwise NW comparison to find near-duplicates
    n = len(typed_reps)
    merge_pairs = []  # List of (i, j, identity_pct) for pairs to merge
    near_dup_pairs = []

    for i in range(n):
        seq_a = _get_v_region_sequence(typed_reps[i], domain_type) or \
                _get_v_region_sequence(typed_reps[i], 'VHH')
        if not seq_a:
            continue
        for j in range(i + 1, n):
            seq_b = _get_v_region_sequence(typed_reps[j], domain_type) or \
                    _get_v_region_sequence(typed_reps[j], 'VHH')
            if not seq_b:
                continue

            result = smith_waterman_local_with_alignment(seq_a, seq_b)
            if result is None:
                continue

            identity_pct, aligned_len = result[0], result[1]
            pair_info = {
                'pdb_code': pdb_code,
                'domain_type': domain_type,
                'chain_a': typed_reps[i]['chain_id'],
                'chain_b': typed_reps[j]['chain_id'],
                'identity_pct': round(identity_pct, 1),
                'aligned_len': aligned_len,
                'seq_len_a': len(seq_a),
                'seq_len_b': len(seq_b),
                'seq_preview_a': seq_a[:60] + ('...' if len(seq_a) > 60 else ''),
                'seq_preview_b': seq_b[:60] + ('...' if len(seq_b) > 60 else ''),
            }

            if identity_pct >= threshold and aligned_len >= 0.9 * min(len(seq_a), len(seq_b)):
                merge_pairs.append((i, j, identity_pct))
                pair_info['merged'] = True
                near_dup_pairs.append(pair_info)

    # Step 3: Union-Find to group merged representatives
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]  # path compression
            x = parent[x]
        return x

    def union(x, y):
        rx, ry = find(x), find(y)
        if rx != ry:
            parent[rx] = ry

    for i, j, _ in merge_pairs:
        union(i, j)

    # Step 4: Build merged groups with priority ordering
    from collections import defaultdict as dd
    groups = dd(list)
    for idx in range(n):
        root = find(idx)
        groups[root].append(typed_reps[idx])

    representatives = []
    group_counter = 0

    for root, members in sorted(groups.items()):
        group_counter += 1
        # Priority sort: longest sequence first, then lexicographic chain ID
        def priority_key(entry):
            seq = _get_v_region_sequence(entry, domain_type) or \
                  _get_v_region_sequence(entry, 'VHH')
            return (-len(seq), entry['chain_id'])

        members.sort(key=priority_key)
        primary = members[0]

        # Collect ALL physical chain IDs from exact dedup copies + near-dup merges
        all_chain_ids = list(primary.get('v_region_rep_chain_ids', [primary['chain_id']]))
        for member in members[1:]:
            extra_ids = member.get('v_region_rep_chain_ids', [member['chain_id']])
            for cid in extra_ids:
                if cid not in all_chain_ids:
                    all_chain_ids.append(cid)

        # Write merged group info to primary representative
        primary['v_merged_group_id'] = f"{pdb_code}_{domain_type}_group{group_counter}"
        primary['v_group_priority_order'] = all_chain_ids
        primary['v_group_size'] = len(members)
        primary['v_merged_near_dups'] = len(members) > 1

        representatives.append(primary)

    return {
        'representatives': representatives,
        'near_dup_pairs': near_dup_pairs,
    }


def _find_near_duplicates(pdb_code, domain_type, rep_entries, threshold):
    """Find pairs of V-region sequences with local-alignment identity > threshold.

    Only compares entries that have V-region sequences of the specified type.
    Returns list of near-duplicate pair dicts for markdown report generation.
    NOTE: Retained for backward compatibility — _dedup_and_merge_near_dups()
    now combines exact dedup + near-duplicate merge in one pass.
    """
    # Filter to entries that actually have this domain type
    typed_entries = []
    for entry in rep_entries:
        domain_types = {d['type'] for d in entry.get('riot_result', {}).get('domains', [])}
        if domain_type == 'VH':
            if 'VH' in domain_types or 'VHH' in domain_types:
                typed_entries.append(entry)
        elif domain_type == 'VL':
            if 'VL' in domain_types:
                typed_entries.append(entry)

    pairs = []
    for i in range(len(typed_entries)):
        seq_a = _get_v_region_sequence(typed_entries[i], domain_type) or \
                _get_v_region_sequence(typed_entries[i], 'VHH')
        if not seq_a:
            continue
        for j in range(i + 1, len(typed_entries)):
            seq_b = _get_v_region_sequence(typed_entries[j], domain_type) or \
                    _get_v_region_sequence(typed_entries[j], 'VHH')
            if not seq_b:
                continue

            result = smith_waterman_local_with_alignment(seq_a, seq_b)
            if result is None:
                continue

            identity_pct, aligned_len = result[0], result[1]
            if identity_pct >= threshold and aligned_len >= 0.9 * min(len(seq_a), len(seq_b)):
                pairs.append({
                    'pdb_code': pdb_code,
                    'domain_type': domain_type,
                    'chain_a': typed_entries[i]['chain_id'],
                    'chain_b': typed_entries[j]['chain_id'],
                    'identity_pct': round(identity_pct, 1),
                    'aligned_len': aligned_len,
                    'seq_len_a': len(seq_a),
                    'seq_len_b': len(seq_b),
                    'seq_preview_a': seq_a[:60] + ('...' if len(seq_a) > 60 else ''),
                    'seq_preview_b': seq_b[:60] + ('...' if len(seq_b) > 60 else ''),
                })

    return pairs


def _write_near_dup_report(near_dup_pairs, output_dir):
    """Write markdown report of near-duplicate V-region sequences.

    Each pair shows PDB code, domain type, chain IDs, local identity %, aligned length,
    and sequence previews. Pairs exceeding the threshold have been AUTOMATICALLY MERGED
    into groups with priority ordering (longest seq first, lexicographic tie-break).
    """
    report_path = os.path.join(output_dir, 'stage1_vregion_near_duplicates.md')

    lines = []
    lines.append("# Stage 1 — V-Region Near-Duplicate Report")
    lines.append("")
    lines.append("Pairs of V-region sequences with **>=95% Smith-Waterman local identity** and >=90% coverage after exact deduplication.")
    lines.append("**These pairs have been AUTOMATICALLY MERGED** into groups. The primary representative")
    lines.append("is the chain with the longest V-region sequence (highest quality). Shorter variants")
    lines.append("are recorded as fallback chains in `v_group_priority_order` for Stage 2 iteration.")
    lines.append("")

    if not near_dup_pairs:
        lines.append("## Result: No near-duplicate pairs found.")
        lines.append("")
        lines.append("All V-region sequences are either identical (exact dedup) or sufficiently distinct.")
    else:
        merged_count = sum(1 for p in near_dup_pairs if p.get('merged'))
        lines.append(f"## Summary: {len(near_dup_pairs)} near-duplicate pair(s) detected, {merged_count} auto-merged")
        lines.append("")

        # Group by PDB for readability
        pairs_by_pdb = defaultdict(list)
        for pair in near_dup_pairs:
            pairs_by_pdb[pair['pdb_code']].append(pair)

        for pdb_code in sorted(pairs_by_pdb.keys()):
            pdb_pairs = pairs_by_pdb[pdb_code]
            lines.append(f"### {pdb_code} — {len(pdb_pairs)} pair(s)")
            lines.append("")

            for idx, p in enumerate(pdb_pairs, 1):
                merged_tag = " ✅ MERGED" if p.get('merged') else " ⚠️ FLAGGED (not merged)"
                lines.append(f"**Pair {idx}:** {p['domain_type']} chains **{p['chain_a']}** vs **{p['chain_b']}**{merged_tag}")
                lines.append("")
                lines.append(f"| Field | Chain {p['chain_a']} | Chain {p['chain_b']} |")
                lines.append(f"|-------|----------------------|----------------------|")
                lines.append(f"| Sequence length | {p['seq_len_a']} aa | {p['seq_len_b']} aa |")
                lines.append(f"| Local identity | {p['identity_pct']:.1f}% (both) | — |")
                lines.append(f"| Aligned length | {p['aligned_len']} residues (both) | — |")
                lines.append(f"| Preview (first 60 aa) | `{p['seq_preview_a']}` | `{p['seq_preview_b']}` |")
                lines.append("")

    lines.append("---")
    lines.append("*Generated by Stage 1 V-region dedup + near-duplicate detection*")
    lines.append("")

    with open(report_path, 'w') as f:
        f.write('\n'.join(lines))

    print(f"  Near-duplicate report -> {report_path}")


def _classify_locus(locus):
    """Classify RIOT locus result as VH, VL, or unknown."""
    if not locus:
        return 'unknown'
    locus_lower = locus.lower()
    if 'igh' in locus_lower:
        return 'vh'  # Heavy chain (includes VHH which is also IGH)
    elif 'igl' in locus_lower:
        return 'vl'  # Lambda light chain
    elif 'igk' in locus_lower:
        return 'vl'  # Kappa light chain
    else:
        return 'unknown'


def _domain_result_to_dict(domain_result, domain_type=None, chain_offset=0):
    """Convert a RIOT 5.x domain result into the Stage 1 domain schema."""
    if domain_type is None:
        domain_type = _classify_locus(domain_result.locus or '')
    try:
        d_allele = domain_result.d_call or ''
    except AttributeError:
        d_allele = ''

    domain = {
        'type': domain_type.upper() if domain_type != 'unknown' else 'UNKNOWN',
        'v_allele': domain_result.v_call or '',
        'j_allele': domain_result.j_call or '',
        'd_allele': d_allele,
        'locus': domain_result.locus or '',
    }

    # RIOT 5.x exposes the observed, domain-only query sequence here. Older
    # attribute names remain as fallbacks for compatibility with saved objects.
    aligned_sequence = ''
    for attr_name in (
        'sequence_alignment_aa',
        'primary_sequence_aa',
        'query_aligned',
        'sequence',
    ):
        try:
            value = getattr(domain_result, attr_name, None)
        except (AttributeError, TypeError):
            value = None
        if isinstance(value, str) and len(value.replace('-', '').replace('.', '')) > 20:
            aligned_sequence = value.replace('-', '').replace('.', '')
            domain['riot_query_aligned'] = aligned_sequence
            break

    # Complete query-index -> IMGT mapping, including insertion labels.
    try:
        positional_mapping = domain_result.positional_scheme_mapping or {}
    except (AttributeError, TypeError):
        positional_mapping = {}
    try:
        raw_query = domain_result.sequence_aa or domain_result.query_sequence or ''
    except (AttributeError, TypeError):
        raw_query = ''

    if positional_mapping:
        numbering = []
        for query_index, imgt_position in sorted(positional_mapping.items()):
            query_index = int(query_index)
            aa = raw_query[query_index] if query_index < len(raw_query) else '?'
            numbering.append({
                'aa': aa,
                'imgt': str(imgt_position),
                'query_index': query_index,
                'chain_sequence_index': chain_offset + query_index,
            })
        domain['imgt_numbering'] = numbering
        domain['chain_sequence_start'] = chain_offset + min(int(i) for i in positional_mapping)
        domain['chain_sequence_end'] = chain_offset + max(int(i) for i in positional_mapping) + 1

    for source_name, output_name in (
        ('query_coverage', 'riot_query_coverage'),
        ('v_coverage', 'riot_v_coverage'),
        ('score', 'riot_score'),
    ):
        try:
            value = getattr(domain_result, source_name, None)
        except (AttributeError, TypeError):
            value = None
        if value is not None:
            domain[output_name] = value

    return domain


def _riot_worker(seq):
    """Module-level worker for multiprocessing — runs RIOT on one sequence.
    Must be at module level so it can be pickled by multiprocessing.Pool."""
    result = run_riot_on_sequence(seq)
    return (seq, result)


def run_riot_on_sequence(sequence):
    """Run RIOT on a single AA sequence using the Python API.

    Returns dict with annotation results including domain types for scFv detection.
    For long sequences (>200 AA), splits in half to detect both VH and VL domains.
    """
    result = {
        'is_antibody': False,
        'domains': [],       # List of domain dicts: {'type': 'VH'|'VL'|'VHH', ...}
        'error': None,
    }

    if not sequence or len(sequence) < 50:
        result['error'] = 'sequence_too_short'
        return result

    try:
        from riot_na import Scheme
        riot = _get_riot_instance()

        # Run RIOT with return_all_domains for multi-domain detection
        ri = riot.run_on_sequence(
            header="chain", query_sequence=sequence,
            scheme=Scheme.IMGT, extend_alignment=True,
            return_all_domains=True,
        )

        # ri is a list when return_all_domains=True
        if isinstance(ri, list):
            domains_found = ri
        else:
            domains_found = [ri]

        for dr in domains_found:
            if not dr.v_call:
                continue
            result['is_antibody'] = True
            result['domains'].append(_domain_result_to_dict(dr))

        # If only one domain found but sequence is long (>200 AA), try splitting
        # to detect scFv chains with both VH and VL domains
        if len(result['domains']) == 1 and len(sequence) > 200:
            mid = len(sequence) // 2
            half1_result = riot.run_on_sequence(
                header="half1", query_sequence=sequence[:mid],
                scheme=Scheme.IMGT, extend_alignment=True,
            )
            half2_result = riot.run_on_sequence(
                header="half2", query_sequence=sequence[mid:],
                scheme=Scheme.IMGT, extend_alignment=True,
            )

            h1_type = _classify_locus(half1_result.locus or '') if half1_result.v_call else 'unknown'
            h2_type = _classify_locus(half2_result.locus or '') if half2_result.v_call else 'unknown'

            # If halves have different domain types, it's likely an scFv
            if h1_type != h2_type and h1_type != 'unknown' and h2_type != 'unknown':
                result['is_antibody'] = True
                # Add the missing domain type
                existing_types = {d['type'] for d in result['domains']}
                for htype, hr in [(h1_type, half1_result), (h2_type, half2_result)]:
                    if htype.upper() not in existing_types and hr.v_call:
                        half_offset = 0 if hr is half1_result else mid
                        result['domains'].append(
                            _domain_result_to_dict(hr, htype, chain_offset=half_offset)
                        )

    except Exception as e:
        result['error'] = str(e)

    return result


def build_stage1_entries(sabdab2_dir, output_dir, structure_base_dirs=None, rcsb_cache_path=None, fixture_count=0, max_resolution=4.0):
    """Main entry point for Stage 1.

    Chain discovery is done entirely by parsing structure files (CIF preferred).
    SAbDab 2 provides the PDB list and fallback chain IDs when CIF is unparseable.
    RCSB cache is an optional last-resort FASTA fallback only.

    Returns path to stage1_antibody_entries.json.
    """
    os.makedirs(output_dir, exist_ok=True)

    print("=" * 70)
    print("Stage 1: Build Antibody Entries (Structure-First Chain Discovery)")
    print("=" * 70)

    # ── Load SAbDab 2 annotations ──────────────────────────────────────
    sabdab2 = load_sabdab2_annotations(sabdab2_dir)
    unique_pdbs = sorted(k for k in sabdab2.keys() if not k.startswith('__'))
    if fixture_count and fixture_count < len(unique_pdbs):
        # Random selection with fixed seed for reproducibility
        random.seed(42)
        selected = random.sample(unique_pdbs, fixture_count)
        print(f"  Fixture mode: randomly selecting {fixture_count} PDBs out of {len(unique_pdbs)} (seed=42)")
        unique_pdbs = sorted(selected)
    print(f"\nUnique PDB IDs from SAbDab 2: {len(unique_pdbs)}")

    # ── Resolution screening (exclude >= max_resolution Angstroms) ──────
    # Early filter so we don't waste time parsing/RIOT on low-resolution structures.
    # Resolution looked up from SAbDab 2 first, then CIF file as fallback.
    # PDBs with unknown resolution are KEPT (conservative — don't drop data).
    print(f"\nScreening resolution (cutoff: < {max_resolution} A)...")
    kept_pdbs, resolution_excluded = screen_by_resolution(
        unique_pdbs, sabdab2, structure_base_dirs, max_resolution=max_resolution
    )

    if resolution_excluded:
        excl_path = os.path.join(output_dir, 'stage1_resolution_exclusions.json')
        write_json(resolution_excluded, excl_path)
        print(f"  Excluded {len(resolution_excluded)} PDBs with resolution >= {max_resolution} A -> {excl_path}")
        for rec in sorted(resolution_excluded, key=lambda x: x['pdb_code']):
            print(f"    {rec['pdb_code']}: {rec['resolution']:.2f} A (from {rec['source']})")
    else:
        print("  All PDBs pass resolution cutoff")

    n_dropped = len(unique_pdbs) - len(kept_pdbs)
    unique_pdbs = kept_pdbs
    print(f"  PDBs remaining after resolution screen: {len(unique_pdbs)} ({n_dropped} dropped)")

    # ── Load RCSB FASTA records ────────────────────────────────────────
    # RCSB supplies the canonical sequence and chain/entity provenance.  Its
    # historical ab_groups/ag_groups containers are not trusted as labels:
    # every sequence below is classified by RIOT.
    rcsb_cache = load_rcsb_fasta_cache(rcsb_cache_path)
    if not rcsb_cache:
        raise ValueError('Stage 1 requires a readable --rcsb-cache with RCSB FASTA sequences')
    all_entries = []
    missing_rcsb = []
    for pdb_code in unique_pdbs:
        rcsb_entry = rcsb_cache.get(pdb_code.upper())
        records = rcsb_fasta_records(rcsb_entry) if rcsb_entry and not rcsb_entry.get('error') else []
        if not records:
            raise ValueError(f'Missing FASTA records for {pdb_code}; supply an audited cache.')
        for record_index, record in enumerate(records, start=1):
            # One sequence record can represent several crystallographic copies;
            # retain the first ID as a stable record identifier and all IDs for
            # Stage 2 mapping/audit.
            chain_ids = record['chain_ids']
            sequence = record['sequence']
            all_entries.append({
                'pdb_code': pdb_code,
                'chain_id': chain_ids[0],
                'rcsb_chain_ids': chain_ids,
                'rcsb_fasta_record_id': f'{pdb_code}_FASTA_{record_index:03d}',
                'rcsb_description': record['description'],
                'rcsb_source_container': record['source_container'],
                'fasta_sequence': sequence,
                'sequence': sequence,  # compatibility with downstream consumers
                'seq_length': len(sequence),
                'is_antibody_chain': None,
            })
    if missing_rcsb:
        print(f"  Warning: {len(missing_rcsb)} PDBs missing RCSB FASTA cache records: {', '.join(missing_rcsb)}")
    print(f"\nRCSB FASTA records loaded: {len(all_entries)} across {len(unique_pdbs) - len(missing_rcsb)} PDBs")

    # ── Run RIOT annotation on ALL protein chains ──────────────────────
    # Run RIOT on every RCSB FASTA sequence.  This is the sole classification
    # step — cache labels never override RIOT.
    all_protein_entries = [e for e in all_entries if e['seq_length'] >= 50]

    # Collect unique sequences to avoid redundant RIOT calls
    unique_seq_list = []
    seen_seqs = set()
    for entry in all_protein_entries:
        seq = entry['fasta_sequence']
        if seq not in seen_seqs:
            seen_seqs.add(seq)
            unique_seq_list.append(seq)

    n_dupes = len(all_protein_entries) - len(unique_seq_list)
    print(f"\nRunning RIOT on {len(unique_seq_list)} unique sequences "
          f"({n_dupes} duplicate chains will reuse cached results)...")

    if not unique_seq_list:
        raise ValueError('No sequences eligible for RIOT; check the input structures and FASTA cache.')
    num_workers = min(max(1, int(os.environ.get('AMAB_WORKERS', '2'))), len(unique_seq_list))
    riot_seq_cache = {}  # seq -> riot_result
    ok_count = 0
    error_count = 0

    ctx = mp.get_context('spawn')
    with ctx.Pool(processes=num_workers) as pool:
        for seq, result in pool.imap(_riot_worker, unique_seq_list, chunksize=10):
            riot_seq_cache[seq] = result
            if result['is_antibody']:
                ok_count += 1
            if result.get('error'):
                error_count += 1
            if ok_count % 500 == 0 or len(riot_seq_cache) == len(unique_seq_list):
                print(f"  RIOT: {len(riot_seq_cache)}/{len(unique_seq_list)} "
                      f"(confirmed Ab: {ok_count}, errors: {error_count})", flush=True)

    if error_count:
        raise ValueError(f'RIOT returned {error_count} errors; inspect the input before proceeding.')
    # Map RIOT results back to ALL entries using sequence cache
    # IMPORTANT: Update is_antibody_chain based on RIOT results.
    # RIOT is the sole classifier — no database annotation overrides it.
    reclassified = 0
    for entry in all_protein_entries:
        seq = entry['fasta_sequence']
        if seq in riot_seq_cache:
            entry['riot_result'] = riot_seq_cache[seq]
            # RIOT is authoritative for chain role at this stage.  This also
            # corrects RCSB antibody labels that RIOT rejects.
            was_non_ab = not entry['is_antibody_chain']
            entry['is_antibody_chain'] = riot_seq_cache[seq]['is_antibody']
            if was_non_ab and entry['is_antibody_chain']:
                reclassified += 1
        else:
            entry['riot_result'] = {'is_antibody': False, 'domains': [], 'error': 'cache_miss'}

    # Entries below 50 AA get empty RIOT result
    for entry in all_entries:
        if entry['seq_length'] < 50 and 'riot_result' not in entry:
            entry['riot_result'] = {'is_antibody': False, 'domains': [], 'error': 'sequence_too_short'}
            entry['is_antibody_chain'] = False

    print(f"  RIOT complete: {len(riot_seq_cache)} unique sequences processed")
    if reclassified:
        print(f"  Reclassified {reclassified} chains: initially non-Ab, RIOT says antibody")

    # ── Enforce minimum antigen length at PDB level ─────────────────────
    # Chains under 50 aa were deliberately not sent to RIOT and therefore
    # remain antigen candidates.  Keep a complex if at least one antigen is
    # five residues or longer; otherwise exclude the entire PDB explicitly.
    entries_by_pdb = defaultdict(list)
    for entry in all_entries:
        entries_by_pdb[entry['pdb_code']].append(entry)

    excluded_pdbs = []
    for pdb_code, chains in sorted(entries_by_pdb.items()):
        reason = antigen_exclusion_reason(chains)
        if reason:
            antigen_lengths = {
                entry['chain_id']: entry.get('seq_length', 0)
                for entry in chains
                if not entry.get('riot_result', {}).get('is_antibody', False)
            }
            excluded_pdbs.append({
                'pdb_code': pdb_code,
                'reason': reason,
                'antigen_chain_lengths': antigen_lengths,
            })

    excluded_codes = {row['pdb_code'] for row in excluded_pdbs}
    if excluded_codes:
        all_entries = [entry for entry in all_entries if entry['pdb_code'] not in excluded_codes]
        exclusions_path = os.path.join(output_dir, 'stage1_antigen_exclusions.json')
        write_json(excluded_pdbs, exclusions_path)
        print(f"  Excluded {len(excluded_codes)} PDBs without an antigen >=5 aa -> {exclusions_path}")

    # ── Classify each chain based on RIOT results ──────────────────────
    ab_entries = [e for e in all_entries if e.get('riot_result', {}).get('is_antibody')]

    vh_chains = []
    vl_chains = []
    vhh_chains = []
    scfv_candidates = []  # Chains with both VH and VL domains
    non_ab_as_antibody = []  # RCSB says Ab but RIOT disagrees

    for entry in ab_entries:
        riot = entry['riot_result']
        domains = riot.get('domains', [])

        domain_types = [d['type'] for d in domains]
        has_vh = 'VH' in domain_types
        has_vl = 'VL' in domain_types
        has_vhh = 'VHH' in domain_types

        if has_vh and has_vl:
            entry['chain_classification'] = 'scfv'
            scfv_candidates.append(entry)
        elif has_vh and not has_vl:
            entry['chain_classification'] = 'vh'
            vh_chains.append(entry)
        elif has_vl and not has_vh:
            entry['chain_classification'] = 'vl'
            vl_chains.append(entry)
        elif has_vhh:
            entry['chain_classification'] = 'vhh'
            vhh_chains.append(entry)
        else:
            entry['chain_classification'] = 'non_antibody'
            if riot.get('is_antibody'):
                # RIOT says Ab but no VH/VL/VHH — atypical
                pass
            else:
                non_ab_as_antibody.append(entry)

    # ── Post-classification: Reclassify short VH chains as VHH ──────────
    # VHH nanobodies use IGH genes (classified as 'vh' by _classify_locus).
    # Heuristic: VH chain < 150 AA with no constant region → likely VHH.
    # CRITICAL: Only reclassify if NO VL partner exists in the same PDB,
    # otherwise we'd mislabel a Fab heavy chain as VHH.

    # Build set of PDBs that have VL chains (Fab present)
    pdbs_with_vl = {e['pdb_code'] for e in ab_entries
                    if e.get('riot_result', {}).get('domains') and
                       any(d['type'] == 'VL' for d in e.get('riot_result', {}).get('domains', []))}

    vhh_reclassified = 0
    for entry in vh_chains[:]:  # Copy list to allow modification
        seq_len = entry.get('seq_length', 0)
        domains = entry.get('riot_result', {}).get('domains', [])
        pdb_code = entry['pdb_code']
        # VHH: short sequence, single domain, no VL partner in same PDB
        if (seq_len < 150 and len(domains) == 1 and
                pdb_code not in pdbs_with_vl):
            vh_chains.remove(entry)
            entry['chain_classification'] = 'vhh'
            vhh_chains.append(entry)
            vhh_reclassified += 1

    print(f"\nChain classification summary:")
    print(f"  VH chains:     {len(vh_chains)}")
    print(f"  VL chains:     {len(vl_chains)}")
    print(f"  VHH chains:    {len(vhh_chains)} ({vhh_reclassified} reclassified from VH)")
    print(f"  scFv candidates (VH+VL in one chain): {len(scfv_candidates)}")
    print(f"  Non-Ab (RCSB said Ab, RIOT disagreed): {len(non_ab_as_antibody)}")

    # ── V-region exact dedup + near-duplicate merge ────────────────────
    # After RIOT classifies chains, extract V-region sequences and:
    #   1) Deduplicate by exact normalized V-region string (keep one rep per PDB/type)
    #   2) Run pairwise Smith-Waterman local alignment on reps to merge >=95% similar groups
    #      with priority ordering (longest seq first, lexicographic tie-break)
    # Pair counting runs on merged representatives, not raw chain list.
    print(f"\nV-region exact dedup + near-duplicate merge (>=95% local identity)...")
    deduped_entries, near_dup_pairs = _dedup_v_region_representatives(all_entries)
    n_ab_reps = len(deduped_entries) - sum(
        1 for e in all_entries if not e.get('riot_result', {}).get('is_antibody')
    )
    n_ab_before = sum(1 for e in all_entries if e.get('riot_result', {}).get('is_antibody'))
    merged_pairs = sum(1 for p in near_dup_pairs if p.get('merged'))
    print(f"  Ab chains: {n_ab_before} → {n_ab_reps} representatives "
          f"({n_ab_before - n_ab_reps} duplicates collapsed, "
          f"{merged_pairs} near-duplicate pairs merged)")

    # Write near-duplicate report for manual review
    _write_near_dup_report(near_dup_pairs, output_dir)

    # ── Count unique VH-VL sequence pairs per PDB (on deduped reps) ────
    # Rule: one unique VH-VL FASTA sequence pair = one AbEntry.
    # Uses exact string matching on normalized V-region sequences.
    count_and_label_ab_pairs(deduped_entries)

    # Propagate pair labels from representatives back to all physical copies.
    # Representatives carry 'ab_pair_number'/'ab_pair_type'; extras that were
    # collapsed during dedup need the same labels so Stage 2 can group correctly.
    rep_labels = {}  # (pdb_code, chain_id) -> (pair_num, pair_type)
    for entry in deduped_entries:
        if 'ab_pair_number' in entry:
            key = (entry['pdb_code'], entry['chain_id'])
            rep_labels[key] = (entry['ab_pair_number'], entry['ab_pair_type'])
            # Also store on extra copy chain IDs recorded during dedup
            for extra_cid in entry.get('v_region_rep_chain_ids', [entry['chain_id']])[1:]:
                rep_labels[(entry['pdb_code'], extra_cid)] = (
                    entry['ab_pair_number'], entry['ab_pair_type']
                )

    # Copy pair labels + expected count from reps to all original entries
    pdb_expected = {}  # pdb_code -> expected_ab_entries
    for entry in deduped_entries:
        if 'pdb_expected_ab_entries' in entry:
            pdb_expected[entry['pdb_code']] = entry['pdb_expected_ab_entries']

    for entry in all_entries:
        key = (entry['pdb_code'], entry['chain_id'])
        if key in rep_labels:
            entry['ab_pair_number'] = rep_labels[key][0]
            entry['ab_pair_type'] = rep_labels[key][1]
        if entry['pdb_code'] in pdb_expected:
            entry['pdb_expected_ab_entries'] = pdb_expected[entry['pdb_code']]


    # ── Mark non-primary merged chains as suppressed ──────────────────────
    # Chains that were merged into near-duplicate groups but are NOT the primary
    # representative should be excluded from Stage 2 AbEntry creation.
    primary_chain_ids = set()
    for entry in deduped_entries:
        if entry.get('riot_result', {}).get('is_antibody'):
            primary_chain_ids.add((entry['pdb_code'], entry['chain_id']))
    
    for entry in all_entries:
        if entry.get('riot_result', {}).get('is_antibody'):
            key = (entry['pdb_code'], entry['chain_id'])
            if key not in primary_chain_ids:
                # Non-primary chains from exact dedup or near-duplicate merge -> suppress
                entry['v_suppressed_by_merge'] = True

    # Rebuild ab_entries reference (all original entries, now labeled)
    ab_entries = [e for e in all_entries if e.get('riot_result', {}).get('is_antibody')]

    # ── Build PDB-level summary ────────────────────────────────────────
    pdb_summary = {}
    for entry in all_entries:
        pc = entry['pdb_code']
        if pc not in pdb_summary:
            pdb_summary[pc] = {
                'pdb_code': pc,
                'ab_chains': [],
                'ag_chains': [],
                'expected_ab_entries': 0,
            }
        if entry['is_antibody_chain']:
            pdb_summary[pc]['ab_chains'].append(entry['chain_id'])
            # Update expected_ab_entries from antibody chains (fixes bug where Ag first → 0)
            exp = entry.get('pdb_expected_ab_entries')
            if exp is not None:
                pdb_summary[pc]['expected_ab_entries'] = exp
            # Carry pair labels into summary
            if 'ab_pair_number' in entry:
                pdb_summary[pc].setdefault('pair_labels', {})[entry['chain_id']] = {
                    'pair_number': entry['ab_pair_number'],
                    'pair_type': entry.get('ab_pair_type', ''),
                }
        else:
            pdb_summary[pc]['ag_chains'].append(entry['chain_id'])

    # ── Enrich domain records with domain_id ───────────────────────────
    # Per v8 spec: Each domain gets a unique identifier for downstream tracking.
    for entry in ab_entries:
        domains = entry.get('riot_result', {}).get('domains', [])
        for idx, dom in enumerate(domains):
            dom['domain_id'] = f"{entry['pdb_code']}_{entry['chain_id']}_{idx:02d}"

    # ── Write outputs ──────────────────────────────────────────────────
    output_path = os.path.join(output_dir, 'stage1_antibody_entries.json')
    write_json(all_entries, output_path)
    print(f"\nWrote {len(all_entries)} entries -> {output_path}")

    # Split outputs per v8 spec
    ab_only_entries = [e for e in all_entries if e.get('riot_result', {}).get('is_antibody')]
    non_ab_entries = [e for e in all_entries if not e.get('riot_result', {}).get('is_antibody')]
    failed_entries = [e for e in all_entries if e.get('riot_result', {}).get('error')]

    chain_ann_path = os.path.join(output_dir, 'stage1_chain_annotations.json')
    write_json(ab_only_entries, chain_ann_path)
    print(f"Chain annotations (antibody only) -> {chain_ann_path}")

    non_ab_path = os.path.join(output_dir, 'stage1_non_antibody_chains.json')
    write_json(non_ab_entries, non_ab_path)
    print(f"Non-antibody chains -> {non_ab_path}")

    fail_path = os.path.join(output_dir, 'stage1_annotation_failures.json')
    write_json(failed_entries, fail_path)
    print(f"Annotation failures -> {fail_path}")

    # PDB summary for debugging
    summary_path = os.path.join(output_dir, 'stage1_pdb_summary.json')
    write_json(list(pdb_summary.values()), summary_path)
    print(f"PDB summary -> {summary_path}")

    # SAbDab 2 cross-reference (for Stage 3 pairing validation)
    sabdab_xref = {}
    for pdb_code, ann_list in sabdab2.items():
        sabdab_xref[pdb_code] = ann_list
    xref_path = os.path.join(output_dir, 'stage1_sabdab_xref.json')
    write_json(sabdab_xref, xref_path)
    print(f"SAbDab 2 cross-reference -> {xref_path}")

    # Stats
    stats = {
        'total_pdbs': len(unique_pdbs),
        'pdbs_excluded_resolution_ge_4A': len(resolution_excluded),
        'pdbs_after_resolution_screen': len(unique_pdbs),
        'pdbs_processed': len(pdb_summary),
        'total_chain_entries': len(all_entries),
        'vh_chains': len(vh_chains),
        'vl_chains': len(vl_chains),
        'vhh_chains': len(vhh_chains),
        'scfv_candidates': len(scfv_candidates),
        'non_ab_misannotation': len(non_ab_as_antibody),
        'riot_reclassified_ag_to_ab': reclassified,
        'pdbs_excluded_no_antigen_ge_5aa': len(excluded_pdbs),
        'expected_total_ab_entries': sum(
            s.get('expected_ab_entries', 0) for s in pdb_summary.values()
        ),
    }
    stats_path = os.path.join(output_dir, 'stage1_stats.json')
    write_json(stats, stats_path)

    print(f"\n{'=' * 70}")
    print("Stage 1 Complete!")
    for k, v in stats.items():
        print(f"  {k}: {v}")

    return output_path


def main():
    parser = argparse.ArgumentParser(description='Stage 1: Build antibody entries')
    parser.add_argument('--sabdab2-dir', required=True,
                        help='Path to SAbDab 2 CSV directory or file')
    parser.add_argument('--structure-dirs', nargs='+', required=True,
                        help='Directories containing structure CIF files '
                             '(chain sequences extracted directly from these files)')
    parser.add_argument('--output', '-o', required=True,
                        help='Output directory')
    parser.add_argument('--rcsb-cache', required=True,
                        help='Local RCSB FASTA JSON cache, including all selected PDBs')
    parser.add_argument('--fixture-count', type=int, default=0,
                        help='Limit to first N PDBs for testing (0 = all)')
    parser.add_argument('--max-resolution', type=float, default=4.0,
                        help='Maximum resolution in Angstroms (default: 4.0). '
                             'PDBs with resolution >= this value are excluded.')
    args = parser.parse_args()

    build_stage1_entries(
        sabdab2_dir=args.sabdab2_dir,
        output_dir=args.output,
        structure_base_dirs=args.structure_dirs,
        rcsb_cache_path=args.rcsb_cache,
        fixture_count=args.fixture_count,
        max_resolution=args.max_resolution,
    )


if __name__ == "__main__":
    main()
