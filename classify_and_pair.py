#!/usr/bin/env python3
"""Stage 2: Classify antibody architecture + pair VH/VL via structural matching + create AbEntries.

Completely SAbDab-free approach. For each PDB:
  1. Parse the structure file (CIF) to extract physical chain sequences and coordinates.
  2. Group unique V-region FASTA sequences from Stage 1 RIOT output into VH-groups and VL-groups.
  3. Match each FASTA group to physical chains using Smith-Waterman local alignment.
  4. Corruption check: if >3 AAs missing in CDR1-CDR2-CDR3 regions when aligning,
     mark that chain as corrupted. If ALL chains for a FASTA group are corrupted, exclude the
     Ab entry with reason "file_corruption".
  5. Select representative VH chain (highest NW score; lexicographically smallest ID as tie-break).
  6. For FABs: find VL partner by Cα proximity (>20 Cα contacts at 8Å within the same PDB).
  7. Find antigen chains using SAAINT confidence rules:
       - >=5 antibody interface residues in contact
       - >=5 of those from CDR loops
       - CDR residues >=25% of total antibody interface
     Every antibody architecture must have at least one SAAINT-validated,
     physically contacting antigen chain before it becomes an AbEntry.
  8. Create AbEntries with fingerprint dedup: one unique VH-VL FASTA pair = one AbEntry.

Core rule: one unique VH-VL FASTA sequence pair = one AbEntry per PDB.

Output: stage2_ab_entries.json — one record per unique antibody identity.
"""

import argparse
import csv
import json
import os
import sys
from collections import defaultdict

from pdb_utils import (
    write_json, normalize_chain_id, parse_structure, build_chain_coord_cache,
    count_contacts_cached, chains_in_contact_cached, find_contacting_chains_cached,
)
from seq_compare import smith_waterman_local_with_alignment


# ─── Constants ──────────────────────────────────────────────────────

MIN_CA_CONTACTS_VH_VL = 20       # Cα pairs at 8Å for valid VH-VL interface
MAX_CDR_MISSING_AA = 3           # Max missing AAs in CDR regions before chain is "corrupted"
NW_MATCH_SCORE = 2
NW_MISMATCH_PENALTY = -1
NW_GAP_PENALTY = -1
MIN_NW_IDENTITY_PCT = 80.0        # Diagnostic only; mismatch gate is authoritative
MAX_FASTA_STRUCTURE_MISMATCHES = 2 # More substitutions means this is not the same chain

# SAAINT antigen confidence thresholds. A contacting candidate antigen passes
# when it satisfies any one of these three interface criteria.
SAAINT_MIN_AB_INTERFACE_RESIDUES = 5
SAAINT_MIN_CDR_INTERFACE_RESIDUES = 5
SAAINT_MIN_CDR_FRACTION = 0.25

# Antigen quality (carried over from Stage 5 fixes)
MIN_ANTIGEN_LENGTH = 5           # Minimum antigen chain length


# ─── IMGT Region Classification ─────────────────────────────────────

def imgt_position_to_region(imgt_pos):
    """Map an IMGT residue position to FR/CDR region name.

    Standard IMGT V-domain boundaries:
      FR1  : 1-26
      CDR1 : 27-38
      FR2  : 39-56
      CDR2 : 57-69
      FR3  : 70-85 (includes D-J for heavy)
      CDR3 : 86-95 (superseding FR3 86-95 boundary, CDR3 = 100-114 in some schemes;
                we use IMGT standard: CDR3 starts at position ~95 for heavy, ~94 for light.
                For simplicity, treat 86-100 as CDR3 region.)
      FR4  : 101-128

    Returns 'FR' or 'CDR' category, or None if outside V-domain range.
    """
    try:
        pos = int(imgt_pos)
    except (ValueError, TypeError):
        return None
    if pos < 1 or pos > 128:
        return None
    if pos <= 26:
        return 'FR'      # FR1
    if pos <= 38:
        return 'CDR'     # CDR1
    if pos <= 56:
        return 'FR'      # FR2
    if pos <= 69:
        return 'CDR'     # CDR2
    if pos <= 85:
        return 'FR'      # FR3
    if pos <= 100:
        return 'CDR'     # CDR3 (extended to cover heavy-chain D-J region)
    # FR4
    return 'FR'


def get_cdr_mask_from_imgt(imgt_numbering):
    """Build a boolean mask over the V-region domain sequence indicating CDR positions.

    Returns list of bool, one per residue in the domain sequence (by query_index).
    True = CDR, False = FR. Resides without IMGT mapping default to False (FR).
    """
    if not imgt_numbering:
        return []
    # Stage 1 RIOT annotations carry full-FASTA offsets in
    # chain_sequence_index.  Older records have only domain-relative
    # query_index, which remains a compatible fallback.
    def fasta_index(item):
        return item.get('chain_sequence_index', item.get('query_index', item.get('domain_index', 0)))

    max_idx = max(fasta_index(item) or 0 for item in imgt_numbering) + 1
    mask = [False] * max_idx
    for item in imgt_numbering:
        qidx = fasta_index(item)
        if qidx is None:
            continue
        region = imgt_position_to_region(item.get('imgt'))
        if region == 'CDR' and 0 <= qidx < len(mask):
            mask[qidx] = True
    return mask


# ─── Domain Info Extraction (from Stage 1 RIOT output) ──────────────

def extract_domain_info(entry):
    """Extract domain information from a Stage 1 chain entry.

    Returns list of dicts with keys: type, v_allele, j_allele, d_allele, locus,
    riot_query_aligned (RIOT-aligned observed V-region sequence), imgt_numbering,
    chain_sequence_start, chain_sequence_end.
    """
    domains = []
    riot_result = entry.get('riot_result', {})
    for dom in riot_result.get('domains', []):
        dom_type = dom.get('type', 'UNKNOWN')
        domain_dict = {
            'type': dom_type,
            'v_allele': dom.get('v_allele', ''),
            'j_allele': dom.get('j_allele', ''),
            'd_allele': dom.get('d_allele', ''),
            'locus': dom.get('locus', ''),
        }
        # Observed V-region sequence from RIOT
        if 'riot_query_aligned' in dom:
            domain_dict['riot_query_aligned'] = dom['riot_query_aligned']
        elif 'riot_sequence' in dom:
            domain_dict['riot_query_aligned'] = dom['riot_sequence']

        # IMGT numbering for residue mapping + CDR identification
        if 'imgt_numbering' in dom:
            domain_dict['imgt_numbering'] = dom['imgt_numbering']

        # Structural boundaries of this domain within the full chain sequence
        domain_dict['chain_sequence_start'] = dom.get('chain_sequence_start')
        domain_dict['chain_sequence_end'] = dom.get('chain_sequence_end')

        domains.append(domain_dict)
    return domains


def classify_chain(entry):
    """Classify a chain entry based on RIOT domain results.

    Returns: 'vh', 'vl', 'scfv', or 'non_antibody' (VHH treated as VH).
    """
    if not entry.get('riot_result', {}).get('is_antibody'):
        return 'non_antibody'

    domains = extract_domain_info(entry)
    domain_types = {d['type'] for d in domains}

    if 'VH' in domain_types and 'VL' in domain_types:
        return 'scfv'
    elif 'VHH' in domain_types or 'VH' in domain_types:
        return 'vh'
    elif 'VL' in domain_types:
        return 'vl'
    else:
        return 'non_antibody'


def get_v_region_sequence(entry, chain_type):
    """Extract V-region FASTA sequence for a chain from RIOT output.

    Returns the observed (mutated) V-region sequence, not germline.
    """
    target_type = chain_type.upper()
    domains = extract_domain_info(entry)
    for dom in domains:
        if dom.get('type') == target_type:
            seq = dom.get('riot_query_aligned', '') or dom.get('riot_sequence', '')
            if seq and len(seq) >= 50:
                return seq
    # Fallback to full chain sequence (includes constant region — imperfect)
    return entry.get('sequence', '')


def get_imgt_numbering(entry, chain_type):
    """Return IMGT numbering list for a domain type."""
    target_type = chain_type.upper()
    for domain in extract_domain_info(entry):
        if domain.get('type') == target_type:
            records = domain.get('imgt_numbering') or []
            sequence = domain.get('riot_query_aligned', '')
            numbered = ''.join(item.get('aa', '?') for item in records)
            if sequence and len(numbered) > len(sequence):
                start = numbered.find(sequence)
                if start < 0 or numbered.find(sequence, start + 1) >= 0:
                    raise ValueError('Ambiguous RIOT domain in positional numbering')
                aligned = records[start:start + len(sequence)]
                if all('query_index' not in item for item in aligned):
                    return [dict(domain_index=index, imgt=item['imgt'], aa=item['aa'])
                            for index, item in enumerate(aligned)]
                return aligned
            return records
    return []


def get_domain_alleles(entry, domain_types):
    """Return the representative V/J calls for an annotated domain."""
    if not entry:
        return '', ''
    for domain in extract_domain_info(entry):
        if domain['type'] in domain_types:
            return domain.get('v_allele', ''), domain.get('j_allele', '')
    return '', ''


def physical_chain_ids(entry):
    """Return every physical chain represented by a Stage 1 FASTA record."""
    return entry.get('rcsb_chain_ids') or [entry['chain_id']]


# ─── Corruption Check ──────────────────────────────────────────────

def check_chain_corruption(aligned_fasta, aligned_struct, cdr_mask, fasta_start=0,
                           fasta_end=None, fasta_length=None):
    """Check if the structural chain is corrupted by counting missing CDR residues.

    Compare the Smith-Waterman alignment of FASTA V-region (seq1) vs structural chain (seq2).
    Count positions where the FASTA has a residue but the structure has a gap ('-').
    Only count gaps that fall within CDR regions (CDR1-CDR3).

    Args:
        aligned_fasta: Aligned FASTA V-region sequence (may contain '-' for gaps).
        aligned_struct: Aligned structural chain sequence (may contain '-' for gaps).
        cdr_mask: Boolean mask over the original FASTA sequence, True = CDR position.

    Returns:
        (is_corrupted: bool, missing_cdr_count: int)
    """
    fasta_end = fasta_start + sum(residue != '-' for residue in aligned_fasta) \
        if fasta_end is None else fasta_end
    fasta_length = len(cdr_mask) if fasta_length is None else fasta_length
    missing_in_cdr = sum(cdr_mask[:fasta_start]) + sum(cdr_mask[fasta_end:fasta_length])
    fasta_idx = fasta_start  # Index into the original FASTA sequence (skip gaps)

    for f_res, s_res in zip(aligned_fasta, aligned_struct):
        if f_res == '-':
            # Gap in FASTA → extra residue in structure (terminal overhang), skip
            continue
        # f_res is a real residue from the FASTA V-region
        if s_res == '-':
            # Missing in structure — count only CDR positions.
            if fasta_idx < len(cdr_mask) and cdr_mask[fasta_idx]:
                missing_in_cdr += 1
        fasta_idx += 1

    is_corrupted = missing_in_cdr > MAX_CDR_MISSING_AA
    return is_corrupted, missing_in_cdr


# ─── Match FASTA Groups to Physical Chains ──────────────────────────

def match_fasta_to_physical_chains(fasta_groups, structural_seqs, coord_cache,
                                    chain_entries_by_id, group_type='vh'):
    """Match each FASTA V-group to physical chains via Smith-Waterman alignment.

    Args:
        fasta_groups: Dict mapping normalized_v_seq -> list of Stage 1 entries.
                      Separate dicts for VH and VL groups.
        structural_seqs: Dict mapping chain_id -> full structural AA sequence (from CIF).
        coord_cache: Coordinate cache from build_chain_coord_cache().
        chain_entries_by_id: Dict mapping chain_id -> Stage 1 entry.
        group_type: 'vh' or 'vl' — the type of entries in fasta_groups.

    Returns:
        matches: List of dicts with keys:
            fasta_seq (normalized), group_type ('vh'|'vl'),
            chain_matches: list of {chain_id, nw_identity, nw_aligned_len, nw_score,
                               is_corrupted, missing_cdr_aa, aligned_fasta, aligned_struct}
    """
    all_results = []

    for fasta_norm_seq, entries in fasta_groups.items():
        # Physical chains are matched to the full RCSB FASTA sequence.  The
        # group key remains the RIOT V-region sequence for Ab identity/dedup.
        fasta_seq = entries[0].get('fasta_sequence', entries[0].get('sequence', ''))

        # Get CDR mask for corruption check
        if group_type == 'scfv':
            cdr_numbering = []
            for domain in extract_domain_info(entries[0]):
                if domain.get('type') in ('VH', 'VHH', 'VL'):
                    cdr_numbering.extend(domain.get('imgt_numbering') or [])
            cdr_mask = get_cdr_mask_from_imgt(cdr_numbering)
        else:
            cdr_mask = get_cdr_mask_from_imgt(
                get_imgt_numbering(entries[0], group_type)
            )

        chain_matches = []
        min_match_length = MIN_ANTIGEN_LENGTH if group_type == 'antigen' else 50

        for cid, struct_seq in structural_seqs.items():
            if not struct_seq or len(struct_seq) < min_match_length:
                continue

            # Local alignment tolerates missing or engineered structure fragments.
            result = smith_waterman_local_with_alignment(fasta_seq, struct_seq)
            if result is None:
                continue

            identity_pct, aligned_len, matches_count, mismatches, gaps, \
                aligned_fasta, aligned_struct = result[:7]
            fasta_start = result[7] if len(result) > 7 else 0
            fasta_end = fasta_start + sum(residue != '-' for residue in aligned_fasta)

            # Score = identity * aligned_length (higher = better match)
            nw_score = identity_pct * aligned_len

            # Missing structural residues are gaps and are tolerated.  Actual
            # substitutions are not: more than two proves this is another chain.
            if aligned_len < min_match_length or mismatches > MAX_FASTA_STRUCTURE_MISMATCHES:
                continue

            # Corruption check
            is_corrupted, missing_cdr = False, 0
            if cdr_mask:
                is_corrupted, missing_cdr = check_chain_corruption(
                    aligned_fasta, aligned_struct, cdr_mask, fasta_start,
                    fasta_end, len(fasta_seq)
                )

            chain_matches.append({
                'chain_id': cid,
                'nw_identity': round(identity_pct, 1),
                'nw_aligned_len': aligned_len,
                'nw_score': round(nw_score, 1),
                'nw_mismatches': mismatches,
                'nw_gaps': gaps,
                'is_corrupted': is_corrupted,
                'missing_cdr_aa': missing_cdr,
                'aligned_fasta': aligned_fasta,
                'aligned_struct': aligned_struct,
                'fasta_start': fasta_start,
                'fasta_end': fasta_end,
            })

        # Sort by score descending, then chain_id ascending for tie-break
        chain_matches.sort(key=lambda x: (-x['nw_score'], x['chain_id']))

        all_results.append({
            'fasta_seq': fasta_norm_seq,
            'group_type': group_type,
            'entries': entries,
            'chain_matches': chain_matches,
        })

    return all_results


# ─── Cα Contact Counting (for VH-VL proximity) ──────────────────────

def count_ca_contacts(coord_cache, chain_a_id, chain_b_id, threshold_ang=8.0):
    """Count Cα atom pairs within threshold distance between two chains.

    Args:
        coord_cache: From build_chain_coord_cache().
        chain_a_id, chain_b_id: Chain IDs to compare.
        threshold_ang: Distance cutoff in Angstroms (default 8Å).

    Returns:
        Integer count of Cα pairs within threshold.
    """
    entry_a = coord_cache.get(chain_a_id)
    entry_b = coord_cache.get(chain_b_id)
    if entry_a is None or entry_b is None:
        return 0

    ca_a = entry_a.get('ca')
    ca_b = entry_b.get('ca')
    if ca_a is None or ca_b is None:
        return 0

    import numpy as np
    threshold_sq = threshold_ang ** 2
    diffs = ca_a[np.newaxis, :, :] - ca_b[:, np.newaxis, :]
    dists_sq = np.sum(diffs ** 2, axis=2)
    return int(np.sum(dists_sq <= threshold_sq))


# ─── Find VL Partner by Proximity ──────────────────────────────────

def find_vl_partner_by_proximity(vh_chain_id, vl_candidate_ids, coord_cache,
                                  min_ca_contacts=MIN_CA_CONTACTS_VH_VL):
    """Find the VL chain in physical contact with a given VH chain.

    Counts Cα pairs within 8Å between VH and each VL candidate.
    Returns the VL with the most contacts (must exceed threshold).

    Args:
        vh_chain_id: Chain ID of the selected VH.
        vl_candidate_ids: List of chain IDs that are candidates for VL pairing.
        coord_cache: Coordinate cache from build_chain_coord_cache().
        min_ca_contacts: Minimum Cα contacts required (default 20).

    Returns:
        (best_vl_id, contact_count) or None if no candidate meets threshold.
    """
    best_vl = None
    best_contacts = 0

    for vl_id in sorted(vl_candidate_ids):
        if vl_id == vh_chain_id:
            continue
        contacts = count_ca_contacts(coord_cache, vh_chain_id, vl_id)
        if contacts > best_contacts:
            best_contacts = contacts
            best_vl = vl_id

    if best_vl is not None and best_contacts >= min_ca_contacts:
        return (best_vl, best_contacts)
    return None


# ─── Antigen Finding (SAAINT Rules + Quality Filters) ──────────────

def count_interface_residues(coord_cache, ab_chain_ids, ag_chain_id):
    """Count antibody interface residues that contact an antigen chain.

    An "interface residue" is any residue whose heavy atoms are within 5Å of
    any heavy atom in the antigen chain.

    Returns:
        total_interface_count: Number of distinct antibody residues in contact.
    """
    import numpy as np

    # Build per-residue CA coordinate list for each Ab chain
    ab_residue_cas = []  # List of (chain_id, res_index, ca_coord)

    for cid in ab_chain_ids:
        entry = coord_cache.get(cid)
        if entry is None:
            continue
        ca_coords = entry.get('ca')
        if ca_coords is None:
            continue
        # Each CA represents one residue
        for idx, coord in enumerate(ca_coords):
            ab_residue_cas.append((cid, idx, coord))

    if not ab_residue_cas:
        return 0

    # Get antigen heavy atoms
    ag_entry = coord_cache.get(ag_chain_id)
    if ag_entry is None:
        return 0
    ag_heavy = ag_entry.get('heavy')
    if ag_heavy is None:
        return 0

    # For each Ab residue (represented by CA), check if within 5Å of any Ag heavy atom
    threshold_sq = 25.0  # 5Å^2
    interface_residues = set()

    for cid, res_idx, ca_coord in ab_residue_cas:
        diffs = ca_coord[np.newaxis, :] - ag_heavy
        dists_sq = np.sum(diffs ** 2, axis=1)
        if np.any(dists_sq <= threshold_sq):
            interface_residues.add((cid, res_idx))

    return len(interface_residues)


def count_cdr_interface_residues(coord_cache, ab_chain_ids, ag_chain_id,
                                  cdr_mask_by_chain):
    """Count CDR residues among the antibody-antigen interface.

    Args:
        coord_cache: Coordinate cache.
        ab_chain_ids: List of Ab chain IDs (VH + VL).
        ag_chain_id: Antigen candidate chain ID.
        cdr_mask_by_chain: Dict mapping chain_id -> CDR boolean mask (by residue index).

    Returns:
        Number of interface residues that fall within CDR regions.
    """
    import numpy as np

    threshold_sq = 25.0  # 5Å^2

    # Get antigen heavy atoms
    ag_entry = coord_cache.get(ag_chain_id)
    if ag_entry is None:
        return 0
    ag_heavy = ag_entry.get('heavy')
    if ag_heavy is None:
        return 0

    cdr_interface_count = 0

    for cid in ab_chain_ids:
        mask = cdr_mask_by_chain.get(cid)
        entry = coord_cache.get(cid)
        if entry is None or mask is None:
            continue

        ca_coords = entry.get('ca')
        if ca_coords is None:
            continue

        # Check each residue that's marked as CDR
        for res_idx, is_cdr in enumerate(mask):
            if not is_cdr:
                continue
            if res_idx >= len(ca_coords):
                continue
            # Check if this CDR residue CA is within 5Å of any Ag heavy atom
            diffs = ca_coords[res_idx][np.newaxis, :] - ag_heavy
            dists_sq = np.sum(diffs ** 2, axis=1)
            if np.any(dists_sq <= threshold_sq):
                cdr_interface_count += 1

    return cdr_interface_count


def build_cdr_mask_by_residue_index(entry, chain_type):
    """Build CDR mask indexed by residue index (CA order), not query_index.

    The coord_cache stores CA coordinates in structural order (one per residue).
    We need the CDR mask aligned to that same ordering.

    Strategy: Use IMGT numbering from RIOT to identify which domain residues are CDR,
    then map them to structural residue indices using chain_sequence_start/end bounds.
    """
    imgt_list = get_imgt_numbering(entry, chain_type)
    if not imgt_list:
        return None

    # Build mask by query_index first (from IMGT numbering)
    max_qidx = max(item.get('query_index', item.get('domain_index', 0)) for item in imgt_list) + 1
    cdr_by_qidx = [False] * max_qidx
    for item in imgt_list:
        qidx = item.get('query_index', item.get('domain_index'))
        if qidx is not None and 0 <= qidx < len(cdr_by_qidx):
            region = imgt_position_to_region(item.get('imgt'))
            if region == 'CDR':
                cdr_by_qidx[qidx] = True

    return cdr_by_qidx


def find_antigen_chains(ab_chain_ids, candidate_ag_entries, coord_cache,
                         vh_entry, vl_entry, excluded_chain_ids=None):
    """Find valid antigen chains using SAAINT confidence rules.

    Args:
        ab_chain_ids: List of Ab chain IDs (VH + VL for FAB, just VH/VL for others).
        candidate_ag_entries: List of non-antibody chain entries from Stage 1.
        coord_cache: Coordinate cache.
        vh_entry: Stage 1 entry for the VH chain (for CDR mask).
        vl_entry: Stage 1 entry for the VL chain (may be None for vh_only/vhh).

    Returns:
        List of validated antigen chain IDs.
    """
    excluded_chain_ids = set(excluded_chain_ids or [])

    # Build CDR masks for Ab chains
    cdr_mask_by_chain = {}

    if vh_entry:
        # ``chain_id`` is the RCSB FASTA record ID and can differ from the
        # author chain ID in the coordinate file. Attach CDR masks to the
        # already matched physical antibody chain instead.
        vh_cid = ab_chain_ids[0]
        mask_vh = build_cdr_mask_by_residue_index(vh_entry, 'vh')
        if mask_vh:
            cdr_mask_by_chain[vh_cid] = mask_vh

    if vl_entry:
        vl_cid = ab_chain_ids[-1]
        mask_vl = build_cdr_mask_by_residue_index(vl_entry, 'vl')
        if mask_vl:
            # In an scFv, VH and VL are mapped to one physical chain. Preserve
            # CDR positions from both domains instead of overwriting VH with VL.
            prior = cdr_mask_by_chain.get(vl_cid, [])
            if prior:
                size = max(len(prior), len(mask_vl))
                cdr_mask_by_chain[vl_cid] = [
                    (i < len(prior) and prior[i]) or
                    (i < len(mask_vl) and mask_vl[i])
                    for i in range(size)
                ]
            else:
                cdr_mask_by_chain[vl_cid] = mask_vl

    validated_ag = []

    for ag_entry in candidate_ag_entries:
        for ag_cid in physical_chain_ids(ag_entry):
            if ag_cid in excluded_chain_ids:
                continue

            # Quick proximity screen: check if any Ab chain contacts the antigen candidate
            has_contact = False
            for ab_cid in ab_chain_ids:
                if chains_in_contact_cached(coord_cache, ab_cid, ag_cid):
                    has_contact = True
                    break
            if not has_contact:
                continue

            # A candidate passes when at least one SAAINT interface criterion is met.
            total_interface = count_interface_residues(coord_cache, ab_chain_ids, ag_cid)
            cdr_interface = count_cdr_interface_residues(
                coord_cache, ab_chain_ids, ag_cid, cdr_mask_by_chain
            )
            cdr_fraction = cdr_interface / total_interface if total_interface > 0 else 0
            if not (
                total_interface >= SAAINT_MIN_AB_INTERFACE_RESIDUES
                or cdr_interface >= SAAINT_MIN_CDR_INTERFACE_RESIDUES
                or cdr_fraction >= SAAINT_MIN_CDR_FRACTION
            ):
                continue

            validated_ag.append(ag_cid)

    return validated_ag


def filter_antibody_like_chains(candidate_ag_ids, coord_cache, seq_map,
                                 vh_seq=None, vl_seq=None):
    """Remove chains that are actually antibody copies, not antigens.

    Uses conserved marker detection and Smith-Waterman alignment against VH/VL sequences.
    """
    filtered = []
    for cid in candidate_ag_ids:
        seq = seq_map.get(cid, '')
        if not seq or len(seq) < MIN_ANTIGEN_LENGTH:
            continue

        is_ab_like = False

        # Check against VH sequence
        if vh_seq and len(vh_seq) >= 50:
            result = smith_waterman_local_with_alignment(vh_seq, seq)
            if result:
                ident, alen = result[0], result[1]
                if ident >= 50 and alen >= 60:
                    is_ab_like = True

        # Check against VL sequence
        if not is_ab_like and vl_seq and len(vl_seq) >= 50:
            result = smith_waterman_local_with_alignment(vl_seq, seq)
            if result:
                ident, alen = result[0], result[1]
                if ident >= 50 and alen >= 60:
                    is_ab_like = True

        if not is_ab_like:
            filtered.append(cid)

    return filtered


def deduplicate_antigen_sequences(ag_chain_ids, seq_map):
    """Collapse repeated references to a chain, never separate physical copies."""
    return list(dict.fromkeys(ag_chain_ids))


# ─── Fingerprint & AbEntry Building ────────────────────────────────

def normalize_seq_for_key(sequence):
    """Normalize a V-region sequence for use as a deduplication key."""
    return sequence.replace('-', '').replace('.', '').upper()


def build_fingerprint(vh_entry, vl_entry, architecture='fab'):
    """Build within-PDB fingerprint for deduplication.

        Six-field tuple: (architecture, '', vh_seq, '', '', vl_seq).
    """
    vh_seq = get_v_region_sequence(vh_entry, 'vh') if vh_entry else ''
    vl_seq = get_v_region_sequence(vl_entry, 'vl') if vl_entry else ''
    return (architecture, '', vh_seq, '', '', vl_seq)


# ─── Main Classification Logic ─────────────────────────────────────

def classify_pdb_antibodies(ab_entries_for_pdb, all_chains_for_pdb,
                             structural_seqs, coord_cache):
    """Classify antibody architecture for one PDB and create AbEntries.

    No SAbDab dependency. Uses Smith-Waterman alignment + proximity + SAAINT rules.

    Args:
        ab_entries_for_pdb: List of Stage 1 chain entries (RIOT says is_antibody=True).
        all_chains_for_pdb: ALL chains in the PDB (for antigen identification).
        structural_seqs: Dict mapping chain_id -> structural AA sequence (from CIF).
        coord_cache: Coordinate cache from build_chain_coord_cache().

    Returns:
        (ab_entries, exclusions, warnings) where:
          ab_entries: List of AbEntry dicts.
          exclusions: List of {fasta_seq, reason} for excluded entries.
          warnings: List of warning strings.
    """
    pdb_code = ab_entries_for_pdb[0]['pdb_code']
    ab_entries = []
    exclusions = []
    warnings = []

    # ── Classify each chain ────────────────────────────────────────
    for entry in ab_entries_for_pdb:
        entry['chain_classification'] = classify_chain(entry)

    vh_chains = [e for e in ab_entries_for_pdb if e.get('chain_classification') == 'vh']
    vl_chains = [e for e in ab_entries_for_pdb if e.get('chain_classification') == 'vl']
    scfv_chains = [e for e in ab_entries_for_pdb if e.get('chain_classification') == 'scfv']

    # ── Group unique FASTA V-region sequences ──────────────────────
    vh_fasta_groups = defaultdict(list)
    for entry in vh_chains:
        seq = normalize_seq_for_key(get_v_region_sequence(entry, 'vh'))
        vh_fasta_groups[seq].append(entry)

    vl_fasta_groups = defaultdict(list)
    for entry in vl_chains:
        seq = normalize_seq_for_key(get_v_region_sequence(entry, 'vl'))
        vl_fasta_groups[seq].append(entry)

    # ── Match FASTA groups to physical chains via Smith-Waterman alignment ─────
    vh_matches = match_fasta_to_physical_chains(
        vh_fasta_groups, structural_seqs, coord_cache,
        {e['chain_id']: e for e in ab_entries_for_pdb},
        group_type='vh'
    )
    vl_matches = match_fasta_to_physical_chains(
        vl_fasta_groups, structural_seqs, coord_cache,
        {e['chain_id']: e for e in ab_entries_for_pdb},
        group_type='vl'
    )
    scfv_fasta_groups = defaultdict(list)
    for entry in scfv_chains:
        scfv_fasta_groups[normalize_seq_for_key(entry.get('fasta_sequence', entry.get('sequence', '')))].append(entry)
    scfv_matches = []
    if scfv_fasta_groups:
        scfv_matches = match_fasta_to_physical_chains(
            scfv_fasta_groups, structural_seqs, coord_cache,
            {e['chain_id']: e for e in ab_entries_for_pdb}, group_type='scfv'
        )

    # RIOT-negative RCSB FASTA records must also be mapped to physical chains.
    # RCSB label-asym IDs can differ from the structure auth-asym IDs (for
    # example A/B/C versus D/H/L), so their cached chain IDs are not suitable
    # for structural antigen detection.
    non_ab_stage1_entries = [
        entry for entry in all_chains_for_pdb
        if not entry.get('riot_result', {}).get('is_antibody')
    ]
    if any('rcsb_chain_ids' in entry for entry in non_ab_stage1_entries):
        antigen_fasta_groups = defaultdict(list)
        for entry in non_ab_stage1_entries:
            antigen_fasta_groups[normalize_seq_for_key(entry.get('fasta_sequence', entry.get('sequence', '')))].append(entry)
        antigen_matches = match_fasta_to_physical_chains(
            antigen_fasta_groups, structural_seqs, coord_cache, {}, group_type='antigen'
        )
        non_ab_entries = []
        for antigen_match in antigen_matches:
            for physical_match in antigen_match['chain_matches']:
                non_ab_entries.append({
                    **antigen_match['entries'][0],
                    'chain_id': physical_match['chain_id'],
                    'rcsb_chain_ids': [physical_match['chain_id']],
                })
    else:
        non_ab_entries = non_ab_stage1_entries

    # A RCSB FASTA record can be annotated as non-antibody even when its
    # physical chain is a second antibody copy. Never allow any chain matched
    # to a RIOT-positive antibody sequence to be reclassified as antigen.
    all_antibody_physical_ids = {
        match['chain_id']
        for grouped_matches in (vh_matches, vl_matches, scfv_matches)
        for group in grouped_matches
        for match in group['chain_matches']
    }

    # The structure can contain a physically modeled antigen fragment that has
    # no acceptable full-FASTA match (for example, a truncated construct).
    # Treat every such *unmatched, RIOT-negative physical chain* as a structural
    # antigen candidate. It still has to pass the same contact and SAAINT rules;
    # this never relies on the unreliable deposited chain label.
    mapped_non_antibody_ids = {
        chain_id
        for entry in non_ab_entries
        for chain_id in physical_chain_ids(entry)
    }
    for chain_id in structural_seqs:
        if (chain_id not in all_antibody_physical_ids and
                chain_id not in mapped_non_antibody_ids):
            non_ab_entries.append({
                'chain_id': chain_id,
                'rcsb_chain_ids': [chain_id],
                'sequence': structural_seqs[chain_id],
                'physical_chain_source': 'unmatched_structure',
            })

    def validated_antigens_for(ab_chain_ids, vh_entry, vl_entry):
        """Return SAAINT-validated antigens for one physical antibody unit."""
        validated = find_antigen_chains(
            ab_chain_ids, non_ab_entries, coord_cache, vh_entry, vl_entry,
            excluded_chain_ids=all_antibody_physical_ids | set(ab_chain_ids),
        )
        return deduplicate_antigen_sequences(validated, structural_seqs)

    # ── Check for corruption (all chains missing) ──────────────────
    for vh_match in vh_matches:
        good_chains = [m for m in vh_match['chain_matches'] if not m['is_corrupted']]
        if not good_chains and vh_match['chain_matches']:
            # All matched chains are corrupted — but still proceed with best available
            warnings.append(
                f"[{pdb_code}] VH group {vh_match['fasta_seq'][:20]}...: "
                f"all {len(vh_match['chain_matches'])} matching chain(s) are corrupted "
                f"(>{MAX_CDR_MISSING_AA} CDR residues missing). Using best available."
            )
        elif not vh_match['chain_matches']:
            # No physical chains matched at all — exclude this FASTA group
            exclusions.append({
                'pdb_code': pdb_code,
                'fasta_seq': vh_match['fasta_seq'][:30],
                'group_type': 'vh',
                'reason': 'no_matching_physical_chain',
                'detail': f'No structural chain matched VH sequence via Smith-Waterman alignment',
            })

    for vl_match in vl_matches:
        good_chains = [m for m in vl_match['chain_matches'] if not m['is_corrupted']]
        if not good_chains and vl_match['chain_matches']:
            warnings.append(
                f"[{pdb_code}] VL group {vl_match['fasta_seq'][:20]}...: "
                f"all {len(vl_match['chain_matches'])} matching chain(s) are corrupted."
            )
        elif not vl_match['chain_matches']:
            exclusions.append({
                'pdb_code': pdb_code,
                'fasta_seq': vl_match['fasta_seq'][:30],
                'group_type': 'vl',
                'reason': 'no_matching_physical_chain',
                'detail': f'No structural chain matched VL sequence via Smith-Waterman alignment',
            })

    # ── Build candidate Ab pairs ───────────────────────────────────
    candidate_pairs = []  # List of (vh_entry, vl_entry_or_None, ab_type, pairing_source)

    # Track which physical chains are assigned to avoid double-use
    used_chain_ids = set()

    def select_representative(chain_matches):
        """Select the highest-scoring non-corrupted chain."""
        good = [m for m in chain_matches if not m['is_corrupted']]
        if not good:
            return None, chain_matches[0] if chain_matches else None
        return good[0], None

    def get_priority_ordered_chains(chain_matches, stage1_entry):
        """Order chain matches by v_group_priority_order from Stage 1.

        When Stage 1 merges near-duplicate V-region sequences into groups,
        it writes 'v_group_priority_order' — a prioritized list of physical
        chain IDs (longest seq first, lexicographic tie-break). This function
        reorders chain_matches to follow that priority so fallback iteration
        tries the highest-quality chain first.

        Returns ordered list of chain match dicts.
        """
        priority_order = stage1_entry.get('v_group_priority_order', [])
        if not priority_order:
            # No merged group info — use NW score ordering (default)
            return chain_matches

        # Build rank lookup: lower = higher priority
        rank = {cid: i for i, cid in enumerate(priority_order)}

        def priority_key(match):
            cid = match['chain_id']
            pri = rank.get(cid, len(priority_order))  # Unknown chains go last
            corrupted = 1 if match.get('is_corrupted') else 0
            return (corrupted, pri)

        return sorted(chain_matches, key=priority_key)

    def try_vh_with_vl(vh_chain_id, vh_stage1_entry, vl_matches, used_ids, coord_cache):
        """Try to pair a VH chain with a VL partner by proximity.

        Returns (vl_cid, contact_count, vl_stage1_entry) or (None, 0, None).
        """
        vl_candidate_ids = []
        for vl_match in vl_matches:
            for vm in vl_match['chain_matches']:
                if vm['chain_id'] not in used_ids and not vm['is_corrupted']:
                    vl_candidate_ids.append(vm['chain_id'])

        vl_partner = find_vl_partner_by_proximity(
            vh_chain_id, vl_candidate_ids, coord_cache
        )

        if vl_partner:
            vl_cid, contact_count = vl_partner
            # Find the Stage 1 VL entry matching this chain's FASTA group
            vl_stage1_entry = None
            for vl_match in vl_matches:
                for vm in vl_match['chain_matches']:
                    if vm['chain_id'] == vl_cid:
                        vl_stage1_entry = vl_match['entries'][0]
                        break
                if vl_stage1_entry:
                    break
            return vl_cid, contact_count, vl_stage1_entry
        return None, 0, None

    # ── FAB pairing: iterate VH groups, find VL partner by proximity ─
    # With priority-based fallback: when the primary VH rep fails proximity check,
    # iterate through all chains in v_group_priority_order until one succeeds.
    unpaired_vh_groups = []
    if vh_chains and vl_chains:
        for vh_match in vh_matches:
            if not vh_match['chain_matches']:
                continue  # No physical match — already flagged as exclusion

            vh_stage1_entry = vh_match['entries'][0]

            # Order chain matches by Stage 1 priority (longest seq first)
            ordered_matches = get_priority_ordered_chains(
                vh_match['chain_matches'], vh_stage1_entry
            )

            # Try each VH chain in priority order until one finds a VL partner
            paired = False
            for vh_rep in ordered_matches:
                vh_chain_id = vh_rep['chain_id']
                if vh_chain_id in used_chain_ids or vh_rep['is_corrupted']:
                    continue  # Already assigned to another pair

                vl_cid, contact_count, vl_stage1_entry = try_vh_with_vl(
                    vh_chain_id, vh_stage1_entry, vl_matches,
                    used_chain_ids, coord_cache
                )

                if vl_cid:
                    # Successfully paired — mark chains as used
                    used_chain_ids.add(vh_chain_id)
                    used_chain_ids.add(vl_cid)
                    vh_corrupted = vh_rep['is_corrupted']
                    vh_seq = get_v_region_sequence(vh_stage1_entry, 'vh')
                    paired = True
                    break

            if not paired:
                # A geometrically valid pair made only from corrupted chains is
                # an exclusion, not a VH-only fallback.  Do not consume chains:
                # another group may still use an intact physical copy.
                had_corrupted_pair = any(
                    count_ca_contacts(coord_cache, vm['chain_id'], lm['chain_id']) >= MIN_CA_CONTACTS_VH_VL
                    for vm in ordered_matches for vl_match in vl_matches
                    for lm in vl_match['chain_matches']
                    if vm['is_corrupted'] or lm['is_corrupted']
                )
                if had_corrupted_pair:
                    exclusions.append({
                        'pdb_code': pdb_code,
                        'fasta_seq': vh_match['fasta_seq'][:30],
                        'group_type': 'fab',
                        'reason': 'cdr_corruption_no_valid_vh_vl_pair',
                        'detail': 'Every proximity-valid VH-VL physical pair includes a chain with more than 3 missing CDR residues.',
                    })
                    continue
                # No VH chain in this group could find a VL partner
                first_chain = ordered_matches[0]['chain_id'] if ordered_matches else '?'
                warnings.append(
                    f"[{pdb_code}] VH group (tried {len(ordered_matches)} chains, "
                    f"first={first_chain}): no VL partner found "
                    f"by Cα proximity (threshold={MIN_CA_CONTACTS_VH_VL} contacts at 8Å)"
                )
                unpaired_vh_groups.append((vh_match, ordered_matches))
                continue

            ab_chain_ids_for_ag = [vh_chain_id, vl_cid]
            validated_ag = validated_antigens_for(
                ab_chain_ids_for_ag, vh_stage1_entry, vl_stage1_entry
            )

            pairing_source = 'nw_alignment_proximity'
            if vh_corrupted:
                pairing_source += '_corrupted_chain'

            candidate_pairs.append({
                'vh_entry': vh_stage1_entry,
                'vl_entry': vl_stage1_entry,
                'vh_physical_id': vh_chain_id,
                'vl_physical_id': vl_cid,
                'ab_type': 'fab',
                'pairing_source': pairing_source,
                'vh_vl_ca_contacts': contact_count,
                'antigen_chains': validated_ag,
                'vh_corrupted': vh_rep['is_corrupted'] if vh_rep else False,
                'vl_corrupted': False,
            })

    # ── scFv entries (self-contained VH+VL) ────────────────────────
    for scfv_match in scfv_matches:
        sc = scfv_match['entries'][0]
        sc_rep, corrupted_sc = select_representative(scfv_match['chain_matches'])
        if sc_rep is None:
            exclusions.append({
                'pdb_code': pdb_code,
                'fasta_seq': scfv_match['fasta_seq'][:30],
                'group_type': 'scfv',
                'reason': 'file_corruption' if corrupted_sc else 'no_matching_physical_chain',
                'detail': ('All matching scFv physical chains have more than 3 missing CDR residues.'
                           if corrupted_sc else 'No structural chain matched scFv RCSB FASTA with <=2 substitutions.'),
                'corrupted_chain_details': [
                    {'chain_id': match['chain_id'], 'missing_cdr_aa': match['missing_cdr_aa']}
                    for match in scfv_match['chain_matches'] if match['is_corrupted']
                ],
            })
            continue
        candidate_pairs.append({
            'vh_entry': sc,
            'vl_entry': sc,
            'vh_physical_id': sc_rep['chain_id'],
            'vl_physical_id': sc_rep['chain_id'],
            'ab_type': 'scfv',
            'pairing_source': 'scfv_fused',
            'antigen_chains': validated_antigens_for(
                [sc_rep['chain_id']], sc, sc
            ),
            'vh_corrupted': sc_rep['is_corrupted'],
            'vl_corrupted': sc_rep['is_corrupted'],
        })

    # ── VH-only entries from mixed PDBs with an unpaired VH group ──
    # A PDB may contain a valid FAB plus another VH group with no remaining
    # structural VL partner. Retain that distinct group as VH-only.
    for vh_match, ordered_matches in unpaired_vh_groups:
        available_matches = [
            match for match in ordered_matches
            if match['chain_id'] not in used_chain_ids
        ]
        if not available_matches:
            warnings.append(
                f"[{pdb_code}] VH group could not be emitted as vh_only: "
                "all matching physical chains are already assigned"
            )
            continue

        vh_rep = available_matches[0]
        used_chain_ids.add(vh_rep['chain_id'])
        candidate_pairs.append({
            'vh_entry': vh_match['entries'][0],
            'vl_entry': None,
            'vh_physical_id': vh_rep['chain_id'],
            'vl_physical_id': None,
            'ab_type': 'vh_only',
            'pairing_source': 'vh_only_no_contacting_vl',
            'antigen_chains': validated_antigens_for(
                [vh_rep['chain_id']], vh_match['entries'][0], None
            ),
            'vh_corrupted': vh_rep['is_corrupted'],
            'vl_corrupted': False,
            # Do not offer a chain already assigned to a FAB as a later fallback.
            'vh_fallback_chain_ids': [match['chain_id'] for match in available_matches],
        })

    # ── VH-only entries (no VL in PDB) ─────────────────────────────
    if vh_chains and not vl_chains:
        for vh_match in vh_matches:
            if not vh_match['chain_matches']:
                continue
            vh_rep, _ = select_representative(vh_match['chain_matches'])
            if vh_rep is None:
                continue
            candidate_pairs.append({
                'vh_entry': vh_match['entries'][0],
                'vl_entry': None,
                'vh_physical_id': vh_rep['chain_id'],
                'vl_physical_id': None,
                'ab_type': 'vh_only',
                'pairing_source': 'vh_only_no_vl_in_pdb',
                'antigen_chains': validated_antigens_for(
                    [vh_rep['chain_id']], vh_match['entries'][0], None
                ),
                'vh_corrupted': vh_rep['is_corrupted'],
                'vl_corrupted': False,
            })

    # ── VL-only entries (no VH in PDB) ─────────────────────────────
    if vl_chains and not vh_chains:
        for vl_match in vl_matches:
            if not vl_match['chain_matches']:
                continue
            vl_rep, _ = select_representative(vl_match['chain_matches'])
            if vl_rep is None:
                continue
            candidate_pairs.append({
                'vh_entry': None,
                'vl_entry': vl_match['entries'][0],
                'vh_physical_id': None,
                'vl_physical_id': vl_rep['chain_id'],
                'ab_type': 'vl_only',
                'pairing_source': 'vl_only_no_vh_in_pdb',
                'antigen_chains': validated_antigens_for(
                    [vl_rep['chain_id']], None, vl_match['entries'][0]
                ),
                'vh_corrupted': False,
                'vl_corrupted': vl_rep['is_corrupted'],
            })

    # ── Fingerprint dedup: merge identical VH-VL pairs ─────────────
    fingerprint_map = defaultdict(list)

    for cp in candidate_pairs:
        ab_type = cp['ab_type']
        fp = build_fingerprint(cp['vh_entry'], cp['vl_entry'], ab_type)
        fingerprint_map[fp].append(cp)

    # ── Build AbEntries ────────────────────────────────────────────
    sorted_fps = sorted(fingerprint_map.keys())

    for entry_idx, fp in enumerate(sorted_fps):
        copies = fingerprint_map[fp]
        first = copies[0]

        ab_id = f"{pdb_code}_Ab{entry_idx + 1:03d}"
        vh_entry = first['vh_entry']
        vl_entry = first['vl_entry']
        ab_type = first['ab_type']

        vh_v_allele, vh_j_allele = get_domain_alleles(vh_entry, ('VH', 'VHH')) if vh_entry else ('', '')
        vl_v_allele, vl_j_allele = get_domain_alleles(vl_entry, ('VL',)) if vl_entry else ('', '')

        # Collect all physical chain pair candidates across copies
        # NOTE: Keys must be 'h_chain' / 'l_chain' for Stage 5 fallback compatibility
        chain_pair_candidates = []
        physical_chain_candidates = []
        all_ag_chains = set()

        for cp in copies:
            chain_pair_candidates.append({
                'h_chain': cp.get('vh_physical_id'),
                'l_chain': cp.get('vl_physical_id'),
            })
            # Preserve the antigen assignment for this exact physical
            # VH/VL (or single-chain) candidate.  The aggregate list below
            # remains for compatibility, but it is not safe for materializing
            # one copy because it can include antigen contacts from another
            # crystallographic copy.
            physical_chain_candidates.append({
                'h_chain': cp.get('vh_physical_id'),
                'l_chain': cp.get('vl_physical_id'),
                'antigen_chains': sorted(set(cp.get('antigen_chains', []))),
            })
            # Also include fallback chains from merged near-duplicate groups (Stage 1)
            vh_priority = (cp.get('vh_entry') or {}).get('v_group_priority_order', [])
            vl_priority = (cp.get('vl_entry') or {}).get('v_group_priority_order', [])
            allowed_vh_fallback_ids = cp.get('vh_fallback_chain_ids')
            for alt_vh in vh_priority:
                if (alt_vh != cp.get('vh_physical_id') and
                        (allowed_vh_fallback_ids is None or
                         alt_vh in allowed_vh_fallback_ids)):
                    chain_pair_candidates.append({
                        'h_chain': alt_vh,
                        'l_chain': cp.get('vl_physical_id'),
                    })
            for alt_vl in vl_priority:
                if alt_vl != cp.get('vl_physical_id'):
                    chain_pair_candidates.append({
                        'h_chain': cp.get('vh_physical_id'),
                        'l_chain': alt_vl,
                    })
            for ag_cid in cp.get('antigen_chains', []):
                all_ag_chains.add(ag_cid)

        # Corrupted representatives are never valid entries.  Keep a detailed
        # exclusion rather than emitting a quarantined AbEntry.
        has_corruption = bool(copies) and all(
            cp.get('vh_corrupted', False) or cp.get('vl_corrupted', False)
            for cp in copies
        )

        ab_entry = {
            'ab_entry_id': ab_id,
            'pdb_code': pdb_code,
            'antibody_type': ab_type,
            'vh_v_allele': vh_v_allele,
            'vh_j_allele': vh_j_allele,
            'vl_v_allele': vl_v_allele,
            'vl_j_allele': vl_j_allele,
            'vh_v_region_sequence': fp[2],
            'vl_v_region_sequence': fp[5],
            # Retain the actual fused chain for Stage 3's scFv-specific NW
            # deduplication. Non-scFv entries deliberately leave this empty.
            'scfv_fused_sequence': vh_entry.get('sequence', '') if ab_type == 'scfv' else '',
            'vh_imgt_numbering': get_imgt_numbering(vh_entry, 'vh') if vh_entry else [],
            'vl_imgt_numbering': get_imgt_numbering(vl_entry, 'vl') if vl_entry else [],
            'chain_pair_candidates': chain_pair_candidates,
            'physical_chain_candidates': physical_chain_candidates,
            'candidate_antigen_chains': sorted(all_ag_chains),
            'pairing_source': first['pairing_source'],
            'needs_manual_review': False,
        }

        # If corrupted → mark for exclusion at Stage 2 level
        if has_corruption:
            exclusions.append({
                'pdb_code': pdb_code,
                'ab_entry_id': ab_id,
                'reason': 'file_corruption',
                'detail': f'All selected physical chains for this FASTA sequence have >{MAX_CDR_MISSING_AA} missing CDR residues',
            })
            continue

        # Every emitted structure must have functional context: reject any
        # Fab, VH-only, VL-only, VHH, or scFv identity with no validated Ag.
        if len(all_ag_chains) == 0:
            exclusion_reason = ('fab_no_antigen_contact' if ab_type == 'fab'
                                else 'no_antigen_contact')
            exclusions.append({
                'pdb_code': pdb_code,
                'ab_entry_id': ab_id,
                'reason': exclusion_reason,
                'detail': f'{ab_type} entry has no antigen chain in physical contact that passes the SAAINT interface rules.',
            })
            warnings.append(
                f"[{pdb_code}] {ab_type} {ab_id} excluded: no SAAINT-validated antigen"
            )
            continue  # Do NOT append this entry

        ab_entries.append(ab_entry)

    # ── Validate count against Stage 1 expectation ─────────────────
    if ab_entries_for_pdb:
        expected = ab_entries_for_pdb[0].get('pdb_expected_ab_entries')
        actual = len(ab_entries)
        if expected is not None and actual != expected:
            warnings.append(
                f"[{pdb_code}] Created {actual} AbEntries but Stage 1 expected {expected}"
            )

    return ab_entries, exclusions, warnings


# ─── Entry Point ────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description='Stage 2: Classify + Pair (v9 — SAbDab-free)')
    parser.add_argument('--input', '-i', required=True,
                        help='Path to stage1_antibody_entries.json')
    parser.add_argument('--structure-dirs', required=True, nargs='+',
                        help='Directories containing structure files (CIF/PDB)')
    parser.add_argument('--output', '-o', required=True,
                        help='Output directory')
    args = parser.parse_args()

    os.makedirs(args.output, exist_ok=True)

    print("=" * 70)
    print("Stage 2: Classify Antibody Architecture + Pair VH/VL (v9 — SAbDab-free)")
    print("=" * 70)

    # ── Load Stage 1 output ────────────────────────────────────────
    all_entries = json.load(open(args.input))

    # Filter out non-primary chains that were merged into near-duplicate groups
    suppressed_count = sum(1 for e in all_entries if e.get("v_suppressed_by_merge"))
    all_entries = [e for e in all_entries if not e.get("v_suppressed_by_merge")]
    if suppressed_count > 0:
        print(f"Filtered out {suppressed_count} non-primary merged chains (near-duplicate groups)")

    print(f"\nLoaded {len(all_entries)} chain entries from Stage 1")

    # Group by PDB
    pdb_to_all_chains = defaultdict(list)
    for entry in all_entries:
        pdb_to_all_chains[entry['pdb_code']].append(entry)

    print(f"PDBs to process: {len(pdb_to_all_chains)}")

    # ── Build structure file lookup ────────────────────────────────
    struct_lookup = {}
    for struct_dir in args.structure_dirs:
        for root, dirs, files in os.walk(struct_dir):
            for f in files:
                if f.endswith(('.cif', '.mmcif', '.pdb')):
                    full_path = os.path.join(root, f)
                    pdb_code = f.rsplit('.', 1)[0].upper()
                    # Prefer CIF over PDB
                    if f.endswith(('.cif', '.mmcif')) or pdb_code not in struct_lookup:
                        struct_lookup[pdb_code] = full_path

    print(f"Structure files found: {len(struct_lookup)}")

    # ── Process each PDB ───────────────────────────────────────────
    all_ab_entries = []
    all_exclusions = []
    all_warnings = []
    type_counts = defaultdict(int)
    fingerprint_dedup_count = 0
    struct_cache = {}  # Cache parsed structures per PDB

    for pdb_code in sorted(pdb_to_all_chains.keys()):
        chains_for_pdb = pdb_to_all_chains[pdb_code]
        ab_chains = [c for c in chains_for_pdb if c.get('riot_result', {}).get('is_antibody')]

        if not ab_chains:
            continue

        # Parse structure file once per PDB
        struct_path = struct_lookup.get(pdb_code)
        structural_seqs = {}
        coord_cache = {}

        if struct_path and pdb_code not in struct_cache:
            model, chain_seqs = parse_structure(struct_path)
            if model:
                struct_cache[pdb_code] = (model, chain_seqs)
                structural_seqs = chain_seqs
                coord_cache = build_chain_coord_cache(model)
            else:
                all_warnings.append(f"[{pdb_code}] Failed to parse structure file: {struct_path}")

        if not structural_seqs:
            raise ValueError(f'Missing or unreadable input structure: {pdb_code}')

        # Classify and pair
        ab_entries, exclusions, warnings = classify_pdb_antibodies(
            ab_chains, chains_for_pdb, structural_seqs, coord_cache
        )

        # Count fingerprint dedup
        for entry in ab_entries:
            n_candidates = len(entry.get('chain_pair_candidates', []))
            if n_candidates > 1:
                fingerprint_dedup_count += (n_candidates - 1)

        for entry in ab_entries:
            type_counts[entry['antibody_type']] += 1

        for entry in ab_entries:
            entry['selected_structure_path'] = os.path.abspath(struct_path)
        all_ab_entries.extend(ab_entries)
        all_exclusions.extend(exclusions)
        all_warnings.extend(warnings)

    # ── Write outputs ──────────────────────────────────────────────
    output_path = os.path.join(args.output, 'stage2_ab_entries.json')
    write_json(all_ab_entries, output_path)
    print(f"\nWrote {len(all_ab_entries)} AbEntries -> {output_path}")

    if all_exclusions:
        excl_path = os.path.join(args.output, 'stage2_exclusions.json')
        write_json(all_exclusions, excl_path)
        print(f"Exclusions (file corruption / no match): {len(all_exclusions)}")

    if all_warnings:
        warn_path = os.path.join(args.output, 'stage2_warnings.json')
        write_json(all_warnings, warn_path)
        print(f"Warnings: {len(all_warnings)}")

    # Stats
    stats = {
        'total_ab_entries': len(all_ab_entries),
        'by_type': dict(type_counts),
        'fingerprint_dedup_count': fingerprint_dedup_count,
        'exclusion_count': len(all_exclusions),
        'warning_count': len(all_warnings),
        'pdbs_processed': len(pdb_to_all_chains),
    }
    stats_path = os.path.join(args.output, 'stage2_stats.json')
    write_json(stats, stats_path)

    print(f"\n{'=' * 70}")
    print("Stage 2 Complete!")
    for k, v in type_counts.items():
        print(f"  {k}: {v}")
    if fingerprint_dedup_count:
        print(f"  Physical copies deduplicated by fingerprint: {fingerprint_dedup_count}")
    print(f"  Exclusions: {len(all_exclusions)}")
    print(f"  Warnings: {len(all_warnings)}")


if __name__ == "__main__":
    main()
