#!/usr/bin/env python3
"""Stage 4: Structure Cleanup — One cleaned PDB per Stage 3 AbEntry.

Reads Stage 3 representatives, which retain Stage 2 physical antibody-chain
candidates and SAAINT-validated antigen candidates.
For each verified entry, writes a cleaned PDB containing exactly one antibody
(VH+VL for Fab, single chain for VHH/scFv) plus only contacting antigen chains.

Key design:
  - Consumes the Stage 2 assignments retained by Stage 3, not legacy Stage 5 output
  - Trims VH/VL to their Stage 2 V-region sequences when an exact overlap exists
  - Preserves antigen chains in full (never trimmed)
  - Generates complete residue mapping: IMGT -> canonical -> original -> cleaned
  - Separates accepted structures from manual-review cases

Output:
  accepted/cleaned_pdbs/          — One .pdb per verified entry
  accepted/cleaned_fastas/        — Multi-FASTA per verified entry
  stage4_cleaned_entries.json     — Updated entries with cleaned file paths
  stage4_residue_maps.json        — Residue mapping where available
  stage4_stats.json               — Summary statistics
"""

import argparse
import json
import os
import sys
import time
from collections import defaultdict, Counter

from pdb_utils import (
    parse_structure,
    build_chain_coord_cache,
    write_json,
    AA3_TO_1,
)
from seq_compare import smith_waterman_local_with_alignment


# ─── Variable Region Boundary Detection ─────────────────────────────

def find_v_region_boundaries(struct_seq, riot_result, chain_type='vh'):
    """Find V-region start/end indices in the structural chain sequence.

    Uses RIOT results to locate the mature V domain within the full structural chain.
    Falls back to heuristic conserved-residue detection if RIOT data unavailable.

    Returns (start_idx, end_idx) or None.
    """
    riot_seq = ''
    if chain_type == 'vh':
        riot_seq = riot_result.get('vh_riot_v_sequence', '') or riot_result.get('vh_germline_sequence', '')
    else:
        riot_seq = riot_result.get('vl_riot_v_sequence', '') or riot_result.get('vl_germline_sequence', '')

    # Method 1: Map RIOT V-sequence into structural sequence
    if riot_seq and len(riot_seq) >= 50:
        marker = riot_seq[:12]
        idx = struct_seq.find(marker)
        if idx < 0:
            marker = riot_seq[:6]
            idx = struct_seq.find(marker)
        if idx >= 0:
            start = idx
            end = min(idx + len(riot_seq), len(struct_seq))
            v_len = end - start
            if 80 <= v_len <= 150:
                return (start, end)

    # Method 2: Heuristic — find Cys~23 marker
    L = len(struct_seq)
    if chain_type == 'vh':
        for cys_i in range(5, min(45, L - 35)):
            if struct_seq[cys_i] != 'C':
                continue
            # Look for Trp at Cys+27..35 (IMGT ~50)
            has_trp = any(cys_i + w < L and struct_seq[cys_i + w] == 'W'
                         for w in range(27, 39))
            if has_trp:
                fr1_start = max(0, cys_i - 22)
                # Find Cys~106 for FR4 end
                fr4_end = L
                for cys2 in range(cys_i + 70, min(cys_i + 100, L)):
                    if struct_seq[cys2] == 'C':
                        fr4_end = min(cys2 + 22, L)
                        break
                v_len = fr4_end - fr1_start
                if 90 <= v_len <= 150:
                    return (fr1_start, fr4_end)
    else:  # VL
        for cys_i in range(5, min(45, L - 70)):
            if struct_seq[cys_i] != 'C':
                continue
            has_marker = any(cys_i + f < L and struct_seq[cys_i + f] in ('F', 'C')
                            for f in range(68, 91))
            if has_marker:
                fr1_start = max(0, cys_i - 22)
                fr4_end = L
                for marker_pos in range(cys_i + 68, min(cys_i + 95, L)):
                    if struct_seq[marker_pos] in ('F', 'C'):
                        fr4_end = min(marker_pos + 22, L)
                        break
                v_len = fr4_end - fr1_start
                if 80 <= v_len <= 130:
                    return (fr1_start, fr4_end)

    return None


# ─── PDB Writing Utilities ──────────────────────────────────────────

def write_cleaned_pdb(model, struct_path, output_path, vh_chain_id, vl_chain_id,
                      antigen_chain_ids, vh_boundaries, vl_boundaries):
    """Write a cleaned PDB file from a Bio.PDB model.

    For .pdb files: line-by-line filtering (preserves formatting).
    For .cif files: atom iteration with PDBIO writer.
    VH/VL trimmed to variable region; antigen chains kept in full.
    Hydrogen atoms excluded.

    Returns (atom_count, chain_id_map) where chain_id_map maps original -> output chain IDs.
    """
    from Bio.PDB import Structure, Model, Chain, Residue, Atom, PDBIO

    # Build per-chain residue index lists
    chain_res_indices = {}  # chain_id -> [(resseq, icode), ...]
    # Build set of chains to include in cleaned PDB
    target_chains = set()
    if vh_chain_id:
        target_chains.add(vh_chain_id)
    if vl_chain_id and vl_chain_id != vh_chain_id:
        target_chains.add(vl_chain_id)
    target_chains.update(antigen_chain_ids)

    for chain in model:
        cid = chain.id
        if cid not in target_chains:
            continue
        res_list = []
        for res in chain:
            if res.id[0] not in (' ', ''):
                continue
            aa1 = AA3_TO_1.get(res.get_resname())
            if aa1:
                icode = res.id[2] if len(res.id) > 2 else ' '
                res_list.append((res.id[1], icode))
        chain_res_indices[cid] = res_list

    # Determine which residue indices to keep per chain
    chain_keep_sets = {}
    for cid in target_chains:
        rlist = chain_res_indices.get(cid, [])
        if not rlist:
            continue
        boundaries = None
        if cid == vh_chain_id and vh_boundaries:
            boundaries = vh_boundaries
        elif vl_chain_id and cid == vl_chain_id and vl_boundaries:
            boundaries = vl_boundaries

        if boundaries:
            s, e = boundaries
            chain_keep_sets[cid] = set(range(s, min(e, len(rlist))))
        else:
            chain_keep_sets[cid] = set(range(len(rlist)))

    # Build residue key -> index mapping
    res_key_to_idx = {}
    for cid, rlist in chain_res_indices.items():
        res_key_to_idx[cid] = {r: i for i, r in enumerate(rlist)}

    ext = os.path.splitext(struct_path)[1].lower()
    is_cif = ext in ('.cif', '.mmcif')

    chain_id_map = {}
    try:
        if is_cif:
            # CIF files: use PDBIO to handle multi-char chain IDs
            chain_id_map = (_write_via_pdbio(model, output_path, target_chains,
                           chain_keep_sets, res_key_to_idx) or {})
        else:
            _write_pdb_line_by_line(struct_path, output_path, target_chains,
                                   chain_keep_sets, res_key_to_idx)
    except Exception as e:
        print(f"    ERROR writing {output_path}: {e}")
        return 0, {}

    # Count atoms written
    atom_count = 0
    try:
        with open(output_path) as f:
            for line in f:
                if line.startswith('ATOM'):
                    atom_count += 1
    except Exception:
        pass
    return atom_count, chain_id_map


def _write_via_pdbio(model, output_path, target_chains, chain_keep_sets, res_key_to_idx):
    """Write cleaned PDB via Bio.PDB PDBIO (for CIF source files).

    Returns chain_id_map: dict mapping original -> output chain IDs.
    """
    from Bio.PDB import Structure, Model, Chain, Residue, Atom, PDBIO

    # Map original chain IDs to single-char output IDs
    chain_id_map = {}
    used_chars = set()
    ordered = sorted(target_chains)
    for cid in ordered:
        if len(cid) == 1 and cid not in used_chars:
            chain_id_map[cid] = cid
            used_chars.add(cid)
        else:
            c = ord('A')
            while chr(c) in used_chars:
                c += 1
            chain_id_map[cid] = chr(c)
            used_chars.add(chr(c))

    new_struct = Structure.Structure('cleaned')
    new_model = Model.Model(0)

    for chain in model:
        cid = chain.id
        if cid not in target_chains:
            continue
        out_cid = chain_id_map.get(cid, 'A')
        new_chain = Chain.Chain(out_cid)

        seen_res_ids = set()
        for res in chain:
            if res.id[0] not in (' ', ''):
                continue
            icode = res.id[2] if len(res.id) > 2 else ' '
            res_key = (res.id[1], icode)
            idx = res_key_to_idx.get(cid, {}).get(res_key)
            if idx is None or idx not in chain_keep_sets.get(cid, set()):
                continue

            # Skip hydrogen-only residues
            has_heavy = any(a.element != 'H' and not a.name.startswith('H') for a in res)
            if not has_heavy:
                continue

            res_id_tuple = (' ', int(res.id[1]) if isinstance(res.id[1], int) else 1, icode)
            if res_id_tuple in seen_res_ids:
                continue

            new_res = Residue.Residue(res_id_tuple, res.get_resname(), '   ')
            for atom in res:
                if atom.element == 'H' or atom.name.startswith('H'):
                    continue
                new_atom = Atom.Atom(atom.name, atom.get_coord(),
                                     atom.get_bfactor(), atom.get_occupancy(),
                                     atom.get_altloc(), atom.get_fullname(),
                                     atom.get_serial_number(), atom.element)
                new_res.add(new_atom)
            new_chain.add(new_res)
            seen_res_ids.add(res_id_tuple)

        if len(new_chain) > 0:
            new_model.add(new_chain)

    if len(new_model) == 0:
        return

    new_struct.add(new_model)
    io = PDBIO()
    io.set_structure(new_struct)
    io.save(output_path)

    return chain_id_map


def _write_pdb_line_by_line(struct_path, output_path, target_chains,
                            chain_keep_sets, res_key_to_idx):
    """Write cleaned PDB by filtering lines (for .pdb source files)."""
    ab_id_str = os.path.basename(output_path).replace('.pdb', '')

    with open(output_path, 'w') as out_f:
        out_f.write(f"HEADER  CLEANED STRUCTURE - {ab_id_str}\n")
        out_f.write(f"REMARK   1 CHAINS: {','.join(sorted(target_chains))}\n")

        in_first_model = True
        model_num = 0
        with open(struct_path) as in_f:
            for line in in_f:
                if line.startswith('MODEL'):
                    model_num += 1
                    if model_num > 1:
                        in_first_model = False
                elif line.startswith('ATOM') and in_first_model:
                    cid = line[21:22]
                    if cid not in chain_keep_sets:
                        continue
                    resseq = int(line[22:26].strip())
                    icode_raw = line[26] if len(line) > 26 else ' '
                    icode = icode_raw if icode_raw.strip() else ' '
                    res_key = (resseq, icode)
                    idx = res_key_to_idx.get(cid, {}).get(res_key)
                    if idx is not None and idx in chain_keep_sets[cid]:
                        out_f.write(line)


# ─── FASTA Writing ──────────────────────────────────────────────────

def write_cleaned_fasta(output_dir, ab_id, vh_seq, vl_seq, ag_chains, chain_seqs,
                        vh_boundaries=None, vl_boundaries=None):
    """Write multi-FASTA file for a cleaned entry.

    Sequences are trimmed to match exactly what was written to the cleaned PDB.
    VH/VL use V-region boundaries; antigen chains are kept in full.
    """
    fasta_path = os.path.join(output_dir, 'accepted', 'cleaned_fastas', f'{ab_id}.fasta')

    # Trim VH/VL to match PDB boundaries
    if vh_boundaries and vh_seq:
        vh_trimmed = vh_seq[vh_boundaries[0]:vh_boundaries[1]]
    else:
        vh_trimmed = vh_seq

    if vl_boundaries and vl_seq:
        vl_trimmed = vl_seq[vl_boundaries[0]:vl_boundaries[1]]
    else:
        vl_trimmed = vl_seq

    with open(fasta_path, 'w') as f:
        if vh_trimmed:
            f.write(f">{ab_id}_VH\n")
            for i in range(0, len(vh_trimmed), 60):
                f.write(vh_trimmed[i:i+60] + '\n')

        if vl_trimmed and vl_trimmed != vh_trimmed:
            f.write(f">{ab_id}_VL\n")
            for i in range(0, len(vl_trimmed), 60):
                f.write(vl_trimmed[i:i+60] + '\n')

        # Antigen chains kept in full (never trimmed)
        for ag_cid in ag_chains:
            ag_seq = chain_seqs.get(ag_cid, '')
            if ag_seq:
                f.write(f">{ab_id}_Ag_{ag_cid}\n")
                for i in range(0, len(ag_seq), 60):
                    f.write(ag_seq[i:i+60] + '\n')

    return fasta_path


# ─── Residue Map Generation ────────────────────────────────────────

def estimate_imgt_offset(struct_seq, boundaries, chain_type='vh', riot_result=None):
    """Estimate the IMGT position of the first V-region residue.

    Two methods, used in priority order:
    1. RIOT-derived: When riot_result contains mutation data with real IMGT positions,
       use the earliest mutation's IMGT position and its index in the V-region sequence
       to back-calculate the offset. This is accurate because RIOT provides true IMGT
       numbering from the alignment (handles gaps, insertions, non-standard truncation).
    2. Cys23 heuristic: Find conserved Cys~23 as anchor. Falls back to this when no
       RIOT data available or RIOT has no mutations.

    Returns (estimated_starting_imgt_position, source_string)
    source is 'riot_derived' or 'heuristic'.
    """
    if not boundaries or len(struct_seq) < 30:
        return (1, 'heuristic')  # Default: assume starts at IMGT 1

    start_idx = boundaries[0]

    # ── Method 1: RIOT-derived offset from mutation IMGT positions ─────
    if riot_result and chain_type == 'vh':
        res_map = riot_result.get('vh_res_map_imgt_to_vregion', {})
    elif riot_result and chain_type == 'vl':
        res_map = riot_result.get('vl_res_map_imgt_to_vregion', {})
    else:
        res_map = None

    if res_map and len(res_map) > 0:
        # Find the earliest IMGT position in mutation data.
        # The V-region sequence from RIOT starts at IMGT 1 (or close to it).
        # If first mutation is at IMGT X, and our V-region has length L,
        # then offset = max(1, X - L + 1) accounts for truncated N-terminus.
        numeric_positions = []
        for label in res_map:
            digits = ''.join(ch for ch in str(label) if ch.isdigit())
            if digits:
                numeric_positions.append(int(digits))
        if not numeric_positions:
            return (1, 'heuristic')
        earliest_imgt = min(numeric_positions)
        v_len = len(struct_seq) if not boundaries else (boundaries[1] - boundaries[0])
        riot_offset = max(1, earliest_imgt - v_len + 1)
        return (riot_offset, 'riot_derived')

    # ── Method 2: Heuristic — find Cys~23 marker ──────────────────────

    # Look for conserved Cys within first 30 residues of the V-region.
    # In IMGT numbering, Cys23 is typically at canonical position ~20-25.
    # If we find Cys at canonical offset N from V-region start, then:
    #   imgt_of_cys = 23
    #   imgt_offset = 23 - N
    v_region_seq = struct_seq[start_idx:start_idx + 60]
    for cys_off in range(15, 35):  # Expect Cys around position 20-30 in V-region
        if cys_off < len(v_region_seq) and v_region_seq[cys_off] == 'C':
            # This is likely the conserved Cys23
            imgt_offset = 23 - cys_off
            return (max(1, imgt_offset), 'heuristic')

    # Fallback: if no clear Cys found, assume structure starts near IMGT 23
    # (common for SAbDab V-region-only depositions)
    return (23, 'heuristic')


def find_exact_sequence_overlap(expected_seq, structural_seq, min_overlap=80,
                                min_coverage=0.90):
    """Locate an exact expected/structure overlap, allowing terminal truncation.

    Returns ``(expected_start, structural_start, overlap_length)`` for the
    longest qualifying overlap, or ``None``. Internal mismatches are never
    accepted. This is intentionally stricter than Stage 5's diagnostic
    alignment because an IMGT residue map must not silently shift positions.
    """
    expected_seq = (expected_seq or '').replace('-', '').upper()
    structural_seq = (structural_seq or '').replace('-', '').upper()
    if not expected_seq or not structural_seq:
        return None

    best = None
    # offset is the structural index corresponding to expected index zero.
    for offset in range(-len(expected_seq) + 1, len(structural_seq)):
        expected_start = max(0, -offset)
        structural_start = max(0, offset)
        overlap = min(
            len(expected_seq) - expected_start,
            len(structural_seq) - structural_start,
        )
        if overlap < min_overlap:
            continue
        if overlap / min(len(expected_seq), len(structural_seq)) < min_coverage:
            continue
        if (expected_seq[expected_start:expected_start + overlap] ==
                structural_seq[structural_start:structural_start + overlap]):
            candidate = (expected_start, structural_start, overlap)
            if best is None or candidate[2] > best[2]:
                best = candidate
    return best


def find_v_region_alignment_boundaries(expected_seq, structural_seq):
    """Locate the modeled V region with Smith-Waterman local alignment.

    The Stage 2 matching rule permits missing modeled residues but no more than
    two substitutions. Reuse that tolerance here so a gap cannot cause Stage 4
    to retain a constant-region tail merely because an exact substring failed.
    """
    expected_seq = (expected_seq or '').replace('-', '').upper()
    structural_seq = (structural_seq or '').replace('-', '').upper()
    result = smith_waterman_local_with_alignment(expected_seq, structural_seq)
    if result is None:
        return None
    identity, aligned_len, _matches, mismatches, _gaps, _a, aligned_struct, _fs, struct_start = result
    if (aligned_len < 50 or mismatches > 2 or
            aligned_len / min(len(expected_seq), len(structural_seq)) < 0.80):
        return None
    modeled_length = sum(residue != '-' for residue in aligned_struct)
    return (struct_start, struct_start + modeled_length)


def build_exact_imgt_chain_map(chain, structural_seq, expected_seq, numbering,
                               original_chain_id, output_chain_id):
    """Map RIOT IMGT labels to structure residues after exact AA verification."""
    overlap = find_exact_sequence_overlap(expected_seq, structural_seq)
    if overlap is None or not numbering:
        return {}

    numbered_items = [
        item for item in numbering
        if str(item.get('aa', '')).upper() not in ('', '-', '.')
    ]
    numbered_sequence = ''.join(
        str(item.get('aa', '')).upper() for item in numbered_items
    )
    numbering_overlap = find_exact_sequence_overlap(
        expected_seq, numbered_sequence, min_overlap=50
    )
    if numbering_overlap is None:
        return {}
    expected_numbering_start, numbered_start, numbered_length = numbering_overlap
    aligned_numbering = []
    for offset, item in enumerate(
            numbered_items[numbered_start:numbered_start + numbered_length]):
        aligned_item = dict(item)
        aligned_item['domain_index'] = expected_numbering_start + offset
        aligned_numbering.append(aligned_item)

    residues = []
    for residue in chain:
        if residue.id[0] not in (' ', ''):
            continue
        aa1 = AA3_TO_1.get(residue.get_resname())
        if aa1:
            residues.append((residue, aa1))

    expected_start, structural_start, overlap_length = overlap
    mapped = {}
    for item in aligned_numbering:
        try:
            domain_index = int(item['domain_index'])
        except (KeyError, TypeError, ValueError):
            continue
        if not expected_start <= domain_index < expected_start + overlap_length:
            continue
        structural_index = structural_start + domain_index - expected_start
        if not 0 <= structural_index < len(residues):
            continue
        residue, aa1 = residues[structural_index]
        expected_aa = str(item.get('aa', '')).upper()
        if expected_aa and expected_aa not in ('?', 'X') and expected_aa != aa1:
            return {}
        imgt_label = str(item.get('imgt', '')).strip()
        if not imgt_label:
            continue
        original_resseq = int(residue.id[1]) if isinstance(residue.id[1], int) else residue.id[1]
        mapped[imgt_label] = {
            'canonical_index': structural_index,
            'domain_index': domain_index,
            'original_chain': original_chain_id,
            'cleaned_chain': output_chain_id,
            'original_resseq': original_resseq,
            'original_icode': residue.id[2] if len(residue.id) > 2 else ' ',
            'cleaned_resseq': original_resseq,
            'aa': aa1,
        }
    return mapped


def build_residue_map(ab_id, vh_chain_id, vl_chain_id, antigen_chain_ids,
                      model, riot_result, vh_boundaries, vl_boundaries,
                      chain_seqs, chain_id_map=None, entry=None,
                      antibody_type='fab'):
    """Build IMGT -> canonical -> original structure -> cleaned structure mapping.

    Uses RIOT-derived IMGT positions when available (from Stage 4 mutation data),
    falls back to conserved Cys23 heuristic only when no RIOT data exists.
    Every residue map records its numbering_source for downstream confidence tracking.
    NOT sequential counting from 1. Reports original PDB residue numbers as
    cleaned residue numbers (since the output PDB preserves original numbering).

    Args:
        chain_id_map: dict mapping original chain ID -> output chain ID (for CIF files)

    Returns dict with per-chain residue mappings, including numbering_source fields.
    """
    res_map = {
        'ab_entry_id': ab_id,
        'vh_residue_map': {},
        'vh_numbering_source': None,
        'vl_residue_map': {} if (vl_chain_id or antibody_type == 'scfv') else None,
        'vl_numbering_source': None,
        'ag_residue_maps': {},
        'chain_id_map': chain_id_map or {},
    }

    # ── VH residue map ────────────────────────────────────────────────
    if vh_chain_id and vh_chain_id in model:
        chain = model[vh_chain_id]
        struct_seq = chain_seqs.get(vh_chain_id, '')
        expected_vh = (entry or {}).get('vh_v_region_sequence', '')
        vh_numbering = (entry or {}).get('vh_imgt_numbering', [])
        exact_vh_map = build_exact_imgt_chain_map(
            chain, struct_seq, expected_vh, vh_numbering,
            vh_chain_id, (chain_id_map or {}).get(vh_chain_id, vh_chain_id),
        )
        if exact_vh_map:
            res_map['vh_residue_map'] = exact_vh_map
            res_map['vh_numbering_source'] = 'riot_exact'

    if (vh_chain_id and vh_chain_id in model and
            res_map['vh_numbering_source'] != 'riot_exact'):
        chain = model[vh_chain_id]
        struct_seq = chain_seqs.get(vh_chain_id, '')
        imgt_offset, vh_numbering_source = estimate_imgt_offset(
            struct_seq, vh_boundaries, 'vh', riot_result=riot_result
        )
        res_map['vh_numbering_source'] = vh_numbering_source

        canonical_idx = 0
        for res in chain:
            if res.id[0] not in (' ', ''):
                continue
            aa1 = AA3_TO_1.get(res.get_resname())
            if not aa1:
                continue

            # Skip residues outside V-region boundaries if trimming
            if vh_boundaries and canonical_idx < vh_boundaries[0]:
                canonical_idx += 1
                continue
            if vh_boundaries and canonical_idx >= vh_boundaries[1]:
                break

            # IMGT position = offset + (canonical index within V-region)
            vregion_idx = canonical_idx - (vh_boundaries[0] if vh_boundaries else 0)
            imgt_pos = imgt_offset + vregion_idx

            original_resseq = int(res.id[1]) if isinstance(res.id[1], int) else res.id[1]
            out_chain_id = (chain_id_map or {}).get(vh_chain_id, vh_chain_id)

            res_map['vh_residue_map'][str(imgt_pos)] = {
                'canonical_index': canonical_idx,
                'original_chain': vh_chain_id,
                'cleaned_chain': out_chain_id,
                'original_resseq': original_resseq,
                'original_icode': res.id[2] if len(res.id) > 2 else ' ',
                'cleaned_resseq': original_resseq,  # PDB preserves original numbering
                'aa': aa1,
            }
            canonical_idx += 1

    # ── VL residue map ────────────────────────────────────────────────
    vl_map_chain_id = vh_chain_id if antibody_type == 'scfv' else vl_chain_id
    if vl_map_chain_id and vl_map_chain_id in model:
        chain = model[vl_map_chain_id]
        struct_seq = chain_seqs.get(vl_map_chain_id, '')
        expected_vl = (entry or {}).get('vl_v_region_sequence', '')
        vl_numbering = (entry or {}).get('vl_imgt_numbering', [])
        exact_vl_map = build_exact_imgt_chain_map(
            chain, struct_seq, expected_vl, vl_numbering,
            vl_map_chain_id,
            (chain_id_map or {}).get(vl_map_chain_id, vl_map_chain_id),
        )
        if exact_vl_map:
            res_map['vl_residue_map'] = exact_vl_map
            res_map['vl_numbering_source'] = 'riot_exact'

    if (vl_chain_id and vl_chain_id in model and
            res_map['vl_numbering_source'] != 'riot_exact'):
        chain = model[vl_chain_id]
        struct_seq = chain_seqs.get(vl_chain_id, '')
        imgt_offset, vl_numbering_source = estimate_imgt_offset(
            struct_seq, vl_boundaries, 'vl', riot_result=riot_result
        )
        res_map['vl_numbering_source'] = vl_numbering_source

        canonical_idx = 0
        for res in chain:
            if res.id[0] not in (' ', ''):
                continue
            aa1 = AA3_TO_1.get(res.get_resname())
            if not aa1:
                continue

            if vl_boundaries and canonical_idx < vl_boundaries[0]:
                canonical_idx += 1
                continue
            if vl_boundaries and canonical_idx >= vl_boundaries[1]:
                break

            vregion_idx = canonical_idx - (vl_boundaries[0] if vl_boundaries else 0)
            imgt_pos = imgt_offset + vregion_idx

            original_resseq = int(res.id[1]) if isinstance(res.id[1], int) else res.id[1]
            out_chain_id = (chain_id_map or {}).get(vl_chain_id, vl_chain_id)

            res_map['vl_residue_map'][str(imgt_pos)] = {
                'canonical_index': canonical_idx,
                'original_chain': vl_chain_id,
                'cleaned_chain': out_chain_id,
                'original_resseq': original_resseq,
                'original_icode': res.id[2] if len(res.id) > 2 else ' ',
                'cleaned_resseq': original_resseq,
                'aa': aa1,
            }
            canonical_idx += 1

    # ── Antigen residue maps ──────────────────────────────────────────
    for ag_cid in antigen_chain_ids:
        if ag_cid not in model:
            continue
        chain = model[ag_cid]
        out_ag_id = (chain_id_map or {}).get(ag_cid, ag_cid)

        cleaned_seq = []
        for res in chain:
            if res.id[0] not in (' ', ''):
                continue
            aa1 = AA3_TO_1.get(res.get_resname())
            if aa1:
                original_resseq = int(res.id[1]) if isinstance(res.id[1], int) else res.id[1]
                cleaned_seq.append({
                    'cleaned_chain': out_ag_id,
                    'original_chain': ag_cid,
                    'original_resseq': original_resseq,
                    'original_icode': res.id[2] if len(res.id) > 2 else ' ',
                    'cleaned_resseq': original_resseq,  # Preserved from original PDB
                    'aa': aa1,
                })
        res_map['ag_residue_maps'][ag_cid] = cleaned_seq

    return res_map


# ─── Main Processing ────────────────────────────────────────────────

def select_physical_assignment(entry, model):
    """Choose the first Stage-2-validated physical candidate present in *model*.

    Stage 3 preserves ``chain_pair_candidates`` and
    ``candidate_antigen_chains`` from Stage 2.  Their order is deterministic
    and Stage 2 has already applied sequence matching, CDR-corruption, Fab
    proximity, and SAAINT antigen checks, so this stage must not reclassify
    or re-pair chains.
    """
    ab_type = entry.get('antibody_type', 'fab')
    candidates = entry.get('physical_chain_candidates') or entry.get('chain_pair_candidates') or []
    for candidate in candidates:
        selected_vh = candidate.get('h_chain')
        selected_vl = candidate.get('l_chain')
        required = [selected_vl] if ab_type == 'vl_only' else [selected_vh]
        if ab_type == 'fab':
            required.append(selected_vl)
        if not all(chain_id and chain_id in model for chain_id in required):
            continue
        antigen_source = candidate.get('antigen_chains', entry.get('candidate_antigen_chains', []))
        verified_ag = [
            chain_id for chain_id in antigen_source
            if chain_id in model and chain_id not in {selected_vh, selected_vl}
        ]
        if verified_ag:
            return selected_vh, selected_vl, verified_ag, None
    return None, None, [], 'No Stage 2 physical chain candidate has a validated antigen chain'

def main():
    parser = argparse.ArgumentParser(description='Stage 4: Structure Cleanup')
    parser.add_argument('--entries', required=True,
                        help='Path to Stage 3 stage3_unique_entries.json')
    parser.add_argument('--riot-results', default='',
                        help='Optional RIOT result directory for enhanced residue maps')
    parser.add_argument('--structure-dirs', nargs='+', default=[],
                        help='Directories containing structure files (fallback if entries lack selected_structure_path)')
    parser.add_argument('-o', '--output', required=True,
                        help='Output directory')
    args = parser.parse_args()

    os.makedirs(args.output, exist_ok=True)
    accepted_pdb_dir = os.path.join(args.output, 'accepted', 'cleaned_pdbs')
    accepted_fasta_dir = os.path.join(args.output, 'accepted', 'cleaned_fastas')
    manual_review_dir = os.path.join(args.output, 'manual_review')
    os.makedirs(accepted_pdb_dir, exist_ok=True)
    os.makedirs(accepted_fasta_dir, exist_ok=True)
    os.makedirs(manual_review_dir, exist_ok=True)

    print("=" * 70)
    print("Stage 4: Structure Cleanup")
    print("=" * 70)

    # ── Load Stage 3 representatives ──────────────────────────────────
    verified_entries = json.load(open(args.entries))
    print(f"\nLoaded {len(verified_entries)} unique entries from Stage 3")

    # ── Load RIOT results for boundary detection ───────────────────────
    riot_map = {}
    if args.riot_results and os.path.exists(args.riot_results):
        for rf in os.listdir(args.riot_results):
            if rf.endswith('.json'):
                key = rf.replace('.json', '')
                with open(os.path.join(args.riot_results, rf)) as f:
                    riot_map[key] = json.load(f)
        print(f"Loaded {len(riot_map)} RIOT results")

    # ── Build structure lookup from Stage 3 entries ────────────────────
    struct_cache = {}  # struct_path -> (model, chain_seqs)

    def get_struct_for_entry(entry):
        """Get parsed structure for an entry, using propagated path or fallback search."""
        struct_path = entry.get('selected_structure_path')

        # If no propagated path, try to find the file
        if not struct_path or not os.path.exists(struct_path):
            pdb_code = entry['pdb_code'].upper()
            import pathlib
            candidates = {path.resolve() for base in args.structure_dirs
                          for path in pathlib.Path(base).rglob('*')
                          if path.stem.upper() == pdb_code
                          and path.suffix.lower() in {'.cif', '.mmcif', '.pdb'} and path.is_file()}
            if len(candidates) != 1:
                return None, None
            struct_path = str(candidates.pop())
            entry['selected_structure_path'] = struct_path

        # Parse and cache (parse once per unique path)
        if struct_path not in struct_cache:
            model, chain_seqs = parse_structure(struct_path)
            struct_cache[struct_path] = (model, chain_seqs)
        entry['_resolved_structure_path'] = struct_path
        return struct_cache[struct_path]

    # ── Process entries grouped by structure path (parse once per PDB) ──
    # Group by selected_structure_path to avoid re-parsing the same file
    struct_to_entries = defaultdict(list)
    orphan_entries = []  # Entries without a valid structure path

    for entry in verified_entries:
        spath = entry.get('selected_structure_path')
        if spath and os.path.exists(spath):
            struct_to_entries[spath].append(entry)
        else:
            orphan_entries.append(entry)

    total_structs = len(struct_to_entries)
    # Orphans may resolve via fallback search — count them separately
    if orphan_entries:
        print(f"  Warning: {len(orphan_entries)} entries lack selected_structure_path, will attempt fallback search")

    print(f"Processing {len(verified_entries)} entries across {total_structs} structure files...")

    results = Counter()
    all_residue_maps = []
    cleaned_entry_list = []
    manual_review_items = []
    start_time = time.time()

    processed_pdbs = 0

    # Process entries with known structure paths (grouped by path)
    for struct_path in sorted(struct_to_entries.keys()):
        entry_list = struct_to_entries[struct_path]
        model, chain_seqs = get_struct_for_entry(entry_list[0])

        if model is None:
            for entry in entry_list:
                results['parse_error'] += 1
                manual_review_items.append({
                    'ab_entry_id': entry['ab_entry_id'],
                    'pdb_code': entry['pdb_code'],
                    'reason': f'Failed to parse structure {struct_path}',
                })
            processed_pdbs += 1
            continue

        for entry in entry_list:
            ab_id = entry['ab_entry_id']
            ab_type = entry.get('antibody_type', 'fab')
            selected_vh, selected_vl, verified_ag, selection_error = select_physical_assignment(entry, model)

            if selection_error:
                results['physical_candidate_missing'] += 1
                manual_review_items.append({
                    'ab_entry_id': ab_id, 'pdb_code': entry['pdb_code'],
                    'reason': selection_error,
                })
                continue

            # Get RIOT data for this entry
            riot_key = ab_id.replace('/', '_')  # Handle special chars in IDs
            riot_data = riot_map.get(riot_key, {})

            # If promoted from fallback (different PDB), use the representative's RIOT key
            if not riot_data:
                rep_riot_key = entry.get('representative_riot_key', '')
                if rep_riot_key:
                    riot_data = riot_map.get(rep_riot_key, {})

            # Last resort: try with original PDB code as key
            if not riot_data:
                riot_data = riot_map.get(entry['pdb_code'].upper(), {})

            # Determine V-region boundaries for trimming
            vh_seq = chain_seqs.get(selected_vh, '')
            vl_seq = chain_seqs.get(selected_vl, '') if selected_vl else ''

            vh_boundaries = None
            vl_boundaries = None

            if vh_seq:
                vh_alignment = find_v_region_alignment_boundaries(
                    entry.get('vh_v_region_sequence', ''), vh_seq
                )
                if vh_alignment:
                    vh_boundaries = vh_alignment
                else:
                    vh_boundaries = find_v_region_boundaries(vh_seq, riot_data, 'vh')

            # For scFv: don't trim — the fused chain contains VH-linker-VL.
            # Trimming by VH boundary would remove the linker and VL entirely.
            if ab_type == 'fab' and selected_vl and vl_seq:
                vl_alignment = find_v_region_alignment_boundaries(
                    entry.get('vl_v_region_sequence', ''), vl_seq
                )
                if vl_alignment:
                    vl_boundaries = vl_alignment
                else:
                    vl_boundaries = find_v_region_boundaries(vl_seq, riot_data, 'vl')
            elif ab_type == 'scfv':
                vh_boundaries = None  # Keep full fused chain
                vl_boundaries = None

            # Write cleaned PDB — returns (atom_count, chain_id_map)
            pdb_output = os.path.join(accepted_pdb_dir, f'{ab_id}.pdb')
            atom_count, cid_map = write_cleaned_pdb(
                model, struct_path, pdb_output,
                vh_chain_id=selected_vh,
                vl_chain_id=selected_vl if ab_type in ('fab', 'vl_only', 'scfv') else None,
                antigen_chain_ids=verified_ag,
                vh_boundaries=vh_boundaries,
                vl_boundaries=vl_boundaries,
            )

            if atom_count == 0:
                results['write_error'] += 1
                manual_review_items.append({
                    'ab_entry_id': ab_id, 'pdb_code': entry['pdb_code'],
                    'reason': f'Write returned 0 atoms',
                })
                continue

            # Write cleaned FASTA — use trimmed sequences matching the PDB
            try:
                fasta_path = write_cleaned_fasta(
                    args.output, ab_id, vh_seq, vl_seq, verified_ag, chain_seqs,
                    vh_boundaries=vh_boundaries, vl_boundaries=vl_boundaries
                )
            except Exception as e:
                print(f"    WARNING: Failed to write FASTA for {ab_id}: {e}")
                fasta_path = None

            # Build residue map with IMGT numbering and chain-ID mapping
            try:
                res_map = build_residue_map(
                    ab_id, selected_vh, selected_vl if ab_type == 'fab' else None,
                    verified_ag, model, riot_data, vh_boundaries, vl_boundaries,
                    chain_seqs=chain_seqs, chain_id_map=cid_map, entry=entry,
                    antibody_type=ab_type,
                )
                all_residue_maps.append(res_map)
            except Exception as e:
                print(f"    WARNING: Failed to build residue map for {ab_id}: {e}")

            # Update entry with file paths
            cleaned_entry = dict(entry)
            cleaned_entry.update({
                'cleaned_pdb_path': pdb_output,
                'cleaned_fasta_path': fasta_path,
                'selected_h_chain': selected_vh,
                'selected_l_chain': selected_vl,
                'verified_antigen_chains': verified_ag,
                'selected_structure_path': struct_path,
                'atom_count': atom_count,
                'vh_trimmed': bool(vh_boundaries),
                'vl_trimmed': bool(vl_boundaries),
            })
            cleaned_entry_list.append(cleaned_entry)
            results['success'] += 1

        processed_pdbs += 1
        total_structs_done = processed_pdbs + len(orphan_entries)
        if processed_pdbs % 50 == 0 or processed_pdbs == total_structs:
            elapsed = time.time() - start_time
            pct = 100 * processed_pdbs / max(total_structs, 1)
            print(f"  [{processed_pdbs}/{total_structs} structures] ({pct:.1f}%) "
                  f"Success: {results['success']}, Errors: {sum(v for k,v in results.items() if 'error' in k or 'not_found' in k or 'missing' in k)}")

    # Handle orphan entries (no propagated structure path — try fallback search)
    for entry in orphan_entries:
        model, chain_seqs = get_struct_for_entry(entry)
        if model is None:
            results['structure_not_found'] += 1
            manual_review_items.append({
                'ab_entry_id': entry['ab_entry_id'],
                'pdb_code': entry['pdb_code'],
                'reason': 'Structure file not found (no propagated path, fallback search failed)',
            })
            continue

        # Process this orphan entry like a normal entry
        ab_id = entry['ab_entry_id']
        ab_type = entry.get('antibody_type', 'fab')
        selected_vh, selected_vl, verified_ag, selection_error = select_physical_assignment(entry, model)

        if selection_error:
            results['physical_candidate_missing'] += 1
            manual_review_items.append({
                'ab_entry_id': ab_id, 'pdb_code': entry['pdb_code'],
                'reason': selection_error,
            })
            continue

        riot_key = ab_id.replace('/', '_')
        riot_data = riot_map.get(riot_key, {})
        if not riot_data:
            rep_riot_key = entry.get('representative_riot_key', '')
            if rep_riot_key:
                riot_data = riot_map.get(rep_riot_key, {})
        if not riot_data:
            riot_data = riot_map.get(entry['pdb_code'].upper(), {})

        vh_seq = chain_seqs.get(selected_vh, '')
        vl_seq = chain_seqs.get(selected_vl, '') if selected_vl else ''

        vh_boundaries = None
        if vh_seq:
            vh_alignment = find_v_region_alignment_boundaries(
                entry.get('vh_v_region_sequence', ''), vh_seq
            )
            if vh_alignment:
                vh_boundaries = vh_alignment
            else:
                vh_boundaries = find_v_region_boundaries(vh_seq, riot_data, 'vh')
        vl_boundaries = None
        if ab_type in ('fab', 'vl_only') and selected_vl and vl_seq:
            vl_alignment = find_v_region_alignment_boundaries(
                entry.get('vl_v_region_sequence', ''), vl_seq
            )
            if vl_alignment:
                vl_boundaries = vl_alignment
            else:
                vl_boundaries = find_v_region_boundaries(vl_seq, riot_data, 'vl')

        # The fallback/orphan path must follow the same scFv rule as the
        # cached-structure path: retain the complete fused chain, including
        # linker and both V domains, rather than trimming it as VH.
        if ab_type == 'scfv':
            vh_boundaries = None
            vl_boundaries = None

        orphan_struct_path_str = entry.get('_resolved_structure_path', '')

        pdb_output = os.path.join(accepted_pdb_dir, f'{ab_id}.pdb')
        atom_count, cid_map = write_cleaned_pdb(
            model, orphan_struct_path_str or '', pdb_output,
            vh_chain_id=selected_vh,
            vl_chain_id=selected_vl if ab_type in ('fab', 'vl_only', 'scfv') else None,
            antigen_chain_ids=verified_ag,
            vh_boundaries=vh_boundaries,
            vl_boundaries=vl_boundaries,
        )

        if atom_count > 0:
            try:
                fasta_path = write_cleaned_fasta(
                    args.output, ab_id, vh_seq, vl_seq, verified_ag, chain_seqs,
                    vh_boundaries=vh_boundaries, vl_boundaries=vl_boundaries
                )
            except Exception:
                fasta_path = None

            try:
                res_map = build_residue_map(
                    ab_id, selected_vh, selected_vl if ab_type == 'fab' else None,
                    verified_ag, model, riot_data, vh_boundaries, vl_boundaries,
                    chain_seqs=chain_seqs, chain_id_map=cid_map, entry=entry,
                    antibody_type=ab_type,
                )
                all_residue_maps.append(res_map)
            except Exception:
                pass

            cleaned_entry = dict(entry)
            cleaned_entry.update({
                'cleaned_pdb_path': pdb_output,
                'cleaned_fasta_path': fasta_path,
                'selected_h_chain': selected_vh,
                'selected_l_chain': selected_vl,
                'verified_antigen_chains': verified_ag,
                'selected_structure_path': orphan_struct_path_str,
                'atom_count': atom_count,
                'vh_trimmed': bool(vh_boundaries),
                'vl_trimmed': bool(vl_boundaries),
            })
            cleaned_entry_list.append(cleaned_entry)
            results['success'] += 1

    # ── Write outputs ──────────────────────────────────────────────────
    elapsed = time.time() - start_time

    write_json(cleaned_entry_list, os.path.join(args.output, 'stage4_cleaned_entries.json'))
    print(f"\nCleaned entries: {len(cleaned_entry_list)} -> stage4_cleaned_entries.json")

    if all_residue_maps:
        write_json(all_residue_maps, os.path.join(args.output, 'stage4_residue_maps.json'))
        print(f"Residue maps: {len(all_residue_maps)} -> stage4_residue_maps.json")

    if manual_review_items:
        review_path = os.path.join(args.output, 'stage4_manual_review.json')
        write_json(manual_review_items, review_path)
        print(f"Manual review items: {len(manual_review_items)}")

    # ── Stats ──────────────────────────────────────────────────────────
    stats = {
        'total_stage3_input': len(verified_entries),
        # The materialized-entry list is the authoritative count.  It avoids
        # reporting a partial Counter value if a future control-flow branch is
        # added around an otherwise successful write.
        'success': len(cleaned_entry_list),
        'structure_not_found': results.get('structure_not_found', 0),
        'parse_error': results.get('parse_error', 0),
        'vh_missing': results.get('vh_missing', 0),
        'physical_candidate_missing': results.get('physical_candidate_missing', 0),
        'write_error': results.get('write_error', 0),
        'success_rate_pct': round(100 * len(cleaned_entry_list) / max(len(verified_entries), 1), 1),
        'residue_maps_generated': len(all_residue_maps),
        'time_seconds': elapsed,
    }

    write_json(stats, os.path.join(args.output, 'stage4_stats.json'))

    print(f"\n{'=' * 70}")
    print("Stage 4 Complete!")
    print(f"  Success: {stats['success']} ({stats['success_rate_pct']}%)")
    print(f"  Structure not found: {stats['structure_not_found']}")
    print(f"  Parse errors: {stats['parse_error']}")
    print(f"  VH missing: {stats['vh_missing']}")
    print(f"  Physical candidate missing: {stats['physical_candidate_missing']}")
    print(f"  Write errors: {stats['write_error']}")
    print(f"  Residue maps: {stats['residue_maps_generated']}")
    print(f"  Time: {elapsed:.0f}s ({elapsed/60:.1f}min)")


if __name__ == "__main__":
    main()
