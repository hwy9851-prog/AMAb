#!/usr/bin/env python3
"""Pipeline v8 shared utilities."""

import csv
import json
import os
from collections import defaultdict

AA3_TO_1 = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLU': 'E', 'GLN': 'Q', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V',
}

MAX_IMGT = 128


# ─── RCSB FASTA cache ────────────────────────────────────────────────

def load_rcsb_fasta_cache(path):
    """Load the cached RCSB FASTA records, keyed case-insensitively by PDB."""
    if not path or not os.path.exists(path):
        return {}
    with open(path) as handle:
        return {str(key).upper(): value for key, value in json.load(handle).items()}


def rcsb_fasta_records(rcsb_entry):
    """Return every cached protein FASTA record without trusting RCSB labels.

    The cache stores records under historical ``ab_groups`` and ``ag_groups``
    names.  They are only containers here: Stage 1 sends every sequence to
    RIOT, whose result determines antibody versus antigen identity.
    """
    records = []
    seen = set()
    for container in ('fasta_records', 'ab_groups', 'ag_groups'):
        for group in rcsb_entry.get(container, []):
            sequence = (group.get('sequence') or '').strip().upper()
            chain_ids = tuple(sorted({normalize_chain_id(c) for c in group.get('chain_ids', group.get('chains', [])) if c}))
            if not sequence or not chain_ids:
                continue
            key = (sequence, chain_ids)
            if key in seen:
                continue
            seen.add(key)
            records.append({
                'sequence': sequence,
                'chain_ids': list(chain_ids),
                'description': group.get('description', ''),
                'source_container': container,
            })
    return records


def load_sabdab2_annotations(csv_paths):
    """Load one or more SAbDab 2 CSV files into a lookup dict.

    csv_paths: path to a single CSV, list of paths, or directory containing CSVs.
    Returns: {pdb_code_upper: [annotation_dicts]}

    Each annotation dict contains: H, L, Ag, heavy_id, light_id, type.
    Resolution values are stored separately as a PDB-level key:
      annotations[pdb_code] = list of annotation dicts (as before)
      annotations['__resolution__'] = {pdb_code_upper: resolution_str_or_None}

    Resolution is read from column 'resolution' in the CSV.  When a PDB has
    multiple SAbDab rows the resolution should be identical, but we keep the
    last-seen value for robustness.
    """
    annotations = defaultdict(list)
    resolution_map = {}   # pdb_code_upper -> resolution string (or None)

    if isinstance(csv_paths, str):
        csv_paths = [csv_paths]

    all_files = []
    for p in csv_paths:
        if os.path.isdir(p):
            for f in sorted(os.listdir(p)):
                if f.endswith('.csv'):
                    all_files.append(os.path.join(p, f))
        elif os.path.exists(p):
            all_files.append(p)

    total_rows = 0
    for csv_file in all_files:
        with open(csv_file, newline='') as f:
            reader = csv.DictReader(f)
            for row in reader:
                pdb_col = row.get('PDB', '')
                try:
                    pdb_code = pdb_col.replace('pdb_', '').lstrip('0').upper()
                except Exception:
                    continue

                # Capture resolution (column 35 in SAbDab 2 CSV)
                res_val = row.get('resolution', '').strip()
                if res_val:
                    resolution_map[pdb_code] = res_val
                elif pdb_code not in resolution_map:
                    resolution_map[pdb_code] = None

                hchain = normalize_chain_id(row.get('Hchain', ''))
                lchain = normalize_chain_id(row.get('Lchain', ''))
                ag_raw = row.get('antigen_chain', 'NA')

                if ag_raw and ag_raw != 'NA':
                    ag_chains = [normalize_chain_id(c.strip()) for c in ag_raw.split('|')
                                if c.strip() and c.strip().upper() != 'NA']
                else:
                    ag_chains = []

                annotations[pdb_code].append({
                    'H': hchain,
                    'L': lchain,
                    'Ag': ag_chains,
                    'heavy_id': row.get('HEAVY_ID', ''),
                    'light_id': row.get('LIGHT_ID', ''),
                    'type': row.get('type', ''),
                })
                total_rows += 1

    # Store resolution map as a special key so existing callers still work
    annotations['__resolution__'] = resolution_map

    print(f"  Loaded SAbDab 2: {total_rows} instances across "
          f"{len(annotations) - 1} PDBs from {len(all_files)} file(s)")
    res_with_val = sum(1 for v in resolution_map.values() if v is not None)
    print(f"  Resolution available in SAbDab: {res_with_val}/{len(resolution_map)} PDBs")
    return annotations


# ─── Chain ID Normalization ──────────────────────────────────────────

def normalize_chain_id(chain_str):
    """Normalize chain IDs like 'Chain A' -> 'A', 'chain B' -> 'B'.

    RCSB sometimes returns 'Chain X' format; SAbDab uses bare letters.
    """
    if not chain_str:
        return chain_str
    s = str(chain_str).strip()
    # Handle "Chain A" or "chain A" format
    prefix_removed = s.replace('Chain ', '').replace('chain ', '').strip()
    if '[auth ' in prefix_removed and prefix_removed.endswith(']'):
        return prefix_removed.split('[auth ', 1)[1][:-1].strip()
    return prefix_removed


# ─── Structure Parsing ──────────────────────────────────────────────

def build_chain_sequence_map(model):
    """Build chain_id -> AA sequence map from a Bio.PDB Model."""
    chain_seqs = {}
    for chain in model:
        cid = chain.id
        aa_list = []
        for residue in chain:
            if residue.get_resname() in ('HOH', 'WAT', 'DOD', 'TIP'):
                continue
            atom_names = [a.name for a in residue]
            if 'CA' not in atom_names:
                continue
            aa1 = AA3_TO_1.get(residue.get_resname())
            if aa1:
                aa_list.append(aa1)
        chain_seqs[cid] = ''.join(aa_list)
    return chain_seqs


def build_chain_coord_cache(model):
    """Pre-compute heavy atom and CA coordinates for every chain.

    Returns dict: {chain_id: {'heavy': np_array, 'ca': np_array}}.
    """
    import numpy as np
    cache = {}
    for chain in model:
        cid = chain.id
        heavy_coords = []
        ca_coords = []
        for residue in chain:
            res_name = residue.get_resname()
            if res_name in ('HOH', 'WAT', 'DOD', 'TIP'):
                continue
            for atom in residue:
                if atom.element == 'H' or atom.name.startswith('H'):
                    continue
                heavy_coords.append(atom.get_coord())
                if atom.name == 'CA':
                    ca_coords.append(atom.get_coord())
        entry = {}
        if heavy_coords:
            entry['heavy'] = np.array(heavy_coords)
        if ca_coords:
            entry['ca'] = np.array(ca_coords)
        if 'ca' not in entry and 'heavy' in entry:
            entry['ca'] = entry['heavy']
        cache[cid] = entry
    return cache


def parse_structure(struct_path):
    """Parse structure file, return (model, chain_seqs) or (None, error_msg).

    Only uses the first model.
    """
    from Bio.PDB import PDBParser, MMCIFParser
    ext = os.path.splitext(struct_path)[1].lower()
    parser_cls = MMCIFParser if ext in ('.cif', '.mmcif') else PDBParser
    parser = parser_cls(QUIET=True)
    try:
        struct = parser.get_structure('x', struct_path)
        model = struct[0]  # First model only
        chain_seqs = build_chain_sequence_map(model)
        return model, chain_seqs
    except Exception as e:
        return None, str(e)


# ─── Resolution Lookup ──────────────────────────────────────────────

def get_resolution_from_cif(cif_path):
    """Extract resolution from a CIF/MMCIF file's _reflns.d_resolution_high field.

    Returns resolution as a float (Angstroms), or None if not found.
    Used as fallback when SAbDab does not have resolution for a PDB.
    """
    if not cif_path or not os.path.exists(cif_path):
        return None
    try:
        with open(cif_path, 'r', errors='ignore') as f:
            for line in f:
                if '_reflns.d_resolution_high' in line:
                    parts = line.strip().split()
                    if len(parts) >= 2:
                        try:
                            return float(parts[1])
                        except ValueError:
                            return None
                    break
    except Exception:
        pass
    return None


# ─── Proximity Checking ──────────────────────────────────────────────

HEAVY_CONTACT_CUTOFF_SQ = 25.0   # 5Å^2 for heavy-atom contact verification
CA_SCREEN_CUTOFF_SQ = 64.0       # 8Å^2 for fast CA screening


def _ca_screen_in_contact(coord_cache, chain_a_id, chain_b_id):
    """Fast C-alpha screening: are any CA atoms within 8Å?"""
    entry_a = coord_cache.get(chain_a_id)
    entry_b = coord_cache.get(chain_b_id)
    if entry_a is None or entry_b is None:
        return False
    ca_a = entry_a.get('ca')
    ca_b = entry_b.get('ca')
    if ca_a is None or ca_b is None:
        return False

    import numpy as np
    diffs = ca_a[np.newaxis, :, :] - ca_b[:, np.newaxis, :]
    dists_sq = np.sum(diffs**2, axis=2)
    return bool(np.any(dists_sq <= CA_SCREEN_CUTOFF_SQ))


def count_contacts_cached(coord_cache, chain_a_id, chain_b_id):
    """Count heavy-atom pairs within 5Å between two chains.

    Two-stage approach for performance:
      1. Quick C-alpha screening at 8Å (fast, no false negatives for real interfaces)
      2. Precise heavy-atom counting at 5Å only if CA screening passes
    """
    entry_a = coord_cache.get(chain_a_id)
    entry_b = coord_cache.get(chain_b_id)
    if entry_a is None or entry_b is None:
        return 0

    # Stage 1: Fast CA screen — if no CAs within 8Å, skip expensive heavy-atom check
    if not _ca_screen_in_contact(coord_cache, chain_a_id, chain_b_id):
        return 0

    # Stage 2: Precise heavy-atom contacts at 5Å (no sampling — use all atoms)
    heavy_a = entry_a.get('heavy')
    heavy_b = entry_b.get('heavy')
    if heavy_a is None or heavy_b is None:
        return 0

    import numpy as np
    diffs = heavy_a[np.newaxis, :, :] - heavy_b[:, np.newaxis, :]
    dists_sq = np.sum(diffs**2, axis=2)
    return int(np.sum(dists_sq <= HEAVY_CONTACT_CUTOFF_SQ))


def chains_in_contact_cached(coord_cache, chain_a_id, chain_b_id):
    """Check if two chains have meaningful heavy-atom contact within 5Å.

    Requires >=3 atom pairs to filter crystal-packing noise (single atom contacts)."""
    return count_contacts_cached(coord_cache, chain_a_id, chain_b_id) >= 3


def find_contacting_chains_cached(coord_cache, source_chain_ids, candidate_chain_ids):
    """Find which candidate chains are within 5Å heavy-atom contact of any source chain.

    Two-stage: CA screening at 8Å first, then heavy-atom verification at 5Å.
    No sampling — uses all atoms for correctness.
    """
    import numpy as np

    # Build combined CA coords for fast screening
    ca_coords = []
    for cid in source_chain_ids:
        entry = coord_cache.get(cid)
        if entry is not None and 'ca' in entry:
            ca_coords.append(entry['ca'])
    if not ca_coords:
        return []
    ab_ca = np.vstack(ca_coords)

    contacting = []
    for ag_cid in candidate_chain_ids:
        entry = coord_cache.get(ag_cid)
        if entry is None:
            continue
        ag_ca = entry.get('ca')
        if ag_ca is None:
            continue

        # Stage 1: CA screening at 8Å (fast, no sampling needed for CA)
        diffs = ab_ca[np.newaxis, :, :] - ag_ca[:, np.newaxis, :]
        dists_sq = np.sum(diffs**2, axis=2)
        if not np.any(dists_sq <= CA_SCREEN_CUTOFF_SQ):
            continue  # No CAs close enough — skip

        # Stage 2: Heavy-atom verification at 5Å
        ag_heavy = entry.get('heavy')
        if ag_heavy is None:
            contacting.append(ag_cid)  # fallback to CA-only if no heavy atoms
            continue

        # Build combined heavy coords for source chains
        heavy_coords = []
        for cid in source_chain_ids:
            e = coord_cache.get(cid)
            if e is not None and 'heavy' in e:
                heavy_coords.append(e['heavy'])
        if not heavy_coords:
            contacting.append(ag_cid)  # fallback
            continue

        ab_heavy = np.vstack(heavy_coords)
        diffs_h = ab_heavy[np.newaxis, :, :] - ag_heavy[:, np.newaxis, :]
        dists_sq_h = np.sum(diffs_h**2, axis=2)
        if np.any(dists_sq_h <= HEAVY_CONTACT_CUTOFF_SQ):
            contacting.append(ag_cid)

    return contacting


def find_best_vl_pair(coord_cache, vh_chain_id, all_candidate_vls,
                      contact_threshold=10, min_dist_threshold=5.0):
    """Rank VL candidates by heavy-atom contact count with this VH at 5Å.

    Two-stage: CA screening first, then heavy-atom counting.
    Returns (best_vl_id, contact_count, min_distance) or None.
    """
    entry_vh = coord_cache.get(vh_chain_id)
    if entry_vh is None:
        return None

    best_vl = None
    best_contacts = 0
    best_min_dist_sq = float('inf')

    for cand_vl in sorted(all_candidate_vls):
        if cand_vl == vh_chain_id:
            continue
        n = count_contacts_cached(coord_cache, vh_chain_id, cand_vl)
        entry_vl = coord_cache.get(cand_vl)
        if entry_vl is None:
            continue

        # Compute min distance from heavy atoms for the best candidate
        if n > 0:
            heavy_vh = entry_vh.get('heavy')
            heavy_vl = entry_vl.get('heavy')
            if heavy_vh is not None and heavy_vl is not None:
                import numpy as np
                diffs = heavy_vh[np.newaxis, :, :] - heavy_vl[:, np.newaxis, :]
                dists_sq = np.sum(diffs**2, axis=2)
                min_ds = float(np.min(dists_sq))
            else:
                # Fallback to CA distance
                vh_ca = entry_vh.get('ca')
                vl_ca = entry_vl.get('ca')
                if vh_ca is not None and vl_ca is not None:
                    import numpy as np
                    diffs = vh_ca[np.newaxis, :, :] - vl_ca[:, np.newaxis, :]
                    dists_sq = np.sum(diffs**2, axis=2)
                    min_ds = float(np.min(dists_sq))
                else:
                    min_ds = best_min_dist_sq

            if n > best_contacts:
                best_contacts = n
                best_vl = cand_vl
                best_min_dist_sq = min_ds

    if best_vl is None:
        return None
    if best_contacts < contact_threshold:
        return None
    if float(best_min_dist_sq)**0.5 > min_dist_threshold:
        return None
    return (best_vl, best_contacts, best_min_dist_sq)


# ─── IMGT Sequence Extraction ──────────────────────────────────────

def extract_imgt_sequence(model, chain_id):
    """Extract variable-region sequence from a chain.

    Tries IMGT numbering first (CIF files). Falls back to sequential extraction
    for PDB files that don't have IMGT residue numbers.

    Preserves insertion-coded residues: uses (res_num, icode) tuple as key so
    CDR loop insertions (e.g., IMGT 52A, 52B) are NOT dropped as duplicates.

    Returns tuple: (sequence_string, is_imgt_numbered_bool)
    - is_imgt=True means positions correspond to IMGT numbering (safe for position checks)
    - is_imgt=False means sequential numbering (position-based checks NOT reliable)
    """
    if chain_id not in model:
        return None, False

    chain = model[chain_id]
    by_imgt = {}  # (res_num, icode) -> aa1, preserves insertion codes
    all_residues = []
    max_res_num = 0

    for residue in chain:
        if residue.id[0] not in (' ', ''):
            continue
        aa1 = AA3_TO_1.get(residue.get_resname())
        if not aa1:
            continue
        try:
            res_num = int(residue.id[1])
            icode = residue.id[2] if len(residue.id) > 2 else ' '
            if res_num > max_res_num:
                max_res_num = res_num
            # Use (res_num, icode) tuple to preserve insertion-coded residues
            imgt_key = (res_num, icode)
            if 1 <= res_num <= MAX_IMGT and imgt_key not in by_imgt:
                by_imgt[imgt_key] = aa1
        except (ValueError, TypeError):
            pass
        all_residues.append(aa1)

    # Determine if this looks like proper IMGT numbering:
    # - At least 80 residues extracted within IMGT range 1-128
    # - Max residue number well beyond 128 (constant region present)
    # - Density check: IMGT numbering has gaps (~75-85% filled),
    #   sequential numbering fills positions densely (>90%)
    density = len(by_imgt) / MAX_IMGT if MAX_IMGT > 0 else 0
    is_imgt = (len(by_imgt) >= 80 and max_res_num > 150 and density < 0.95)

    if is_imgt:
        seq = []
        # Sort by (res_num, icode) so insertions follow their base residue
        for pos_key in sorted(by_imgt.keys()):
            seq.append(by_imgt[pos_key])
        return ''.join(seq), True

    # Fallback: use first ~250 residues (sequential numbering, positions NOT IMGT)
    return ''.join(all_residues[:250]), False


# ─── Sequence Verification ──────────────────────────────────────────────

def verify_is_vh_sequence(seq, is_imgt=True):
    """Check VH characteristics.

    If is_imgt=True: checks conserved residues at IMGT positions ~23 and ~50.
    If is_imgt=False: checks for presence of Cys+Trp (less precise).
    """
    if not seq or len(seq) < 60:
        return False, f"too short ({len(seq) if seq else 0} AA)"

    if is_imgt:
        # IMGT position-based check (accurate)
        has_cys_23 = any(seq[i] == 'C' for i in range(17, 28) if i < len(seq))
        has_trp_50 = any(seq[i] == 'W' for i in range(44, 55) if i < len(seq))
        if has_cys_23 and has_trp_50:
            return True, "VH confirmed (Cys~23, Trp~50)"
        elif has_cys_23:
            return True, "VH likely (Cys~23)"
        else:
            return False, f"no VH pattern"
    else:
        # Sequential numbering fallback — presence check only
        var_region = seq[:128]
        has_cys = 'C' in var_region
        has_trp = 'W' in var_region
        if has_cys and has_trp:
            return True, "VH likely (Cys+Trp)"
        elif has_cys:
            return True, "VH possible (Cys)"
        else:
            return False, f"no VH pattern"


def verify_is_vl_sequence(seq, is_imgt=True):
    """Check VL characteristics.

    If is_imgt=True: checks conserved residues at IMGT positions ~106 and ~104.
    If is_imgt=False: checks for presence of Cys+Phe (less precise).

    IMPORTANT: For short sequences (<115 AA) detected as IMGT, the position-based
    check for Cys@~106 may fail because the sequence doesn't extend that far.
    In that case, fall back to presence-only check to avoid false negatives on
    truncated VL domains.
    """
    if not seq or len(seq) < 50:
        return False, f"too short ({len(seq) if seq else 0} AA)"

    if is_imgt and len(seq) >= 115:
        # IMGT position-based check (accurate, but only for long enough sequences)
        has_cys_106 = any(seq[i] == 'C' for i in range(100, 111) if i < len(seq))
        has_phe_104 = any(seq[i] == 'F' for i in range(98, 109) if i < len(seq))
        if has_cys_106 and has_phe_104:
            return True, "VL confirmed (Cys~106, Phe~104)"
        elif has_cys_106:
            return True, "VL likely (Cys~106)"
        else:
            return False, f"no VL pattern"

    # Fallback for short sequences or non-IMGT numbering — presence check only
    var_region = seq[:128]
    has_cys = 'C' in var_region
    has_phe = 'F' in var_region
    if has_cys and has_phe:
        return True, "VL likely (Cys+Phe)"
    elif has_cys:
        return True, "VL possible (Cys)"
    else:
        return False, f"no VL pattern"


# ─── Assembly PDB Extraction ────────────────────────────────────────────

def extract_assembly_pdb(struct_path, chain_ids, output_path):
    """Extract specific chains into a reduced PDB file (model 0 only)."""
    ext = os.path.splitext(struct_path)[1].lower()
    if ext in ('.cif', '.mmcif'):
        from Bio.PDB import MMCIFParser, PDBIO, Select
        class ChainSelector(Select):
            def __init__(self, cids):
                self.chain_ids = set(cids)
            def accept_chain(self, chain):
                return chain.id in self.chain_ids
        try:
            parser = MMCIFParser(QUIET=True)
            structure = parser.get_structure("x", struct_path)
            model = structure[0]  # First model only
            pio = PDBIO()
            pio.set_structure(model)
            pio.save(output_path, select=ChainSelector(chain_ids))
            with open(output_path) as f:
                body = f.read()
            pdb_code = os.path.basename(struct_path).rsplit('.', 1)[0].upper()
            with open(output_path, "w") as f:
                f.write(f"HEADER  EXTRACTED ASSEMBLY FROM {pdb_code}\n")
                f.write(f"REMARK   1 CHAINS: {','.join(sorted(chain_ids))}\n")
                f.write(body)
            with open(output_path) as f:
                return sum(1 for l in f if l.startswith("ATOM"))
        except Exception:
            return 0

    # PDB file path — track MODEL/ENDMDL to only write first model
    try:
        chain_set = set(chain_ids)
        headers = []
        atom_lines = []
        in_model_0 = True
        model_count = 0
        with open(struct_path) as f:
            for line in f:
                if line.startswith(("HEADER", "COMPND", "REMARK   1")):
                    headers.append(line)
                elif line.startswith("MODEL"):
                    model_count += 1
                    if model_count > 1:
                        in_model_0 = False
                elif line.startswith("ENDMDL"):
                    pass
                elif line.startswith("ATOM") and in_model_0:
                    cid = line[21:22]
                    if cid in chain_set:
                        atom_lines.append(line)
        pdb_code = os.path.basename(struct_path).rsplit('.', 1)[0].upper()
        with open(output_path, "w") as f:
            f.write(f"HEADER  EXTRACTED ASSEMBLY FROM {pdb_code}\n")
            f.write(f"REMARK   1 CHAINS: {','.join(sorted(chain_ids))}\n")
            for h in headers[:3]:
                f.write(h)
            for line in atom_lines:
                f.write(line)
        return len(atom_lines)
    except Exception:
        return 0


# ─── Logging Helpers ──────────────────────────────────────────────

def log_progress(current, total, label="Processed", extra=""):
    """Print progress indicator."""
    if current % 100 == 0 or current == total:
        pct = 100 * current / max(total, 1)
        msg = f"  {label}: {current}/{total} ({pct:.1f}%)"
        if extra:
            msg += f" | {extra}"
        print(msg, flush=True)


def write_json(data, path):
    """Write data to JSON file with indent."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as f:
        json.dump(data, f, indent=2)
