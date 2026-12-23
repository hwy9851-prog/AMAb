# AMAb | Antibody mutation benchmark

This code prepares antibody–antigen structures, checks which substitutions were scored and evaluates predictions against experimental binding records. It accompanies the v59 analysis. It is a **code-only release**: not a mirror of the laboratory computers, a training set or a bundle of prediction software.

The benchmark asks two different questions. Within a dataset, do predicted scores rank variants in the same order as quantitative measurements? Within the same antibody–antigen system, do variants with weak or unresolved binding tend to receive lower scores than those with quantitative measurements? The second comparison does **not** assume that every quantitatively measured variant binds strongly.

## License

The [AMAb Academic Research and Teaching License](LICENSE) allows eligible users at public or nonprofit universities, colleges and research institutes to use and modify the original code for noncommercial academic research, teaching and independent verification of published findings. Commercial use, including internal company research, requires separate written permission from the copyright holders.

This license covers the original AMAb code, tests and accompanying software documentation. It does not cover datasets, study metadata (including `complexes.csv`), structures, predictions, model weights or third-party software. Those materials remain subject to their own terms.

## Start here

The study used 28 datasets and 27 distinct Protein Data Bank (PDB) entries. Two datasets share a PDB deposit but not necessarily the same parental antibody. Keep the dataset identifier, not just the PDB code, when joining files.

The checked environment used Python 3.13.13 and the direct dependencies in requirements.txt. Use a separate environment. Run commands from this directory, without Python optimization flags. Use trusted local inputs and new output directories. Tests use synthetic examples and do not require the study files or external model programs.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -B -m unittest discover
```

| Goal | Entry point | Additional inputs |
|---|---|---|
| Reconstruct the reviewed references | finalize_reference.py | Original PDB files and two reviewed parental structures |
| Inspect the automatic cleanup process | build_entries.py through cleanup_structures.py | Selection table, sequence cache, local coordinates |
| Check residue mapping | validate_mappings.py | Frozen sequence records, maps, contracts and paired-structure logs |
| Rescore existing corrected FoldX pairs | score_pairs.py | Matched wild-type/mutant PDB files, pair manifest and separately installed FoldX |
| Reconcile predictions | collect_predictions.py and score_ledger.py | Recorded model outputs, measurement table and identifier crosswalk |
| Reproduce the comparisons | benchmark.py and verify_statistics.py | Aligned scores and original AbAgym interface membership |
| Compare energy components | energy_terms.py | Archived component and structure-pair exports |

## 1. Prepare references

**For the study, use the reviewed selection.** The chain letters in complexes.csv are author identifiers. The antibody column identifies the two chains. The targets column lists candidate antigen copies, assembly gives the selected deposited chain group and expected records the contacting copies retained after review. The two start/end intervals index observed residues in the listed antibody chains, starting at zero and excluding the end. The last columns record expected group sizes and the location of any identity control. G6 is retained in two source dataset keys; the PDB antibody in 4ZFF and 4ZFG is 5A12.

```sh
python finalize_reference.py AbAgym_VEGF_2017b_G6 deposits/4ZFF.pdb references/vegf
python finalize_reference.py CR9114 deposits/4FQY.pdb references/cr9114 --curated parents/CR9114.pdb
```

Use the same deposited PDB version and author frame, including the REMARK 350 chain list. The script checks heavy-atom contacts at 5 Å, preserves insertion codes, verifies the selected atom records against the reviewed digest and writes reference.pdb, reference.fasta and audit.json. A digest mismatch is a stop for review, not a reason to replace the stored digest. Atom serial numbers, chain order and trailing whitespace do not enter that check. The output is not a byte-for-byte copy of the input PDB. The check does not generate symmetry mates or infer a new assembly.

- **deposit** (25 datasets): use the reviewed residue intervals and antigen copies.
- **occupancy** (one dataset): for CR6261_MAGMA_seq_2024, retain the highest-occupancy atom at alternate locations, keeping the first on ties.
- **curated** (two datasets): CR6261_eLife_2021 and CR9114 require separately prepared parental structures. Substituting the deposited antibody would change the sequence. The program checks the parental coordinates rather than trying to infer these edits.

**For automatic candidate selection**, provide a CSV with columns PDB,resolution,Hchain,Lchain,antigen_chain,HEAVY_ID,LIGHT_ID,type, and a sequence cache keyed by PDB code. Each cache entry holds a fasta_records list of objects with sequence, chain_ids and description. Each chain_ids value is a list. Use local PDB or mmCIF files with the deposit code as basename. The cache supplies sequences; RIOT identifies antibody domains. The remaining stages pair chains, screen contacts, group duplicates within a deposit, and trim variable domains.

```sh
python build_entries.py --sabdab2-dir selection.csv --structure-dirs deposits --rcsb-cache sequences.json -o one
python classify_and_pair.py --input one/stage1_antibody_entries.json --structure-dirs deposits -o two
python group_and_dedup.py --input two/stage2_ab_entries.json -o three
python cleanup_structures.py --entries three/stage3_unique_entries.json --structure-dirs deposits -o four
```

Inspect exclusions, warnings and residue maps before using any candidate. **Stage 4 is not the final study reference.** The available cache lacked 11OL; the classifier did not resolve an antigen in 9ODB. The reviewed route handles both without guessing chain roles. Multiple candidates can also occur in one deposit. In particular, do not collapse different physical copies of an antigen on sequence similarity alone. The reviewed pairs include C+D in 4ZFF, V+W in 1BJ1 and C+V in 7KF0.

## 2. Check what was scored

The following commands use descriptive directory names, not bundled example data. A row key consists of dataset, split and model_variant_id. The split names parent and low_binding refer to quantitative and weak/unresolved collections, respectively. The separate variant_id identifies the source variant.

```sh
python validate_mappings.py frozen_run paired/foldx_pairs.jsonl.gz input_audit
python collect_predictions.py corrected_runs frozen_run/data/output/analysis/retained_measurements.csv.gz corrected.csv
python score_ledger.py frozen_run/data/output corrected.csv ledger.csv.gz
```

- **Mapping:** frozen_run/data/input holds reference_contracts.json and mutation_contracts.jsonl.gz. The reference contracts must point to the trusted local PDB copies with the corresponding filled_pdb_v_region_metadata.csv files beside them. If relocating an archive, relocate the file references in the local manifest and input_audit/release_input_hashes.json together; do not change the expected digests. The population folder under data/output holds retained_records.jsonl.gz and all_record_crosswalk.csv. Compare the sequence differences with the saved donor pairs and inference instructions, including the chain, residue number, insertion code and both amino acids.
- **Corrections:** corrected_runs contains the 4ZFF run at its root and the other two runs under additional/1BJ1 and additional/7KF0. Each run needs data/input (reference and mutation contracts, reference PDB, fx.pdb, evo.pdb, jobs.json, current_source_records.jsonl.gz, foldx_pairs.jsonl.gz, production_energies.jsonl.gz) and data/output (structure_pairs.jsonl, graphs.jsonl, build.json, evo.json, dfx/dfx.csv, and the usp, diff_resolved, packppi and stab_resolved output folders). The collector checks the 1,082 corrected entries across 20 score columns. A previously verified variant_audit_and_scores.csv can stand in for corrected.csv.
- **Score tables:** in data/output/analysis, retained_measurements.csv.gz has the row key, experimental_strength and mutation_count. Each score table has those fields plus strength_score. Name it after the method in score_ledger.py with spaces replaced by underscores, followed by _paired_all.csv.gz. The crosswalk maps the row key to variant_id. Higher scores must indicate stronger predicted binding before merging. Missing non-control scores are errors. Use --primary-only for just the eight main scores.

Optional: to repeat the paired FoldX calculations on **existing** structures for one corrected run, provide its structure_pairs.jsonl with local wt_pdb and mut_pdb paths and original hashes. Use an authorized installation. The program verifies those hashes, groups chains explicitly and writes fresh pair and energy logs. It does not rebuild mutants or retrain models.

```sh
python score_pairs.py structure_pairs.jsonl /path/to/foldx new_energy_logs --workers 1
```

The primary FoldX whole-complex value is the negated BuildModel energy difference. AnalyseComplex measures interface energy. Running Stability on the saved structures is a separate comparison, not a substitute for the BuildModel output. For the corrected runs, the collector also checks score direction for USP-ddG, DiffAffinity, PackPPI and Graphinity and compares the StaB-ddG pilot with the five-seed production means. The eight primary scores come from two FoldX calculations, EvoEF2 ComputeStability and ComputeBinding, USP-ddG, DiffAffinity, PackPPI and StaB-ddG. The additional comparisons cover eight dFX combinations, two Graphinity inputs and two FoldX Stability calculations.

## 3. Evaluate predictions

Use the original [AbAgym distribution](https://github.com/3BioCompBio/AbAgym/tree/87af82ad68bb90921e15fb8b79c7bcb1d05b23d3). Set the interface path to AbAgym_data_non-redundant_interface.csv. Only the five antibody-mutated AbAgym datasets enter the distance analysis. Their published interface membership, not the chain-selection cutoff above, defines the proximal group. The other single substitutions make up the distal group.

```sh
python benchmark.py ledger.csv.gz AbAgym_data_non-redundant_interface.csv results
python verify_statistics.py ledger.csv.gz AbAgym_data_non-redundant_interface.csv results
python energy_terms.py component_audit paired dfx_exports corrected_runs term_results
```

The first command produces per-dataset tables, unweighted means and sample standard deviations, both supplementary data tables and sensitivity analyses. Spearman correlation uses average ranks for ties. Constant scores yield an undefined correlation, not zero. The receiver operating characteristic area (ROC-AUC) counts how often the quantitative record outscores a weak/unresolved record in the same system, with half credit for ties. The second command uses separate SciPy calculations to check these statistics and paired signed-rank tests. The optional third command compares the individual energy terms; it needs sample.json, raw_server_extract.json and pair_index.csv.gz in component_audit, paired energy and pair logs, and the parent_predictions.tsv and low_binding_predictions.tsv exports in dfx_exports.

## Scope and checks

This portable revision keeps the archived analysis rules and adds stricter input checks. It is not a claim that the automatic pipeline alone made all curation decisions. Validation used 28 reviewed references, 81,357 retained records, 50 offline tests and a comparison with the archived study tables. The optional FoldX scorer was checked against archived commands and output fields, not by running a new copy of FoldX. The statistical checks do not validate biological accuracy or reproduce training.

No manuscript, individual measurements, coordinates, score banks, private paths, access credentials, model weights or third-party programs are included. Downloading this repository alone is not enough to run the complete study. The original instruments, model installations and cluster submission scripts are outside this code release.
