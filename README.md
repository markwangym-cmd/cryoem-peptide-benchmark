# Short-peptide recovery from full cryo-EM maps

The [Expanded five-method benchmark](expanded/README.md) reports the 15-map comparison, paired statistical tests and experimental dataset.

A two-case full-map benchmark of MICA, EModelX(+AF), ModelAngelo and the CryoAtom paper release. The deposited experimental coordinates serve as references. Both cases were released in 2026. After refinement at the 3 Å threshold, ModelAngelo recovered 13 consecutive factor IX propeptide residues on its own chain in 9WFO. CryoAtom recovered 12 consecutive residues on a 14-residue chain. Its Arg43 distance increased from 2.96 to 3.11 Å during refinement. All four methods scored 0/15 on the 9UBC lasso peptide.

## Reproduce the reported peptide counts

Run the following from the repository root. The first command checks all 66 counts for the 22 model stages at 2, 3 and 4 Å using only the Python standard library.

```sh
python3 audit_counts.py
```

The underlying table, `pair_distances.csv`, contains every reference peptide–model Cα pair within 4 Å, including amino-acid mismatches. Indices are zero-based within each chain. Rows are absent when no atom pair is close enough. The audit selects same-amino-acid pairs and independently finds the longest order-preserving one-to-one match on a single chain. The original coordinate scorer additionally minimizes squared distances among equal-count solutions. See `chain_scores.json` for individual matched residues and distances, and `cutoff_sensitivity.csv` for the counts.

## Score a coordinate model

Use Python 3.11 and supply a prediction in the experimental map frame. The declared cutoff is inclusive. The scorer reads the first coordinate model and author chain IDs. 9UBC uses chain C and 9WFO chain B. Acetyllysine is scored as lysine.

```sh
python3.11 -m venv .venv
. .venv/bin/activate
pip install -r requirements.txt
curl -fL https://files.rcsb.org/download/9WFO.cif -o 9WFO.cif
python score_peptide.py 9WFO.cif 9WFO.cif --peptide-chain B
```

The self-comparison gives 17/17 on reference chain B. Replace the second file with a PDB or mmCIF prediction. Read each chain's identity-and-geometry score alongside its residue assignments before calling a peptide built. `verify_runs.py INPUTS MODELS` checks file hashes and recomputes the 22 stage counts from original run coordinates when these are available. The archive layout and hashes appear in `runs.csv`. The public distance audit works independently of access to those model files.

Run `python -m unittest -v test_score_peptide` in the scorer environment for controls on the inclusive distance boundary, residue identity, residue reuse, sequence order and coordinate frame.

## Test data

Download the exact experimental inputs used in these runs from [Zenodo, version 1.0.0](https://doi.org/10.5281/zenodo.24851678).

| Reference | Full map | Resolution | Resolved enzyme + peptide Cα |
| --- | --- | --- | --- |
| [9UBC](https://www.rcsb.org/structure/9UBC) | [EMD-64004](https://www.ebi.ac.uk/emdb/EMD-64004) | 3.43 Å | 189 + 15 |
| [9WFO](https://www.rcsb.org/structure/9WFO) | [EMD-65933](https://www.ebi.ac.uk/emdb/EMD-65933) | 3.31 Å | 645 + 17 |

`test_data.csv` supplies the sources and hashes for the benchmark snapshots of experimental coordinates, sequences and uncompressed density maps. Decompress EMDB's .gz files before comparing hashes. Repository files contain evaluation code and numerical results. The original data depositors are credited at the linked accessions.

## Modeling and evaluation

1. Supply the full map and deposited sequences. MICA and EModelX(+AF) shared independently predicted AlphaFold Server monomers on 9UBC. For 9WFO they shared AlphaFold DB v6 fragments from P38435 residues 32–727 and P00740 residues 29–45. ModelAngelo and CryoAtom took sequences and density. Local CPU adaptations were used on macOS.
2. For baseline MICA, segment and dock template domains before model building. On 9WFO, segmentation zeroed the occupancies of the unassigned peptide backbone. Its 68 source occupancies were restored to 1.00 before docking, preserving coordinates. For the separate joint-AF3 control, fit the enzyme to the map and apply its rigid transform to both chains of the top-ranked joint prediction. Only the template peptide is scored at docking.
3. Score the builders' full-atom outputs before and after five cycles of Phenix real-space refinement (2.2.1-6174). Use the per-map resolution and the included parameter file. Example invocations for a model in the map frame appear below. For a whitespace-indented mmCIF, strip line-leading whitespace on the US-align input copy as in the benchmark.
4. Use US-align multimer mode with the model first and reference second. TM2 is normalized to resolved reference length. RMSD is calculated over aligned Cα atoms. CC_mask measures model correlation to the density used for building. `baseline_scores.json` contains these metrics, chain lengths and per-chain counts for all 16 baseline stages. The peptide evaluator works in the original frame without fitting and counts resolved Cα positions only.

```sh
phenix.real_space_refine model.pdb emd_65933.map refinement.eff resolution=3.31
USalign model.pdb 9WFO.cif -mm 1 -ter 1 -het 1 -outfmt 2
phenix.chain_comparison 9WFO.cif model.pdb comparison.max_dist=3 crystal_info.use_crystal_symmetry=False
```

Software snapshots: [MICA](https://github.com/jianlin-cheng/MICA/tree/726d1bb14be04887a43b7f5aefcff0d843761d01), [EModelX](https://github.com/biomed-AI/EModelX/tree/53713cf820d10d78b1ca6669ef197850cf907843), [ModelAngelo](https://github.com/3dem/model-angelo/tree/994945bdfa6e5368e0d62349a47792f4864eebc3). US-align commit 23f14ffcf8647f2dc1c0e01043db3a7f3a661c28. The [CryoAtom protocol](cryoatom/README.md) documents the paper archive, weights and CPU settings. The project used Codex assistance for running software, preparing code, evaluating results and writing documentation.

## Additional controls

For 9WFO, the joint AF3 complex was refined directly in the docked pose, preserving its peptide chain. The same 16 of 17 peptide residues matched within 3 Å before and after direct refinement. RMSD over all 17 sites fell from 1.80 to 1.57 Å. The parallel path through MICA lost the peptide before Phenix refinement. Both final matches on that path were enzyme residues. See `direct_refinement_scores.json` and `chain_scores.json` for chains, coordinate-based metrics, and matched pairs.

`cryoatom_pruning.json` compares raw and pruned CryoAtom outputs before refinement. On 9UBC, two separate raw fragments matched one residue each and the pruned score was 0/15. On 9WFO, both versions reached 13/17.
