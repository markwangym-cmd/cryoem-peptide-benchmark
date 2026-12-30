# Sequence-controlled comparison of five cryo-EM builders

This analysis compares MICA, EModelX(+AF), ModelAngelo, CryoAtom and the hosted CryoZeta service on 15 paired EMDB/PDB targets released in 2026. The primary metric is the post-refinement whole-complex TM-score normalized by the reference polypeptide length. Each method received the map and deposited protein sequences. MICA and EModelX(+AF) additionally shared historical AlphaFold DB templates. CryoZeta contributes its official highest-ranked full-complex prediction. Phenix refinement used five cycles at the deposited resolution for each map.

The primary panel includes 32PZ. The separate, incomplete sensitivity set includes the original 10EQ target, whose canonical template omits Tyr375. See [the analysis manifest](cohort/analysis_manifest.tsv), [training-list audit](training/TRAINING_MANIFEST_AUDIT.md) and [reserve screening results](cohort/reserve_identity.tsv). The earlier 9UBC and 9WFO short-peptide study is retained at the repository root.

The experimental inputs include the maps, experimental coordinates, sequences, source credits and checksums for all 16 accessions. [Zenodo dataset](https://doi.org/10.5281/zenodo.25765054) · [Single ZIP mirror](https://github.com/markwangym-cmd/cryoem-peptide-benchmark/releases/tag/panel-15-v1)

Archive SHA-256: `03dd7a2ce4bcbbf3bf0d531855b46ec232e9a9a28efe2a3ea21989128ed19497`

## Reproduce the tests

Run from the expanded directory with Python 3.11 or newer. All ten contrasts use a two-sided exact paired sign test and Holm adjustment. The program checks the map-by-method matrix before calculating the tests.

```sh
python3 statistics/compare_maps.py statistics/primary_scores.json --cohort statistics/primary_ids.txt --methods MICA 'EModelX(+AF)' ModelAngelo CryoAtom CryoZeta
```

The output can be checked against [the primary comparisons](statistics/panel_inference.json). For the 16-map sensitivity analysis, use `statistics/panel_scores.json` and `statistics/all_ids.txt` once all five sensitivity scores are available. Tables include [map-level TM-scores](statistics/panel_coverage.tsv), [paired effect sizes](statistics/panel_inference.json), and [coordinate-based checks, RMSD and map correlation](statistics/refinement_audit.tsv).

## Score an atomic model

Extract the Zenodo archive into a working directory. Use the output of a builder in the original map frame. For the common refinement, run Phenix 2.2.1-6174 with the deposited map, the reported resolution from the manifest and the [five-cycle parameter file](../refinement.eff). For example, from the expanded directory with a 9Y6N model and the archive extracted there:

```sh
phenix.real_space_refine prediction.pdb inputs/9Y6N/emd_72623.map ../refinement.eff resolution=2.68
python3 -m pip install biopython
python3 statistics/score_coordinates.py prediction_real_space_refined_000.cif inputs/9Y6N/9Y6N.cif
```

Place [US-align, revision 23f14ff](https://github.com/pylelab/USalign/tree/23f14ffcf8647f2dc1c0e01043db3a7f3a661c28) on the executable path or pass `--aligner /path/to/USalign`. The scorer retains polypeptide atom sites in the experimental reference, requests multichain alignment and reports the TM-score normalized by the experimental reference length. Its RMSD is calculated over aligned residues. The raw and refined model hashes in the audit identify exactly which coordinates were scored.

Codex assisted with dataset selection, software execution, scoring, and report preparation.

## Primary results and identity verification

[Read the three-page report](CryoEM_15_maps.pdf). CryoZeta had the highest mean TM-score (0.9920), followed by MICA (0.9004) and EModelX(+AF) (0.8925). Six of ten Holm-adjusted comparisons were significant. On 9XXE, MICA used 13 of 14 docked domains after three unsuccessful attempts to place the last domain. The full reference was retained. See [the scoring record](statistics/yale_inference.json). The 10EQ sensitivity run is incomplete and is excluded from these results.

The final cohort is defined by the primary rows in analysis_manifest.tsv. The original panel.tsv predates the substitution of 32PZ for 10EQ. Use `python3 recheck/check.py` to verify all 95 entity-by-reference comparisons, or `bash recheck/run.sh` with MMseqs2 20-ae60e on PATH to repeat the searches. The historical archive serves as a proxy for CryoZeta. No qualifying alignment reached 30% identity. The test concerns identity under the specified span and E-value filters, with incomplete coverage of some training pools.

### Exploratory sensitivity analysis

Run `python3 statistics/sensitivity.py` to repeat all ten contrasts without 9XXE, the partial docking case. [Results](statistics/no_9XXE.json) use a separate Holm correction and are exploratory. The 15-map analysis remains primary. The first verified 29KM MICA score (0.7034) was retained. A duplicate full run gave 0.7035.

### Individual test inputs

[Download links and verified SHA-256 checksums](cohort/input_checksums.tsv) cover all 48 files in the archive. Select rows labeled primary for the 15-map comparison. EMDB map links point to gzip-compressed files. Verify the SHA-256 after decompression. Checksums refer to the December 2026 snapshot, as archive metadata may change.
