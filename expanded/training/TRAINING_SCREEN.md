# Sequence-identity screen for the 2026 map cohort

The 9 December 2026 screen used the complete set of public PDB entries indexed by RCSB with experimental method ELECTRON MICROSCOPY and initial release before 1 January 2026. The search returned 31,047 entries and every accession was present in the wwPDB SEQRES file. Of these, 30,825 entries contained protein. The 415,997 protein chain records yielded 44,057 different sequences after exact deduplication. Subject identifiers in the alignments refer to a representative of each identical sequence.

The historical EM archive includes many structures beyond the map sets used by the five builders. A hit to the archive triggers exclusion from this cohort even when training-set membership of that particular structure is unknown. This proxy measures similarity to available EM reference structures. Withdrawn sequences, changes to entries after training, simulated or private maps, template/MSA sources and pretraining of backbone models are outside the audit. Novelty to the archive does not establish independence from all model inputs.

| Method | EM training data reported by the authors |
|---|---|
| MICA | Of 550 Cryo2StructData maps released by April 2023, 80% were used for training and 20% for validation. [MICA paper](https://doi.org/10.1038/s42004-025-01718-5) |
| EModelX(+AF) | The 1,529 training maps were selected from maps released before May 2021. [EModelX paper, Methods](https://doi.org/10.1038/s41467-024-53116-5) |
| ModelAngelo | The 3,715 map–model pairs were drawn from EMDB maps deposited before 1 April 2022. [ModelAngelo paper, Methods](https://doi.org/10.1038/s41586-024-07215-4) |
| CryoAtom | The paper describes a training collection of 6,422 maps from before 1 April 2022, at resolutions better than 4 Å. [CryoAtom paper, Methods](https://doi.org/10.1038/s41594-025-01713-3) |
| CryoZeta | An October 2024 collection was expanded on 30 June 2025. The reported main training sets contain 13,842 and 9,685 entries for the default and Interpolate networks, respectively. The paper also lists 5,917 U-Net training maps and describes initialization from Protenix model weights. [CryoZeta preprint, Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12934688/) |

The four available method-specific author manifests were subsequently screened independently, including obsolete entries recovered from the archive. The linked audit reports counts and exact coverage per method. [Method-specific training sets](TRAINING_MANIFEST_AUDIT.md)

## Alignment definition

Each deposited protein entity was searched against all 44,057 unique historical sequences with MMseqs2 release 20-ae60e, local alignments, E-value ≤0.01, actual alignment backtraces, and a maximum of 50,000 retained targets per query. The initial pass used sensitivity 7.5. All entities of initial survivor maps were searched again with the k-mer and ungapped prefilters disabled. The two passes used independent temporary directories. Repeated query sequences were searched once per pass and their results propagated to every entry where they occur.

For a protein of at least 30 residues, one significant alignment of at least 30 alignment columns with at least 30% identical columns excludes the entire map. Dividing identical columns by aligned columns includes gaps in the denominator. The threshold used integer counts before rounding. A qualifying alignment may span only one domain. No minimum whole-query or whole-target coverage was imposed. Queries shorter than 30 residues can exclude an entry upon a qualifying identity hit; all maps containing any remaining short unresolved query are also removed. Thus a passing map had no such significant alignment and all its protein entities were at least 30 residues long. The E-value and span are part of the operational definition of a match. Unreported short, weak or suboptimal alignments can exceed 30% identity.

## Counts and evidence

The cohort queries contained 2,963 entities (1,528 unique sequences) from 1,428 accession candidates. The initial search retained 112 entries. Prefilter-free verification of their 126 protein entities removed 9RQL and 9RQN and retained 110 candidate entries. These 110 entries precede experimental-map checks and reduction of repeated map families. They do not represent 110 independently benchmarked structures.

The locked 15-map panel contains 18 protein entities. Seven entities had a significant alignment meeting the span requirement, with a maximum observed identity of 29.3367%. The remaining eleven entities had no reported alignment meeting those criteria. Results by entity are in panel_maximum_observed.tsv.

The pilot structures were screened separately. 9UBC's enzyme matched chain A of 9IY3 at 196/196 identities. 9WFO's enzyme matched chain A of 9L20 at 696/696 identities, and its propeptide matched chain B of 9L21 at 17/17 identities. Both pilot structures were excluded by the historical-archive criterion. The individual public archive hits do not establish that the exact chains were present in the builders' training sets.

The *_chains.tsv files record the highest-bit-score exclusion witness for every entity that failed. The *_maximum_observed.tsv files give the highest observed identity among reported significant alignments meeting the span requirement, even if it falls below 30%. Empty identity and subject fields indicate no reported alignment meeting the specified E-value and span. The final historical screen is in verified_pass_ids.txt. The initial query identifiers and exact input sequence files are archived to distinguish changes in the source databases from changes in the procedure.

## Reproduction

Install MMseqs2 release 20-ae60e on PATH. Run from this directory. cohort/candidate_entities.fasta is relative to the adjacent revision directory.

```sh
mkdir -p cache
gzip -dc historical_reference.fasta.gz > cache/pre2026_em.fasta
python3 screen.py --query ../cohort/candidate_entities.fasta --label candidate
python3 screen.py --query historical_shortlist.fasta --label verified --exhaustive
python3 screen.py --query pilot_entities.fasta --label pilot --exhaustive
```

The frozen target FASTA SHA-256, source file checksums, number of sequences, and RCSB query are provided in reference_summary.json and archive_query.json. archive_ids.txt contains the retrieval result. To rebuild from current upstream resources, run the preparation command in a clean copy of the directory and compare the resulting checksums.

```sh
python3 screen.py --prepare
```

[RCSB Search API](https://search.rcsb.org/) · [wwPDB SEQRES download](https://files.wwpdb.org/pub/pdb/derived_data/pdb_seqres.txt.gz) · [MMseqs2 release 20-ae60e](https://github.com/soedinglab/MMseqs2/releases/tag/20-ae60e)
