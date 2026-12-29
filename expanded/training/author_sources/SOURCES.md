# Provenance of the four accession manifests

| Local file | Original source |
|---|---|
| MICA_train_validation.tsv | [MICA Supplementary Information, Table S6](https://pmc-oa-opendata.s3.amazonaws.com/PMC12579259.1/42004_2025_1718_MOESM2_ESM.pdf). Extract the initial EMDB number and four-character PDB identifier from each row between the headings Supplementary Table S6 and S7. The table yields 550 rows. |
| EModelX_train.csv | [Figshare download of Supplementary Data 2](https://ndownloader.figshare.com/files/45037141). The pdbid column identifies the training structures. |
| CryoAtom_train.lst | [CryoAtom author's training manifest](https://yanglab.qd.sdu.edu.cn/CryoAtom/benchmark/train_datasets.lst). The second column contains the PDB identifier. |
| ModelAngelo_train.txt | [Author attachment](https://github.com/user-attachments/files/16273768/model_angelo_train_pdbs.txt) linked from [the release comment](https://github.com/3dem/model-angelo/issues/105). One PDB identifier per line. |

The coverage and per-entity alignment results were calculated with audit_named_sets.py. Source data were retrieved on 9 December 2026. The filename SHA256SUMS records the bytes used for the four lists.
