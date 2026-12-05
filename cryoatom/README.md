# Reproduce the CryoAtom arm

The [authors' download page](https://yanglab.qd.sdu.edu.cn/CryoAtom/) identifies the [paper version](https://yanglab.qd.sdu.edu.cn/CryoAtom/download/CryFold_v1.0.zip) used here. It is labeled CryFold inside the archive. The peer-reviewed [CryoAtom paper](https://doi.org/10.1038/s41594-025-01713-3) was published online November 14, 2025. The [MICA paper](https://doi.org/10.1038/s42004-025-01718-5) was published October 31, 2025. This comparison uses journal publication dates.

## Model inputs and builds

Both cases used the unmodified primary map and two FASTA records distributed in the [experimental test dataset](https://doi.org/10.5281/zenodo.24851678). Neither experimental coordinates nor predicted structure templates enter the CryoAtom build. The published test archive remains version 1.0.0.

The runs used macOS arm64, five PyTorch CPU threads, Python 3.11.15, torch 2.9.1, fair-esm 1.0.3 and pyhmmer 0.10.15. The coordinate scorer environment is pinned at the repository root. The CPU wrapper sets the U-Net inference batch to one, bounds working memory for 3D convolutions, and fixes the NumPy and PyTorch seeds at 42. The 9UBC run used fair-esm's standard checkpoint loader. The 9WFO run and the wrapper load the same official ESM2 parameters from a memory-mapped local file. All three neural building rounds, the default confidence threshold, and the default crop length are retained. Floating-point differences can occur between backends. The authors' original installation instructions are included in the source archive.

| Download | SHA-256 |
| --- | --- |
| Paper source archive | `c03aa70165e70a5d2ec1231fc4a89d26752f6c05f2233203bc61508ae50645b1` |
| [Authors' model checkpoints](https://yanglab.qd.sdu.edu.cn/CryFold/download/checkpoint.zip) | `1a88084c169150bc2a0ad85475bdcae4303a28936e32548a9cd5ba08afa48454` |

Unzip the paper source, then unzip the checkpoint archive inside its outer CryFold directory. Place the [official ESM2 checkpoint](https://dl.fbaipublicfiles.com/fair-esm/models/esm2_t33_650M_UR50D.pt) and [contact regression parameters](https://dl.fbaipublicfiles.com/fair-esm/regression/esm2_t33_650M_UR50D-contact-regression.pt) in CACHE/hub/checkpoints. Use a Python environment containing the upstream inference dependencies and the indicated PyTorch version. From the repository root, for example:

```sh
python cryoatom/run_cpu.py --source CryFold --cache CACHE \
  --map inputs/9UBC/emd_64004.map --fasta inputs/9UBC/9UBC.fasta --output runs/9UBC
python cryoatom/run_cpu.py --source CryFold --cache CACHE \
  --map inputs/9WFO/emd_65933.map --fasta inputs/9WFO/9WFO.fasta --output runs/9WFO
```

The main comparison uses the program's final sequence-pruned CIF named after the output directory. The raw CIF is evaluated separately before refinement to check whether postprocessing changes the measured peptide coverage. Five Phenix real-space refinement cycles use the resolution of each map and the same parameter file as the other methods.

## Direct AF3 refinement control

For 9WFO, both chains of the top-ranked joint AF3 model were placed using the rigid transform previously obtained by docking the enzyme alone. Full-atom side chains were retained. Every transformed backbone atom was within 0.001 Å of the previously saved docked backbone. With no intervening MICA build, the full docked model was refined against the same map using the same Phenix parameters. The AF3 model supplied the peptide in this control. Its scores quantify pose retention.
