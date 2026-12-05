"""Compare each predicted chain with the reference in the original map frame."""
import argparse
import json
from pathlib import Path

import numpy as np
from Bio.Data.PDBData import protein_letters_3to1_extended
from Bio.PDB import MMCIFParser, PDBParser
from scipy.spatial.distance import cdist


def ca_chains(path):
    parser = MMCIFParser(QUIET=True) if path.suffix.lower() in {".cif", ".mmcif"} else PDBParser(QUIET=True)
    model = next(parser.get_structure("structure", path).get_models())
    chains = {}
    for chain in model:
        rows = []
        for residue in chain:
            name = residue.get_resname()
            aa = {"ALY": "K", "UNK": "X"}.get(name, protein_letters_3to1_extended.get(name))
            if aa and "CA" in residue:
                rows.append((aa, str(residue.id[1]) + residue.id[2].strip(), residue["CA"].coord))
        if rows:
            chains[chain.id] = rows
    return chains


def match(ref, query, require_same_aa, cutoff):
    distances = cdist([r[2] for r in ref], [q[2] for q in query])
    # Order-preserving one-to-one alignment. Among maximum-count solutions
    # choose the one with minimum sum of squared distances.
    n, m = distances.shape
    states = [[(0, 0.0, ())] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            candidates = [states[i - 1][j], states[i][j - 1]]
            dist = distances[i - 1, j - 1]
            if dist <= cutoff and (not require_same_aa or ref[i - 1][0] == query[j - 1][0]):
                count, neg_sum_sq, pairs = states[i - 1][j - 1]
                candidates.append((count + 1, neg_sum_sq - dist ** 2, pairs + ((i - 1, j - 1),)))
            states[i][j] = max(candidates, key=lambda state: state[:2])
    count, neg_sum_sq, pairs = states[n][m]
    return {
        "count": count,
        "rmsd_A": round(float(np.sqrt(-neg_sum_sq / count)), 3) if count else None,
        "pairs": [{"ref": ref[i][0] + ref[i][1], "pred": query[j][0] + query[j][1],
                   "distance_A": round(float(distances[i, j]), 3)} for i, j in pairs],
    }


def score(reference, prediction, peptide_chain, cutoff=3.0):
    if not np.isfinite(cutoff) or cutoff <= 0:
        raise ValueError("Cutoff must be finite and positive")
    refs = ca_chains(reference)
    if peptide_chain not in refs:
        raise ValueError(f"Unknown reference peptide chain {peptide_chain!r}; found {list(refs)}")
    peptide = refs[peptide_chain]
    models = ca_chains(prediction)
    if not models:
        raise ValueError("No protein C-alpha atoms found in the model")
    chains = {}
    for chain, residues in models.items():
        chains[chain] = {
            "length": len(residues),
            "geometry": match(peptide, residues, False, cutoff),
            "identity_geometry": match(peptide, residues, True, cutoff),
        }
    return {"reference_peptide_length": len(peptide), "cutoff_A": cutoff, "chains": chains}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("reference", type=Path)
    cli.add_argument("prediction", type=Path)
    cli.add_argument("--peptide-chain", required=True, help="Author chain ID in the reference")
    cli.add_argument("--cutoff", type=float, default=3.0, help="Inclusive C-alpha distance (Angstrom)")
    args = cli.parse_args()
    print(json.dumps(score(args.reference, args.prediction, args.peptide_chain, args.cutoff), indent=2))
