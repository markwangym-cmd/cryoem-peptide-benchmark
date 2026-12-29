"""Score a PDB/mmCIF model against the protein component of an experimental mmCIF."""
import argparse
import csv
import json
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

from Bio.PDB import MMCIFIO
from Bio.PDB.MMCIF2Dict import MMCIF2Dict


def write_protein_reference(source, destination):
    data = MMCIF2Dict(str(source))
    proteins = {entity for entity, kind in zip(data["_entity_poly.entity_id"], data["_entity_poly.type"])
                if kind.lower().startswith("polypeptide")}
    selected = [i for i, entity in enumerate(data["_atom_site.label_entity_id"]) if entity in proteins]
    if not selected:
        raise ValueError(f"No polypeptide atom sites in {source}")
    atoms = {"data_": data["data_"]}
    for key, column in data.items():
        if key.startswith("_atom_site."):
            atoms[key] = [column[i] for i in selected]
    writer = MMCIFIO()
    writer.set_dict(atoms)
    writer.save(str(destination))
    destination.write_text("".join(line.lstrip(" \t") for line in destination.read_text().splitlines(keepends=True)))


def align(model, reference, aligner):
    output = subprocess.check_output([str(aligner), str(model), str(reference), "-mm", "1",
                                      "-ter", "1", "-het", "1", "-outfmt", "2"], text=True)
    row, = csv.DictReader(output.splitlines(), delimiter="\t")
    return row


def score(model, deposited_reference, aligner):
    with TemporaryDirectory() as temp:
        directory = Path(temp)
        reference = directory / "polypeptide.cif"
        write_protein_reference(deposited_reference, reference)
        if model.suffix.lower() in {".cif", ".mmcif"}:
            normalized = directory / "prediction.cif"
            with model.open() as source, normalized.open("w") as dest:
                dest.writelines(line.lstrip(" \t") for line in source)
            model = normalized
        match = align(model, reference, aligner)
    return dict(TM_ref=float(match["TM2"]), RMSD_aligned_A=float(match["RMSD"]),
                aligned_CA=int(match["Lali"]), model_CA=int(match["L1"]), reference_CA=int(match["L2"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", type=Path)
    parser.add_argument("deposited_reference", type=Path)
    parser.add_argument("--aligner", default="USalign", help="USalign executable")
    args = parser.parse_args()
    print(json.dumps(score(args.model, args.deposited_reference, args.aligner), indent=2))
