"""Rescore archived model coordinates and check them against benchmark targets."""
import argparse
import csv
import hashlib
from pathlib import Path

from score_peptide import score


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify(inputs, models, manifest):
    with manifest.open() as stream:
        for row in csv.DictReader(stream):
            case = row["sample"]
            reference = inputs / case / f"{case}.cif"
            prediction = models / row["model"]
            for path, field in [(reference, "ref_sha256"), (prediction, "model_sha256")]:
                if sha256(path) != row[field]:
                    raise ValueError(f"Changed input: {path}")
            result = score(reference, prediction, row["peptide_chain"])
            hit = max(chain["identity_geometry"]["count"] for chain in result["chains"].values())
            if hit != int(row["hits"]) or result["reference_peptide_length"] != int(row["length"]):
                raise ValueError(f"Score mismatch for {prediction}")
            print(case, row["method"], row["stage"], f"{hit}/{row['length']}")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("inputs", type=Path, help="Unpacked experimental test data")
    cli.add_argument("models", type=Path, help="Unpacked run coordinates")
    args = cli.parse_args()
    verify(args.inputs, args.models, Path(__file__).with_name("runs.csv"))
