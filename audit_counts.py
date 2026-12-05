"""Verify all reported cutoff counts using the public distance table (standard library)."""
import csv
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def ordered_count(pairs):
    # Each path must increase strictly along both chains, preventing residue reuse.
    ordered = sorted(pairs)
    lengths = []
    for k, (i, j) in enumerate(ordered):
        predecessors = (lengths[h] for h, (u, v) in enumerate(ordered[:k]) if u < i and v < j)
        lengths.append(1 + max(predecessors, default=0))
    return max(lengths, default=0)


def main():
    nearby = defaultdict(list)
    with (ROOT / "pair_distances.csv").open() as f:
        for row in csv.DictReader(f):
            key = (row["sample"], row["method"], row["stage"])
            if row["ref_residue"][0] == row["model_residue"][0]:
                nearby[key].append(row)
    checked = 0
    with (ROOT / "cutoff_sensitivity.csv").open() as f:
        for row in csv.DictReader(f):
            key = (row["sample"], row["method"], row["stage"])
            by_chain = defaultdict(list)
            for pair in nearby[key]:
                if float(pair["distance_A"]) <= float(row["cutoff_A"]):
                    by_chain[pair["chain"]].append((int(pair["ref_index"]), int(pair["model_index"])))
            count = max((ordered_count(pairs) for pairs in by_chain.values()), default=0)
            if count != int(row["best_hits"]):
                raise ValueError(f"Score mismatch for {row}")
            checked += 1
    print(f"Verified {checked} stage/cutoff counts from residue-pair distances.")


if __name__ == "__main__":
    main()
