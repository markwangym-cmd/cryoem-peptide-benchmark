"""Compare normalized map-level scores with exact paired sign tests and Holm correction."""
import argparse
import csv
import json
import math
import sys
from decimal import Decimal
from itertools import combinations
from pathlib import Path
from statistics import median


def sign_p(wins, losses):
    n = wins + losses
    tail = sum(math.comb(n, k) for k in range(min(wins, losses) + 1))
    return min(1.0, 2 * tail / 2 ** n)


def compare(records, expected, methods):
    if not expected or len(set(expected)) != len(expected):
        raise ValueError("Supply distinct map IDs in the prespecified cohort")
    if len(set(methods)) != len(methods) or len(methods) < 2:
        raise ValueError("Supply at least two distinct methods")
    scores = {sample: {} for sample in expected}
    for record in records:
        method = record["method"]
        if record["stage"] != "after" or method not in methods:
            continue
        sample = record["sample"]
        by_method = scores[sample]
        if method in by_method:
            raise ValueError(f"Duplicate score for {sample} and {method}")
        value = Decimal(str(record["TM_ref"]))
        if not value.is_finite() or not 0 <= value <= 1:
            raise ValueError(f"Expected a normalized TM-score for {sample}, {method}")
        by_method[method] = value
    if any(set(row) != set(methods) for row in scores.values()):
        raise ValueError("Incomplete map-by-method matrix")
    results = []
    for a, b in combinations(methods, 2):
        differences = [s[a] - s[b] for s in scores.values()]
        wins = sum(d > 0 for d in differences)
        losses = sum(d < 0 for d in differences)
        results.append(dict(method_a=a, method_b=b, n_maps=len(scores),
                            a_wins=wins, b_wins=losses, ties=len(scores)-wins-losses,
                            median_delta_a_minus_b=median(differences),
                            p_two_sided=sign_p(wins, losses)))
    running_max = 0.0
    for i, row in enumerate(sorted(results, key=lambda r: r["p_two_sided"])):
        running_max = max(running_max, min(1.0, (len(results) - i) * row["p_two_sided"]))
        row["p_holm"] = running_max
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scores", type=Path)
    parser.add_argument("--methods", required=True, nargs="+")
    parser.add_argument("--cohort", required=True, type=Path, help="One expected sample ID per line")
    args = parser.parse_args()
    records = json.loads(args.scores.read_text())
    results = compare(records, args.cohort.read_text().split(), args.methods)
    writer = csv.DictWriter(sys.stdout, fieldnames=results[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(results)
