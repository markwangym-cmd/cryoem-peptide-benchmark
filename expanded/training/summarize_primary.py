"""Combine the initial and reserve sequence-screen results for the primary cohort."""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
COHORT = HERE.parent / "cohort"
SOURCES = ("historical", "MICA", "EModelX", "CryoAtom", "ModelAngelo")


def read(path):
    with path.open() as file:
        return list(csv.DictReader(file, delimiter="\t"))


def main():
    entities = [entity for row in read(COHORT / "analysis_manifest.tsv") if row["analysis"] == "primary"
                for entity in row["entities"].split(",")]
    if len(entities) != len(set(entities)) or len(entities) != 19:
        raise ValueError("Expected 19 unique protein entities in the primary manifest")
    rows = {}

    def add(source, entity, hit, count, span, reported, evalue):
        if entity not in entities:
            return
        pair = (source, entity)
        if pair in rows:
            raise ValueError(f"Duplicate result for {pair}")
        if hit:
            if int(span) < 30 or float(evalue) > 0.01 or 100 * int(count) >= 30 * int(span):
                raise ValueError(f"Invalid retained hit for {pair}")
            if abs(100 * int(count) / int(span) - float(reported)) > 0.0001:
                raise ValueError(f"Identity does not reproduce for {pair}")
        elif any([count, span, reported, evalue]):
            raise ValueError(f"Missing subject identifier for {pair}")
        rows[pair] = (source, entity, hit, count, span, reported, evalue)

    for record in read(HERE / "panel_maximum_observed.tsv"):
        add("historical", record["entity"], record["subject"], record["identical_columns"],
            record["alignment_columns"], record["identity_pct"], record["evalue"])
    for record in read(HERE / "author_sources/panel_vs_authors.tsv"):
        add(record["method"], record["query"], record["subject"], record["identities"],
            record["columns"], record["identity_pct"], record["evalue"])
    for record in read(COHORT / "reserve_identity.tsv"):
        add(record["reference"], record["query"], record["subject"], record["identities"],
            record["columns"], record["identity_pct"], record["evalue"])
    if set(rows) != {(source, entity) for source in SOURCES for entity in entities}:
        raise ValueError("Missing or unexpected screening records")
    with (HERE / "primary_entity_matches.tsv").open("w") as file:
        writer = csv.writer(file, delimiter="\t", lineterminator="\n")
        writer.writerow(["reference", "query", "subject", "identities", "columns", "identity_pct", "evalue"])
        for source in SOURCES:
            writer.writerows(rows[source, entity] for entity in entities)
    for source in SOURCES:
        values = [float(row[5]) for (s, _), row in rows.items() if s == source and row[2]]
        print(f"{source}: {len(values)}/{len(entities)} qualifying hits, maximum {max(values):.4f}%")


if __name__ == "__main__":
    main()
