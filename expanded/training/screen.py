"""Create an identity screen against public pre-2026 EM coordinate sequences."""

import argparse
import csv
import gzip
import hashlib
import json
import shutil
import subprocess
import urllib.parse
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / "cache"
DB = CACHE / "pre2026_em.fasta"
MMSEQS = CACHE / "mmseqs/bin/mmseqs"
COLUMNS = "query,target,nident,alnlen,evalue,bits,qcov,tcov,qlen,tlen"


def fasta(lines):
    header, seq = None, []
    for row in lines:
        if row.startswith(">"):
            if header is not None:
                yield header, "".join(seq)
            header, seq = row[1:].strip(), []
        else:
            seq.append(row.strip())
    if header is not None:
        yield header, "".join(seq)


def prepare():
    CACHE.mkdir(exist_ok=True)
    query = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {"attribute": attr, "operator": op, "value": val},
                }
                for attr, op, val in [
                    ("exptl.method", "exact_match", "ELECTRON MICROSCOPY"),
                    ("rcsb_accession_info.initial_release_date", "less", "2026-01-01"),
                ]
            ],
        },
        "return_type": "entry",
        "request_options": {"return_all_hits": True},
    }
    ids_file = CACHE / "archive_ids.txt"
    if not ids_file.exists():
        endpoint = (
            "https://search.rcsb.org/rcsbsearch/v2/query?"
            + urllib.parse.urlencode({"json": json.dumps(query)})
        )
        result = json.loads(
            subprocess.check_output(["curl", "-fsSL", "--retry", "3", endpoint])
        )
        assert result["total_count"] == len(result["result_set"])
        ids_file.write_text(
            "".join(r["identifier"] + "\n" for r in result["result_set"])
        )
    (CACHE / "archive_query.json").write_text(json.dumps(query, indent=2))
    seqfile = CACHE / "pdb_seqres.txt.gz"
    if not seqfile.exists():
        partial = seqfile.with_suffix(".part")
        subprocess.run(
            [
                "curl",
                "-fsSL",
                "--retry",
                "3",
                "https://files.wwpdb.org/pub/pdb/derived_data/pdb_seqres.txt.gz",
                "-o",
                partial,
            ],
            check=True,
        )
        partial.replace(seqfile)
    ids = set(ids_file.read_text().splitlines())
    unique, protein, seen, n = {}, set(), set(), 0
    with gzip.open(seqfile, "rt") as inp, DB.open("w") as out:
        for header, s in fasta(inp):
            chain = header.split()[0]
            accession = chain.split("_")[0].upper()
            if accession not in ids:
                continue
            seen.add(accession)
            if " mol:protein " not in header:
                continue
            n += 1
            protein.add(accession)
            if s not in unique:
                unique[s] = chain
                out.write(">" + chain + "\n" + s + "\n")

    def digest(path):
        return hashlib.sha256(path.read_bytes()).hexdigest()

    summary = dict(
        em_entries=len(ids),
        represented_entries=len(seen),
        entries_with_proteins=len(protein),
        protein_chain_records=n,
        unique_protein_sequences=len(unique),
        missing_ids=sorted(ids - seen),
        id_file_sha256=digest(ids_file),
        seqres_gz_sha256=digest(seqfile),
        target_fasta_sha256=digest(DB),
    )
    (ROOT / "reference_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(
        {
            k: v
            for k, v in summary.items()
            if not k.endswith("sha256") and k != "missing_ids"
        },
        flush=True,
    )


def search(query, label, exhaustive=False):
    if not DB.exists():
        prepare()
    with query.open() as inp:
        records = {k.split()[0]: s for k, s in fasta(inp)}
    aliases = {}
    for name, seq in records.items():
        aliases.setdefault(seq, []).append(name)
    unique = CACHE / (label + ".queries.fasta")
    unique.write_text(
        "".join(">" + names[0] + "\n" + seq + "\n" for seq, names in aliases.items())
    )
    hits = CACHE / (label + ".m8")
    binary = shutil.which("mmseqs") or str(MMSEQS)
    cmd = [
        binary,
        "easy-search",
        str(unique),
        str(DB),
        str(hits),
        str(CACHE / (label + ".tmp")),
        "--threads",
        "6",
        "-a",
        "1",
        "--alignment-mode",
        "3",
        "--max-seqs",
        "50000",
        "--format-output",
        COLUMNS,
        "--min-seq-id",
        "0",
        "-e",
        "0.01",
        "-s",
        "7.5",
        "-v",
        "1",
    ]
    if exhaustive:
        cmd.extend(["--prefilter-mode", "2"])
    with (CACHE / (label + ".log")).open("w") as log:
        subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
    write_chain_results(records, aliases, hits, label)


def write_chain_results(records, aliases, hits, label):
    matches = {}
    highest = {}
    with hits.open() as stream:
        for row in csv.DictReader(
            stream, fieldnames=COLUMNS.split(","), delimiter="\t"
        ):
            ident, alen = int(row["nident"]), int(row["alnlen"])
            if alen < 30 and int(row["qlen"]) >= 30:
                continue
            q = row["query"]
            rank = (ident / alen, float(row["bits"]))
            if q not in highest or rank > highest[q][0]:
                highest[q] = (rank, row)
            if ident * 100 < 30 * alen:
                continue
            q = row["query"]
            if q not in matches or float(row["bits"]) > float(matches[q]["bits"]):
                matches[q] = row
    fieldnames = [
        "pdb",
        "entity",
        "length",
        "status",
        "target",
        "percent_identity",
        "alignment_columns",
        "query_coverage",
        "target_coverage",
        "evalue",
    ]
    entry = {}
    with (ROOT / (label + "_chains.tsv")).open("w") as stream:
        wr = csv.DictWriter(stream, delimiter="\t", fieldnames=fieldnames)
        wr.writeheader()
        for seq, names in aliases.items():
            hit = matches.get(names[0], {})
            status = (
                "historical_hit"
                if hit
                else "short_unresolved" if len(seq) < 30 else "no_qualifying_hit"
            )
            pid = 100 * int(hit["nident"]) / int(hit["alnlen"]) if hit else None
            for name in names:
                pdb = name.split("_")[0].upper()
                entry.setdefault(pdb, []).append(status)
                wr.writerow(
                    dict(
                        pdb=pdb,
                        entity=name,
                        length=len(seq),
                        status=status,
                        target=hit.get("target", ""),
                        percent_identity=f"{pid:.4f}" if hit else "",
                        alignment_columns=hit.get("alnlen", ""),
                        query_coverage=hit.get("qcov", ""),
                        target_coverage=hit.get("tcov", ""),
                        evalue=hit.get("evalue", ""),
                    )
                )
    with (ROOT / (label + "_maximum_observed.tsv")).open("w") as stream:
        wr = csv.writer(stream, delimiter="\t")
        wr.writerow(
            [
                "entity",
                "subject",
                "identical_columns",
                "alignment_columns",
                "identity_pct",
                "query_coverage",
                "evalue",
            ]
        )
        for seq, names in aliases.items():
            record = highest.get(names[0])
            for name in names:
                if record:
                    ratio, row = record
                    wr.writerow(
                        [
                            name,
                            row["target"],
                            row["nident"],
                            row["alnlen"],
                            f"{ratio[0]*100:.4f}",
                            row["qcov"],
                            row["evalue"],
                        ]
                    )
                else:
                    wr.writerow([name, "", "", "", "", "", ""])
    passids = {p for p, v in entry.items() if set(v) == {"no_qualifying_hit"}}
    (ROOT / (label + "_pass_ids.txt")).write_text(
        "".join(k + "\n" for k in sorted(passids))
    )
    print(
        f"{len(records)} chains, {len(aliases)} distinct sequences, {len(entry)} entries, {len(passids)} without qualifying hit/short chain.",
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--prepare", action="store_true")
    p.add_argument("--query", type=Path)
    p.add_argument("--label", default="candidate")
    p.add_argument("--exhaustive", action="store_true")
    opts = p.parse_args()
    if opts.prepare:
        prepare()
    if opts.query:
        search(opts.query, opts.label, opts.exhaustive)
