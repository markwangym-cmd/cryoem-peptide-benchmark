#!/bin/bash
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
for m in historical MICA EModelX ModelAngelo CryoAtom; do
 src="$m.fa.gz"
 if [ "$m" = historical ]; then src=../training/historical_reference.fasta.gz; fi
 gzip -dc "$src" > "$work/$m.fa"
 mmseqs easy-search primary.fa "$work/$m.fa" "$work/$m.m8" "$work/$m.tmp" --threads 3 -a 1 --alignment-mode 3 --prefilter-mode 2 --max-seqs 50000 --format-output query,target,nident,alnlen,evalue --min-seq-id 0 -e 0.01 -s 7.5 -v 1
 cp "$work/$m.m8" "$m.m8"
done
python3 check.py
