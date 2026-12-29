"""Check MMseqs2 query,target,nident,alnlen,evalue output against the frozen identity screen."""
import csv
from pathlib import Path
base=Path(__file__).resolve().parent
expected=list(csv.DictReader(open(base.parent/'training/primary_entity_matches.tsv'),delimiter='\t'))
ids={r['query'] for r in expected}
assert len(ids)==19 and ids=={x.strip()[1:] for x in open(base/'primary.fa') if x.startswith('>')}
for db in ['historical','MICA','EModelX','CryoAtom','ModelAngelo']:
    hits={q:0 for q in ids}
    for q,t,n,k,e in csv.reader(open(base/(db+'.m8')),delimiter='\t'):
        if float(e)<=.01 and int(k)>=30:
            assert 10*int(n)<3*int(k)
            hits[q]=max(hits[q],int(n)/int(k))
    ref={r['query']:float(r['identity_pct'] or 0)/100 for r in expected if r['reference']==db}
    print(db,sum(h>0 for h in hits.values()),max(hits.values()),len(ref))
    assert all(abs(hits[q]-ref[q])<1e-6 for q in ids)
