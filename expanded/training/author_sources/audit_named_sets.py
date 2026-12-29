"""Verify paper training accession lists and screen the locked panel against each."""
import csv,gzip,re,shutil,subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
HERE=Path(__file__).resolve().parent
training=HERE.parent
cache=HERE/'cache';cache.mkdir(exist_ok=True)
archive=set((training/'archive_ids.txt').read_text().split())
pdbs={'MICA': {r['pdb'] for r in csv.DictReader((HERE/'MICA_train_validation.tsv').open(),delimiter='\t')},'EModelX':{r['pdbid'].upper() for r in csv.DictReader((HERE/'EModelX_train.csv').open())},'CryoAtom':{l.split()[1].upper() for l in (HERE/'CryoAtom_train.lst').read_text().splitlines()[1:] if l.strip()}}
pdbs['ModelAngelo']={p.upper() for p in (HERE/'ModelAngelo_train.txt').read_text().split()}
assert all(re.fullmatch('[1-9][A-Z0-9]{3}',p) for p in pdbs['ModelAngelo'])
allids=set.union(*pdbs.values())
src={p:[] for p in allids}
def obsolete(p):
    path=cache/(p+'.cif.gz')
    if not path.exists():
        url='https://files.wwpdb.org/pub/pdb/data/structures/obsolete/mmCIF/'+p[1:3].lower()+'/'+p.lower()+'.cif.gz'
        try:subprocess.run(['curl','-fsSL','--retry','1','--max-time','50',url,'-o',path],check=True)
        except subprocess.CalledProcessError:return p,[]
    with gzip.open(path,'rt') as f:d=MMCIF2Dict(f)
    return p,[(p+'_'+e,re.sub(r'\s','',seq)) for e,t,seq in zip(d['_entity_poly.entity_id'],d['_entity_poly.type'],d['_entity_poly.pdbx_seq_one_letter_code_can']) if t in ('polypeptide(L)','polypeptide(D)')]
def fasta(path):
    lines=gzip.open(path,'rt') if str(path).endswith('.gz') else path.open()
    header=None;seq=[]
    with lines:
        for l in lines:
            if l.startswith('>'):
                if header:yield header,''.join(seq)
                header=l[1:].strip();seq=[]
            else:seq.append(l.strip())
        if header:yield header,''.join(seq)
for h,s in fasta(training/'cache/pdb_seqres.txt.gz'):
    id=h.split()[0];p=id.split('_')[0].upper()
    if p in allids and ' mol:protein ' in h:src[p].append((id,s))
with ThreadPoolExecutor(max_workers=5) as ex:
    for p,seqs in ex.map(obsolete, sorted(allids-archive)):src[p]=seqs

q=training.parent/'cohort/panel_entities.fasta'
qids=[h.split()[0] for h,s in fasta(q)]
summary=[];audit=[]
for name,ids in pdbs.items():
    missing=[p for p in ids if not src[p]]
    print(name,'historical',len(ids&archive),'outside',len(ids-archive),'missing',missing,flush=True)
    uq={}
    for p in sorted(ids):
        for h,s in src[p]:uq.setdefault(s,h)
    subject=cache/(name+'.fa')
    subject.write_text(''.join('>'+h+'\n'+s+'\n' for s,h in uq.items()))
    output=cache/(name+'.m8')
    subprocess.run([(shutil.which('mmseqs') or str(training/'cache/mmseqs/bin/mmseqs')),'easy-search',str(q),str(subject),str(output),str(cache/(name+'.tmp')),'--threads','3','-a','1','--alignment-mode','3','--prefilter-mode','2','--max-seqs','50000','--format-output','query,target,nident,alnlen,evalue','--min-seq-id','0','-e','0.01','-s','7.5','-v','1'],check=True)
    highest={}
    for query,target,nid,alen,ev in csv.reader(output.open(),delimiter='\t'):
        if int(alen)<30:continue
        score=int(nid)/int(alen)
        if query not in highest or score>highest[query][0]:highest[query]=(score,target,nid,alen,ev)
    failed=[]
    for query in qids:
        hit=highest.get(query)
        if hit and int(hit[2])*100>=30*int(hit[3]):failed.append(query)
        audit.append([name,query,*( [hit[1],hit[2],hit[3],f'{hit[0]*100:.4f}',hit[4]] if hit else ['']*5)])
    print(name,'failed',failed,flush=True)
    summary.append([name,len(ids),len(ids&archive),len(ids-archive),len(ids)-len(missing),len(uq),len(qids),len(failed),','.join(missing)])
with (HERE/'coverage.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['method','unique_author_pdb','in_frozen_archive','outside_archive','pdb_with_protein_seq','unique_subject_sequences','panel_entities','panel_entities_above_threshold','no_sequence']);w.writerows(summary)
with (HERE/'panel_vs_authors.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['method','query','subject','identities','columns','identity_pct','evalue']);w.writerows(audit)
