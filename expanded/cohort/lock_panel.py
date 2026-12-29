"""Prioritize tractable maps, excluding redundant targets before running builders."""
import csv,json,subprocess
from prepare_cohort import ROOT,write_rows
from concurrent.futures import ThreadPoolExecutor
from prepare_cohort import download

def main():
    rows=list(csv.DictReader((ROOT/'eligible_metadata.tsv').open(),delimiter='\t'))
    ls=(ROOT/'candidate_entities.fasta').read_text().splitlines()
    seq=dict(zip((h[1:] for h in ls[::2]),ls[1::2]))
    fasta=ROOT/'eligible_entities.fasta'
    fasta.write_text(''.join('>'+e+'\n'+seq[e]+'\n' for r in rows for e in r['entities'].split(',')))
    binary=ROOT.parent/'training/cache/mmseqs/bin/mmseqs'
    pairs=ROOT/'eligible_pairs.m8'
    subprocess.run([str(binary),'easy-search',str(fasta),str(fasta),str(pairs),str(ROOT/'within_set_cache'),'--threads','3','-a','1','--alignment-mode','3','--max-seqs','50000','--format-output','query,target,nident,alnlen,evalue','--prefilter-mode','2','--min-seq-id','0','-e','0.01','-s','7.5','-v','1'],check=True)
    redundant=set()
    for q,t,idn,alen,ev in csv.reader(pairs.open(),delimiter='\t'):
        if int(alen)>=30 and int(idn)*100>=30*int(alen):
            redundant.add(tuple(sorted([q.split('_')[0],t.split('_')[0]])))
    deposited={e['rcsb_id']:e for path in (ROOT/'metadata_cache').glob('*.json') for e in json.loads(path.read_text()) if e}
    def biological_targets(pdb):
        return {(tuple(sorted(s['ncbi_scientific_name'] for s in e['rcsb_entity_source_organism'])), e['rcsb_polymer_entity']['pdbx_description'].lower()) for e in deposited[pdb]['polymer_entities']}
    def publication(row):
        record=json.loads((ROOT/'emdb_cache'/(row['emd_ids']+'.json')).read_text())
        citation=record.get('crossreferences',{}).get('citation_list',{}).get('primary_citation',{}).get('citation_type',{})
        return citation.get('title','').lower().strip()
    chosen=[];audit=[]
    for r in rows:
        pdb=r['pdb'];clash=next((o for o in chosen if tuple(sorted([pdb,o['pdb']])) in redundant),None)
        if clash:reason='homolog:'+clash['pdb']
        elif prior:=next((o for o in chosen if biological_targets(pdb)&biological_targets(o['pdb']) or (publication(r) and publication(r)==publication(o))),None):reason='same_target_or_study:'+prior['pdb']
        elif len(chosen)==15:reason='panel_full'
        else:reason='selected';chosen.append(r)
        audit.append({'pdb':pdb,'disposition':reason})
    if len(chosen)<15:raise ValueError(f'Only {len(chosen)} independent cases')
    write_rows(ROOT/'selection_audit.tsv',audit)
    write_rows(ROOT/'panel.tsv',chosen)
    (ROOT/'panel_entities.fasta').write_text(''.join('>'+e+'\n'+seq[e]+'\n' for r in chosen for e in r['entities'].split(',')))
    for r in chosen: print(r['pdb'],r['emd_ids'],r['resolution_A'],r['map_dims'],r['contour'],r['title'],flush=True)
    with ThreadPoolExecutor(max_workers=3) as pool:
        for pdb in pool.map(download,chosen):print('downloaded',pdb,flush=True)
if __name__=='__main__':main()
