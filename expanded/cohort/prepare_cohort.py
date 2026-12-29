"""Validate 2026 full-overlap primary maps, then fetch locked benchmark inputs."""
import argparse,csv,gzip,hashlib,json,shutil,struct,subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from discover_candidates import ROOT,fetch
EMCACHE=ROOT/'emdb_cache'

def describe(row):
    emd=row['emd_ids'];pdb=row['pdb']
    if ',' in emd:return
    EMCACHE.mkdir(exist_ok=True)
    path=EMCACHE/(emd+'.json')
    if not path.exists():path.write_text(json.dumps(fetch('https://www.ebi.ac.uk/emdb/api/entry/'+emd)))
    d=json.loads(path.read_text());vol=d['map'];date=d['admin']['key_dates']['map_release'][:10]
    refs=d.get('crossreferences',{}).get('pdb_list',{}).get('pdb_reference',[])
    if not any(r['pdb_id'].upper()==pdb and r['relationship'].get('in_frame')=='FULLOVERLAP' for r in refs):return
    if not '2026-01-01'<=date<='2026-12-09':return
    if d['structure_determination_list']['structure_determination'][0]['aggregation_state']!='particle':return
    if any(k in row['title'].lower() for k in ('prion','amyloid','viral','toxin','defensin','yghj','samd9')):return
    shape='x'.join(str(vol['dimensions'][s]) for s in ('col','row','sec'))
    contour=next((v['level'] for v in vol.get('contour_list',{}).get('contour',[]) if v.get('primary')),None)
    return dict(**row,emdb_release=date,map_dims=shape,map_kbytes=vol['size_kbytes'],contour=contour,map_url='https://files.wwpdb.org/pub/emdb/structures/'+emd+'/map/'+vol['file'],cif_url='https://files.rcsb.org/download/'+pdb+'.cif',fasta_url='https://www.rcsb.org/fasta/entry/'+pdb+'/display')

def write_rows(path,rows):
    with path.open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)

def get(url,path):
    if path.exists():return
    tmp=path.with_suffix(path.suffix+'.part')
    subprocess.run(['curl','-fsSL','--retry','3','--max-time','240',url,'-o',str(tmp)],check=True)
    tmp.rename(path)

def download(row):
    pdb,emd=row['pdb'],row['emd_ids']
    out=ROOT/'inputs'/pdb;out.mkdir(parents=True,exist_ok=True)
    model=out/(pdb+'.cif');fasta=out/(pdb+'.fasta');mat=out/(emd.lower().replace('-','_')+'.map')
    get(row['cif_url'],model);get(row['fasta_url'],fasta)
    if not model.read_bytes().startswith(('data_'+pdb).encode()) or not fasta.read_bytes().startswith(('>'+pdb).encode()):raise ValueError(pdb)
    if not mat.exists():
        gz=mat.with_suffix('.map.gz');get(row['map_url'],gz)
        with gzip.open(gz,'rb') as src,mat.with_suffix('.part').open('wb') as dst:shutil.copyfileobj(src,dst)
        mat.with_suffix('.part').rename(mat);gz.unlink()
    with mat.open('rb') as f:hdr=f.read(1024)
    shape=struct.unpack_from('<3i',hdr)
    if hdr[208:212]!=b'MAP ' or 'x'.join(map(str,shape))!=row['map_dims']:raise ValueError('MRC shape mismatch')
    with (out/'SHA256SUMS').open('w') as f:
        for path in (model,fasta,mat):
            with path.open('rb') as inp:digest=hashlib.file_digest(inp,'sha256').hexdigest()
            f.write(f'{digest}  {path.name}\n')
    return pdb

if __name__=='__main__':
    cli=argparse.ArgumentParser();cli.add_argument('ids',type=Path);cli.add_argument('--output',type=Path,default=ROOT/'eligible_metadata.tsv');cli.add_argument('--download',action='store_true')
    a=cli.parse_args();ids=set(a.ids.read_text().split())
    with (ROOT/'candidate_entries.tsv').open() as f:matches=[r for r in csv.DictReader(f,delimiter='\t') if r['pdb'] in ids]
    with ThreadPoolExecutor(max_workers=7) as pool:rows=[r for r in pool.map(describe,matches) if r]
    rows.sort(key=lambda r:(int(r['map_kbytes']),int(r['modeled_residues']),r['pdb']))
    write_rows(a.output,rows)
    if a.download:
        with ThreadPoolExecutor(max_workers=3) as pool:
            for pdb in pool.map(download,rows):print(pdb,flush=True)
