"""Discover RCSB entries for the December 2026 cryo-EM pilot extension.

Fetch primary metadata and canonical polymer sequences. Restrict sources and entry
descriptions to a defined set suitable for this local benchmark. The output is
a candidate pool; sequence identity and map validation must follow.
"""
import csv
import json
import re
import subprocess
import urllib.parse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / 'metadata_cache'
SPECIES = re.compile(r'^(Homo sapiens|Mus musculus|Rattus norvegicus|Bos taurus|Sus scrofa|Oryctolagus cuniculus|Gallus gallus|Danio rerio|Xenopus laevis|Xenopus tropicalis|Drosophila melanogaster|Caenorhabditis elegans|Saccharomyces cerevisiae|Schizosaccharomyces pombe|Komagataella phaffii|Chaetomium thermophilum|Thermomyces lanuginosus|Neurospora crassa|Arabidopsis thaliana|Chlamydomonas reinhardtii|Oryza sativa|Triticum aestivum|Spinacia oleracea|Nicotiana tabacum|Zea mays|Pisum sativum|Glycine max|Solanum tuberosum|Solanum lycopersicum|Synechocystis sp\.|Bacillus subtilis|Thermus thermophilus|Escherichia coli K-12|Pyrococcus furiosus|Thermotoga maritima|Archaeoglobus fulgidus|Methanocaldococcus jannaschii|Sulfolobus acidocaldarius|Thermococcus kodakarensis|Haloferax volcanii|Deinococcus radiodurans)(?:$|[ (])', re.I)
EXCLUDE = re.compile(r'viral|virus|toxin|phage|botulin|pathogen|virulence|antimicrobial peptide|hemolysin|toxic peptide|prion|scrapie|amyloid|synuclein|sarkosyl|protease-resistant|filamentous tau|tau filament|tau fibril|COVID|HIV|SARS|Zika|influenza|SOD1 fibril', re.I)
GQL = """{entries(entry_ids:[IDS]){rcsb_id struct{title} rcsb_accession_info{initial_release_date} rcsb_entry_container_identifiers{emdb_ids} rcsb_entry_info{resolution_combined deposited_modeled_polymer_monomer_count} polymer_entities{rcsb_id rcsb_entity_source_organism{ncbi_scientific_name} rcsb_polymer_entity{pdbx_description} entity_poly{pdbx_seq_one_letter_code_can} rcsb_polymer_entity_container_identifiers{auth_asym_ids}}}}"""

def fetch(url):
    return json.loads(subprocess.check_output(['curl','--retry','2','--max-time','90','-fsSL',url]))

def term(attr, op, val):
    return {'type':'terminal','service':'text','parameters':{'attribute':attr,'operator':op,'value':val}}

def discover():
    criteria = [
        term('rcsb_accession_info.initial_release_date','range',{'from':'2026-01-01','to':'2026-12-09','include_lower':True,'include_upper':True}),
        term('exptl.method','exact_match','ELECTRON MICROSCOPY'),
        term('rcsb_entry_info.resolution_combined','less_or_equal',3.8),
        term('rcsb_entry_info.selected_polymer_entity_types','exact_match','Protein (only)'),
        term('rcsb_entry_info.deposited_modeled_polymer_monomer_count','less_or_equal',2300),
    ]
    query = {'query':{'type':'group','logical_operator':'and','nodes':criteria},'return_type':'entry','request_options':{'return_all_hits':True}}
    data = fetch('https://search.rcsb.org/rcsbsearch/v2/query?json='+urllib.parse.quote(json.dumps(query)))
    return sorted(item['identifier'] for item in data['result_set'])

def group(ids):
    import hashlib
    key = hashlib.sha256(','.join(ids).encode()).hexdigest()
    path = CACHE / (key+'.json')
    if not path.exists():
        query = GQL.replace('IDS',','.join(json.dumps(i) for i in ids))
        result = fetch('https://data.rcsb.org/graphql?query='+urllib.parse.quote(query))
        if result.get('errors'): raise ValueError(result['errors'])
        path.write_text(json.dumps(result['data']['entries']))
    return json.loads(path.read_text())

def usable(entry):
    if not entry or not entry['rcsb_entry_container_identifiers'].get('emdb_ids'):return False
    descriptions=[entry['struct']['title']]
    for e in entry['polymer_entities']:
        species=e.get('rcsb_entity_source_organism') or []
        if not species or any(not SPECIES.match(i.get('ncbi_scientific_name') or '') for i in species):return False
        descriptions.append(e['rcsb_polymer_entity']['pdbx_description'])
    return not EXCLUDE.search(' '.join(descriptions))

if __name__=='__main__':
    CACHE.mkdir(exist_ok=True)
    ids=discover()
    batches=[ids[i:i+40] for i in range(0,len(ids),40)]
    with ThreadPoolExecutor(max_workers=6) as ex:
        entries=[e for batch in ex.map(group,batches) for e in batch if usable(e)]
    entries.sort(key=lambda e:e['rcsb_id'])
    with (ROOT/'candidate_entities.fasta').open('w') as f, (ROOT/'candidate_entries.tsv').open('w') as out:
        rows=csv.writer(out,delimiter='\t')
        rows.writerow(['pdb','emd_ids','pdb_release','resolution_A','modeled_residues','source','entities','title'])
        for e in entries:
            entities=e['polymer_entities']
            for p in entities:
                f.write('>'+p['rcsb_id']+'\n'+p['entity_poly']['pdbx_seq_one_letter_code_can']+'\n')
            names = sorted({s['ncbi_scientific_name'] for p in entities for s in p['rcsb_entity_source_organism']})
            rows.writerow([e['rcsb_id'],','.join(e['rcsb_entry_container_identifiers']['emdb_ids']),e['rcsb_accession_info']['initial_release_date'][:10],e['rcsb_entry_info']['resolution_combined'][0],e['rcsb_entry_info']['deposited_modeled_polymer_monomer_count'],','.join(names),','.join(p['rcsb_id'] for p in entities),e['struct']['title']])
    print(f'{len(entries)} candidate entries from {len(ids)} PDB query results')
