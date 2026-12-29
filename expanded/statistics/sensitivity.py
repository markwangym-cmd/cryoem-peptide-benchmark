"""Exploratory analysis of the partial docking case. Retain all 15 primary observations in the main analysis."""
from pathlib import Path
from compare_maps import compare
import json
base=Path(__file__).resolve().parent
ids=(base/'primary_ids.txt').read_text().split()
assert len(ids)==15 and '9XXE' in ids
rows=json.loads((base/'primary_scores.json').read_text())
methods=['MICA','EModelX(+AF)','ModelAngelo','CryoAtom','CryoZeta']
subset=[i for i in ids if i!='9XXE']
result=compare([r for r in rows if r['sample'] in subset],subset,methods)
print(json.dumps(dict(excluded='9XXE',analysis='post hoc sensitivity',comparisons=result),default=str,indent=2))
