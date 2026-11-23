from pathlib import Path
import csv,json,math
root=Path(__file__).resolve().parents[1]
def read(p):
 with p.open(newline='') as f:return list(csv.DictReader(f))
r=read(root/'results/analysis/replicate_metrics.csv');smoke=read(root/'results-smoke/analysis/replicate_metrics.csv')
assert len(r)==960 and len(smoke)==64
key=lambda x:(x['scenario'],x['replicate'],x['domain'],x['model'])
lookup={key(x):x for x in r}
for x in smoke:
 y=lookup[key(x)]
 for m in ['auroc','average_precision','brier','log_loss']:
  assert math.isclose(float(x[m]),float(y[m]),abs_tol=1e-10),(key(x),m)
s=read(root/'results/analysis/summary.csv')
for x in s:
 if x['scenario']=='null':assert .4<float(x['auroc'])<.6
 if x['scenario']=='null' and x['model']=='generating_oracle':assert float(x['auroc'])==.5
v=json.loads((root/'results/analysis/validation.json').read_text());assert all(v['unit_tests'].values())
result={'passed':True,'full_records':len(r),'smoke_records':len(smoke),'smoke_reproduces_full_prefix':True,'null_discrimination_near_chance':True,'oracle_null_auc':.5,'novel_lineage_overlap':v['novel_lineage_overlap']}
(root/'results/audit.json').write_text(json.dumps(result,indent=2));print(json.dumps(result))
