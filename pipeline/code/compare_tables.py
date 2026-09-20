"""Compare regenerated manuscript tables only after all production steps complete."""
from pathlib import Path
import argparse
import csv
import json
import numpy as np
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument('--root', type=Path, required=True)
args = parser.parse_args()
package = Path(__file__).resolve().parents[1]
rows = []
reference = package / 'validation_reference'
mapping = list(csv.DictReader((package / 'code/downstream/table_mapping.csv').open(encoding='utf-8-sig')))
names = [Path(row['output']).name for row in mapping]
assert len(names) == len(set(names)) == 18
assert {p.name for p in reference.iterdir() if p.is_file()} == set(names)
for name in names:
    old = reference / name
    new = args.root / 'outputs/manuscript_v1/tables' / old.name
    a,b = pd.read_csv(new),pd.read_csv(old)
    assert a.shape == b.shape and list(a.columns) == list(b.columns), old.name
    errors = []
    for col in a:
        x,y = a[col].to_numpy(),b[col].to_numpy()
        if x.dtype.kind in 'biufc' and y.dtype.kind in 'biufc':
            assert np.allclose(x,y,atol=1e-10,rtol=1e-12,equal_nan=True), (old.name,col)
            finite=np.isfinite(x)&np.isfinite(y)
            errors.append(float(np.abs(x[finite].astype(float)-y[finite].astype(float)).max()) if finite.any() else 0.)
        else:
            assert a[col].fillna('<NA>').astype(str).equals(b[col].fillna('<NA>').astype(str)), (old.name,col)
    rows.append({'table':old.name,'rows':len(a),'status':'PASS','max_absolute_error':max(errors,default=0.)})
out = args.root / 'verification'
out.mkdir(exist_ok=True)
(out / 'manuscript_tables.json').write_text(json.dumps({'status':'PASS','tables':rows},indent=2)+'\n',encoding='utf-8')
print(json.dumps({'status':'PASS','tables':len(rows),'max_absolute_error':max(r['max_absolute_error'] for r in rows)}))
