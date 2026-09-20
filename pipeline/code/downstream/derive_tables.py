"""Extract only frozen scientific derivations, excluding historical report dependencies."""
from pathlib import Path
import argparse
import json
import numpy as np
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument('--root', type=Path, required=True)
parser.add_argument('--phase', choices=['mixture', 'axis'], required=True)
args = parser.parse_args()
root = args.root.resolve()
if args.phase == 'mixture':
    out = root / 'outputs/publication_mixture_v1'
    lock = json.loads((out / 'Analysis-Lock.json').read_text())
    z = np.load(root / 'work/publication_mixture_v1/inputs.npz')
    group = z['group']
    rows = []
    for scope, types in lock['scope_types'].items():
        w = z[scope + '_W']
        for scenario in ['balanced', 'nonSS']:
            hc = w[group == 'HC'].mean(axis=0)
            ss = w[group == 'SjS'].mean(axis=0)
            ref = (hc + ss) / 2 if scenario == 'balanced' else hc
            ratio = ref[None, :] / w
            for d in range(16):
                for t in range(len(types)):
                    rows.append(dict(scope=scope, reference=scenario, sample=z['donors'][d], group=group[d], type=types[t], observed_weight=w[d, t], reference_weight=ref[t], reference_over_observed=ratio[d, t]))
    pd.DataFrame(rows).to_csv(out / 'reference_weight_amplification.csv', index=False)
else:
    out = root / 'outputs/publication_axis_v1'
    rows = []
    for view in ['bulk', 'external']:
        z = np.load(out / f'{view}_label_scores.npz')
        ids = z['profiles']
        i = np.where(ids == 316)[0][0]
        pa = np.where(ids == 137)[0][0]
        g = pd.read_csv(out / 'profile_axis_loadings.csv')
        g = g[(g.domain == 'historical') & (g.profile == 316)].iloc[0]
        for measure, x in [('single', z['single'][:, i]), ('pair', (z['single'][:, i] + z['single'][:, pa]) / g.pair_norm)]:
            rows.extend(dict(view=view, measure=measure, label_id=j, full=float(val), is_identity=j == int(z['identity_index'])) for j, val in enumerate(x))
    pd.DataFrame(rows).to_csv(out / 'candidate_label_scores.csv.gz', index=False)
