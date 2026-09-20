"""Compare all new scientific tables and NumPy arrays against frozen outputs."""
from pathlib import Path
import argparse
import csv
import json
import numpy as np
import pandas as pd

ATOL = 1e-10
RTOL = 1e-12
MODULES = ['publication_bootstrap_v1', 'publication_mixture_v1', 'publication_axis_v1']
EXCLUDED = {'artifact_index.csv', 'input_hashes.csv', 'drug_source_hashes.csv', 'additional_source_lineage.csv', 'publication_gap_register.csv', 'refit_checks.csv'}
REQUIRED = {
    'publication_bootstrap_v1': ['all_type_common_domain_descriptive.csv', 'all_type_common_domain_scores.csv', 'all_type_point_single_scores.csv', 'bootstrap_diagnostics.csv.gz', 'bootstrap_single_scores.csv.gz', 'candidate_bootstrap_summary.csv', 'candidate_pair_vs_best_single.csv', 'candidate_percentile_draws.csv.gz', 'donor_draws.csv.gz', 'fixed_drug_geometry.csv', 'full_library_bootstrap_summary.csv', 'gene_domain_sizes.csv', 'point_scores_and_baselines.csv', 'point_single_scores.csv', 'transferability_draws.csv.gz', 'transferability_intervals.csv'],
    'publication_mixture_v1': ['bootstrap_diagnostics.csv', 'candidate_intervals.csv', 'candidate_percentile_changes.csv', 'comparison_draws.csv.gz', 'comparison_intervals.csv', 'donor_draws.csv.gz', 'donor_support_coverage.csv', 'donor_type_cell_counts.csv', 'draw1_CPM_contrasts.csv.gz', 'effect_scale_bridge.csv', 'fixed_drug_geometry.csv', 'full_library_score_intervals.csv', 'point_CPM_contrasts.csv.gz', 'point_scores_and_ranks.csv', 'reference_shares.csv', 'reference_weight_amplification.csv'],
    'publication_axis_v1': ['axis_geometry.csv', 'bulk_assignments.csv.gz', 'candidate_intervals.csv', 'candidate_label_scores.csv.gz', 'disease_axis_intervals.csv', 'external_assignments.csv.gz', 'label_tail_diagnostics.csv', 'point_decomposition.csv', 'profile_axis_loadings.csv', 'ranking_intervals.csv']}


def compare_array(a, b):
    if a.shape != b.shape:
        return dict(pass_check=False, error='Shape differs', new_shape=list(a.shape), old_shape=list(b.shape))
    numeric = a.dtype.kind in 'biufc' and b.dtype.kind in 'biufc'
    if numeric:
        equal = np.isclose(a, b, atol=ATOL, rtol=RTOL, equal_nan=True)
        finite = np.isfinite(a) & np.isfinite(b)
        delta = np.abs(a[finite].astype(float) - b[finite].astype(float))
        return dict(pass_check=bool(equal.all()), elements=int(a.size), mismatches=int((~equal).sum()), max_abs_error=float(delta.max()) if delta.size else 0.)
    equal = a.astype(str) == b.astype(str)
    return dict(pass_check=bool(equal.all()), elements=int(a.size), mismatches=int((~equal).sum()), max_abs_error=None)


def compare_csv(new, old):
    result = dict(pass_check=True, rows=0, numeric_cells=0, nonnumeric_cells=0, max_abs_error=0., mismatches=0, ignored_columns=[])
    nr = pd.read_csv(new, chunksize=100000)
    rr = pd.read_csv(old, chunksize=100000)
    while True:
        a = next(nr, None)
        b = next(rr, None)
        if a is None or b is None:
            if a is not None or b is not None:
                result.update(pass_check=False, error='Row count differs')
            break
        if a.shape != b.shape or list(a.columns) != list(b.columns):
            result.update(pass_check=False, error='Shape or ordered columns differ', new_shape=list(a.shape), old_shape=list(b.shape))
            break
        result['rows'] += len(a)
        for col in a.columns:
            if col == 'seconds':
                result['ignored_columns'] = ['seconds']
                continue
            x, y = a[col].to_numpy(), b[col].to_numpy()
            numeric = x.dtype.kind in 'biufc' and y.dtype.kind in 'biufc'
            if not numeric:
                x, y = a[col].fillna('<NA>').to_numpy(), b[col].fillna('<NA>').to_numpy()
            check = compare_array(x, y)
            result['pass_check'] &= check['pass_check']
            result['mismatches'] += check.get('mismatches', 0)
            result['numeric_cells' if numeric else 'nonnumeric_cells'] += len(x)
            result['max_abs_error'] = max(result['max_abs_error'], check.get('max_abs_error') or 0.)
            if not check['pass_check']:
                result.setdefault('failing_columns', []).append(str(col))
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--reference', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    root, reference = args.root.resolve(), args.reference.resolve()
    if root == reference:
        raise ValueError('New and reference workspaces must differ')
    args.output.mkdir(parents=True, exist_ok=True)
    rows = []
    missing_required = [f'outputs/{module}/{name}' for module, names in REQUIRED.items() for name in names if not (root / 'outputs' / module / name).is_file()]
    for module in MODULES + ['manuscript_v1/tables']:
        folder = root / 'outputs' / module
        for p in sorted(folder.iterdir()):
            if not p.is_file() or p.name in EXCLUDED or not (p.name.endswith('.csv') or p.name.endswith('.csv.gz')):
                continue
            rel = p.relative_to(root)
            old = reference / rel
            row = dict(path=rel.as_posix(), kind='CSV')
            row.update(compare_csv(p, old) if old.exists() else dict(pass_check=False, error='Reference missing'))
            rows.append(row)
    arrays = []
    for module in ['publication_mixture_v1', 'publication_axis_v1']:
        for p in sorted((root / 'outputs' / module).glob('*.npz')):
            rel = p.relative_to(root)
            with np.load(p, allow_pickle=False) as a, np.load(reference / rel, allow_pickle=False) as b:
                if set(a.files) != set(b.files):
                    arrays.append(dict(path=rel.as_posix(), pass_check=False, error='Keys differ'))
                    continue
                for key in a.files:
                    arrays.append(dict(path=rel.as_posix(), key=key, **compare_array(a[key], b[key])))
    domains_new = json.loads((root / 'outputs/publication_bootstrap_v1/gene_domains.json').read_text())
    domains_old = json.loads((reference / 'outputs/publication_bootstrap_v1/gene_domains.json').read_text())
    required = list(csv.DictReader((Path(__file__).parent / 'table_mapping.csv').open(encoding='utf-8-sig')))
    present = all((root / 'outputs/manuscript_v1' / r['output']).exists() for r in required)
    expected_npz = ['publication_mixture_v1/scenario_scores.npz'] + ['publication_axis_v1/' + name + '.npz' for name in ['bootstrap_projection_inputs', 'bulk_label_scores', 'external_label_scores', 'historical_geometry', 'ductal_geometry', 'serous_geometry']]
    missing_required += ['outputs/' + path for path in expected_npz if not (root / 'outputs' / path).is_file()]
    status = dict(status='PASS' if all(r['pass_check'] for r in rows + arrays) and domains_new == domains_old and present and not missing_required else 'FAIL', atol=ATOL, rtol=RTOL, comparison='Every newly generated scientific CSV, all mixture/axis NPZ members, all 18 assembled manuscript tables, ordered gene domains. Runtime seconds excluded; no source logs/paths/hashes compared. RDS fits and bootstrap arrays have a separate R check.', csv_files=len(rows), npz_members=len(arrays), ordered_gene_domains_equal=domains_new == domains_old, all_18_tables_present=present, missing_required=missing_required, csv_results=rows, npz_results=arrays)
    (args.output / 'scientific_comparison.json').write_text(json.dumps(status, indent=2), encoding='utf-8')
    print(json.dumps({k: v for k, v in status.items() if k not in ['csv_results', 'npz_results']}, indent=2))
    if status['status'] != 'PASS':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
