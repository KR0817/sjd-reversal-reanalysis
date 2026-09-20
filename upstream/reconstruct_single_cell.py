"""Reconstruct public source-processed pseudobulk counts from explicit H5AD input."""
import argparse
import csv
import gzip
import hashlib
import importlib.metadata
import json
import platform
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import h5py
import numpy as np


def text(x):
    return x.decode('utf-8') if isinstance(x, bytes) else str(x)


def column(group, name):
    obj = group[name]
    if isinstance(obj, h5py.Group):
        categories = [text(x) for x in obj['categories'][()]]
        codes = obj['codes'][()]
    elif 'categories' in obj.attrs:
        categories = [text(x) for x in obj.file[obj.attrs['categories']][()]]
        codes = obj[()]
    else:
        return np.asarray([text(x) for x in obj[()]])
    if np.any(codes < 0) or np.any(codes >= len(categories)):
        raise ValueError(f'Missing or out-of-range source category: {name}')
    return np.asarray([categories[int(x)] for x in codes])


def hash_file(path):
    sha, md5 = hashlib.sha256(), hashlib.md5()
    with path.open('rb') as stream:
        while block := stream.read(8 * 1024 * 1024):
            sha.update(block)
            md5.update(block)
    return {'bytes': path.stat().st_size, 'sha256': sha.hexdigest(), 'md5': md5.hexdigest()}


def compare_matrix(path, genes, ids, counts):
    mismatches = 0
    maximum = 0
    with gzip.open(path, 'rt', encoding='utf-8-sig') as stream:
        reader = csv.reader(stream, delimiter='\t')
        header = next(reader)
        if header[1:] != ids:
            raise ValueError(f'Column IDs/order mismatch: {path}')
        seen = 0
        for i, row in enumerate(reader):
            if i >= len(genes) or row[0] != genes[i]:
                raise ValueError(f'Gene ID/order mismatch at row {i}: {path}')
            values = np.asarray([int(x) for x in row[1:]], dtype=np.int64)
            if len(values) != len(ids):
                raise ValueError('Reference matrix width mismatch')
            delta = np.abs(values - counts[:, i])
            mismatches += int(np.count_nonzero(delta))
            maximum = max(maximum, int(delta.max(initial=0)))
            seen += 1
        if seen != len(genes):
            raise ValueError('Reference gene count mismatch')
    return {'entries': int(counts.size), 'mismatches': mismatches, 'max_absolute_difference': maximum}


def write_matrix(path, genes, ids, counts):
    with gzip.open(path, 'wt', encoding='utf-8', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(['gene'] + ids)
        for i, gene in enumerate(genes):
            writer.writerow([gene] + counts[:, i].tolist())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ['h5ad', 'outdir']:
        parser.add_argument('--' + name, required=True, type=Path)
    for name in ['reference-pseudobulk', 'reference-samples', 'reference-donor-totals']:
        parser.add_argument('--' + name, type=Path)
    parser.add_argument('--expected-md5')
    parser.add_argument('--expected-sha256')
    parser.add_argument('--block-cells', type=int, default=1536)
    args = parser.parse_args()
    refs = [args.reference_pseudobulk, args.reference_samples, args.reference_donor_totals]
    if any(refs) and not all(refs):
        parser.error('Supply all three comparison references or none')
    if args.block_cells < 1:
        parser.error('--block-cells must be positive')
    args.outdir.mkdir(parents=True, exist_ok=True)
    if any(args.outdir.iterdir()):
        parser.error('--outdir must be empty; existing results are never overwritten')
    started = time.time()
    report = {'status': 'STARTED', 'provenance': 'Existing-environment reconstruction of author-processed public counts',
              'arguments': {k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()},
              'environment': {'python': sys.version, 'executable': sys.executable, 'platform': platform.platform(),
                              'numpy': np.__version__, 'numpy_path': np.__file__, 'h5py': h5py.__version__,
                              'h5py_path': h5py.__file__, 'hdf5': h5py.version.hdf5_version,
                              'h5py_distribution_path': str(importlib.metadata.distribution('h5py')._path)}}
    try:
        report['source'] = hash_file(args.h5ad)
        for kind, expected in [('md5', args.expected_md5), ('sha256', args.expected_sha256)]:
            if expected and report['source'][kind] != expected.lower():
                raise ValueError(f'Source {kind} mismatch')
        print(json.dumps({'stage': 'source_hashed', **report['source']}), flush=True)
        with h5py.File(args.h5ad, 'r') as f:
            obs = f['obs']
            samples, groups, types = [column(obs, x) for x in ['sample', 'cli_state', 'celltype_major']]
            obs_index_key = text(obs.attrs.get('_index', '_index'))
            obs_ids = [text(v) for v in obs[obs_index_key][()]]
            if len(obs_ids) != len(set(obs_ids)):
                raise ValueError('Duplicate source cell IDs')
            source_keys = list(zip(samples, groups, types))
            if len(source_keys) != len(obs_ids):
                raise ValueError('Source obs length mismatch')
            observed = Counter(source_keys)
            keys = sorted(observed, key=lambda x: (x[0], x[2]))
            donor_groups = defaultdict(set)
            for sample, group, _ in keys:
                donor_groups[sample].add(group)
            if any(len(g) != 1 for g in donor_groups.values()) or set(groups) != {'HC', 'SjS'}:
                raise ValueError('Ambiguous donor group or unexpected clinical group')
            donors = sorted(donor_groups)
            lookup = {k: i for i, k in enumerate(keys)}
            donor_lookup = {k: i for i, k in enumerate(donors)}
            codes = np.asarray([lookup[k] for k in source_keys])
            donor_codes = np.asarray([donor_lookup[s] for s in samples])
            raw_index_key = text(f['raw/var'].attrs['_index'])
            genes = [text(v) for v in f['raw/var'][raw_index_key][()]]
            if len(genes) != len(set(genes)):
                raise ValueError('Duplicate raw/var gene IDs')
            matrix = f['raw/X']
            shape = tuple(matrix.attrs['shape'])
            if shape != (len(obs_ids), len(genes)):
                raise ValueError('raw/X shape differs from source obs/raw var')
            ptr = matrix['indptr'][()].astype(np.int64)
            if ptr.size != len(obs_ids) + 1 or ptr[0] != 0 or np.any(np.diff(ptr) <= 0):
                raise ValueError('Invalid CSR row pointers or empty source cells')
            if ptr[-1] != len(matrix['data']) or ptr[-1] != len(matrix['indices']):
                raise ValueError('CSR storage length mismatch')
            totals = np.zeros((len(keys), len(genes)), dtype=np.int64)
            donor_totals = np.zeros((len(donors), len(genes)), dtype=np.int64)
            cell_totals = np.zeros(len(obs_ids), dtype=np.int64)
            cell_features = np.zeros(len(obs_ids), dtype=np.int64)
            maximum, stored_zero = 0, 0
            for start in range(0, len(obs_ids), args.block_cells):
                end = min(start + args.block_cells, len(obs_ids))
                lo, hi = ptr[start], ptr[end]
                value = matrix['data'][lo:hi]
                index = matrix['indices'][lo:hi].astype(np.int64)
                if not np.isfinite(value).all() or np.any(value < 0) or not np.equal(value, np.floor(value)).all():
                    raise ValueError('Source count is not a finite nonnegative integer')
                if np.any(index < 0) or np.any(index >= len(genes)):
                    raise ValueError('CSR gene index out of bounds')
                value = value.astype(np.int64)
                if value.sum() >= 2**53:
                    raise ValueError('Block sum exceeds exact weighted-bincount integer range')
                local = ptr[start:end + 1] - lo
                bad = np.diff(index) <= 0
                bad[local[1:-1] - 1] = False
                if bad.any():
                    raise ValueError('Nonunique or nonincreasing gene indices within a source row')
                cell_totals[start:end] = np.add.reduceat(value, local[:-1])
                cell_features[start:end] = np.add.reduceat((value > 0).astype(np.int64), local[:-1])
                for destination, group_codes in [(totals, codes), (donor_totals, donor_codes)]:
                    unique, inverse = np.unique(group_codes[start:end], return_inverse=True)
                    linear = np.repeat(inverse, np.diff(local)) * len(genes) + index
                    aggregate = np.bincount(linear, weights=value, minlength=len(unique) * len(genes))
                    destination[unique] += aggregate.reshape(len(unique), len(genes)).astype(np.int64)
                maximum = max(maximum, int(value.max(initial=0)))
                stored_zero += int(np.count_nonzero(value == 0))
                if start % (args.block_cells * 10) == 0:
                    print(json.dumps({'stage': 'aggregation', 'cells': end, 'total': len(obs_ids)}), flush=True)
            if not np.array_equal(cell_totals, obs['nCount_RNA'][()]):
                raise ValueError('Source nCount_RNA disagreement')
            if not np.array_equal(cell_features, obs['nFeature_RNA'][()]):
                raise ValueError('Source nFeature_RNA disagreement')
        eligible_counts = defaultdict(Counter)
        for (sample, group, celltype), count in observed.items():
            if count >= 20:
                eligible_counts[celltype][group] += 1
        eligible_types = sorted(t for t, n in eligible_counts.items() if n['HC'] >= 3 and n['SjS'] >= 3)
        rows = []
        for i, (sample, group, celltype) in enumerate(keys):
            rows.append(dict(sample=sample, cli_state=group, celltype_major=celltype, pseudobulk_id=f'PB{i+1:03d}',
                             captured_cells=observed[keys[i]], at_least20_cells=observed[keys[i]] >= 20,
                             eligible_primary=observed[keys[i]] >= 20 and celltype in eligible_types,
                             count_sum=int(totals[i].sum()), genes_with_nonzero_count=int(np.count_nonzero(totals[i]))))
        # Reference inputs enter only after all source reconstruction is complete.
        if all(refs):
            with args.reference_samples.open(encoding='utf-8-sig') as stream:
                frozen = list(csv.DictReader(stream))
            if len(rows) != len(frozen) or any({k: str(v) for k,v in a.items()} != b for a,b in zip(rows, frozen)):
                raise ValueError('Reconstructed sample rows differ from frozen source IDs/counts/eligibility')
            report['pseudobulk_comparison'] = compare_matrix(args.reference_pseudobulk, genes, [r['pseudobulk_id'] for r in rows], totals)
            report['donor_comparison'] = compare_matrix(args.reference_donor_totals, genes, donors, donor_totals)
        else:
            report['pseudobulk_comparison'] = {'status': 'NOT_RUN_NO_REFERENCE'}
            report['donor_comparison'] = {'status': 'NOT_RUN_NO_REFERENCE'}
        for sample in donors:
            selected = [i for i,k in enumerate(keys) if k[0] == sample]
            if not np.array_equal(totals[selected].sum(axis=0), donor_totals[donor_lookup[sample]]):
                raise ValueError('Direct donor aggregation differs from summed donor-type aggregation')
        if all(refs) and any(report[k]['mismatches'] for k in ['pseudobulk_comparison', 'donor_comparison']):
            raise ValueError('Frozen matrix count differences')
        write_matrix(args.outdir / 'SG_pseudobulk_counts.tsv.gz', genes, [r['pseudobulk_id'] for r in rows], totals)
        write_matrix(args.outdir / 'donor_total_counts.tsv.gz', genes, donors, donor_totals)
        with (args.outdir / 'SG_pseudobulk_samples.csv').open('w', encoding='utf-8', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
            writer.writeheader(); writer.writerows(rows)
        with gzip.open(args.outdir / 'source_cell_metadata.csv.gz', 'wt', encoding='utf-8', newline='') as stream:
            writer = csv.writer(stream, lineterminator='\n')
            writer.writerow(['source_cell_id','sample','cli_state','celltype_major','nCount_RNA','nFeature_RNA'])
            writer.writerows(zip(obs_ids, samples, groups, types, cell_totals.tolist(), cell_features.tolist()))
        (args.outdir / 'source_gene_ids.txt').write_text('\n'.join(genes)+'\n', encoding='utf-8')
        report.update(status='EXACT_RECONSTRUCTION' if all(refs) else 'RECONSTRUCTED_SOURCE_CHECKS', cells=len(obs_ids), genes=len(genes), donors=len(donors),
                      donor_group_counts=dict(Counter(next(iter(g)) for g in donor_groups.values())),
                      observed_donor_type_groups=len(keys), eligible_donor_type_groups=sum(r['eligible_primary'] for r in rows),
                      eligible_types=eligible_types, eligible_type_group_n={t:dict(eligible_counts[t]) for t in eligible_types},
                      total_count=int(totals.sum()), stored_entries_checked=int(ptr[-1]), maximum_stored_count=maximum,
                      stored_zero_entries=stored_zero, source_obs_index_key=obs_index_key, source_raw_var_index_key=raw_index_key,
                      metadata_count_and_feature_exact=True, direct_donor_vs_group_sum_exact=True,
                      references={name:hash_file(path) for name,path in [('pseudobulk',args.reference_pseudobulk),('samples',args.reference_samples),('donor_totals',args.reference_donor_totals)] if path is not None})
    except Exception as exc:
        report.update(status='FAILED', error_type=type(exc).__name__, error=str(exc))
        raise
    finally:
        report['elapsed_seconds'] = round(time.time() - started, 3)
        (args.outdir / 'checks.json').write_text(json.dumps(report, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({k:report[k] for k in ['status','cells','genes','donors','total_count','elapsed_seconds']}), flush=True)


if __name__ == '__main__':
    main()
