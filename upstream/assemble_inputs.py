"""Assemble nine byte-locked inputs from reconstructed values and public selection files."""
from pathlib import Path
import argparse
import gzip
import hashlib
import io
import json

ROOT = Path(__file__).resolve().parents[1]
def sha(payload): return hashlib.sha256(payload).hexdigest()

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--arrays', type=Path, required=True)
    p.add_argument('--single-cell', type=Path, required=True)
    p.add_argument('--drug-matrix', type=Path, required=True)
    p.add_argument('--output-dir', type=Path, required=True)
    a = p.parse_args()
    if a.output_dir.exists() and any(x.name != 'README.md' for x in a.output_dir.iterdir()):
        p.error('Refusing populated input directory')
    mapping = {
        'discovery_expression.rds': a.arrays / 'bulk_gene_expression.rds',
        'external_expression.rds': a.arrays / 'external_gene_expression.rds',
        'donor_type_counts.tsv.gz': a.single_cell / 'SG_pseudobulk_counts.tsv.gz',
        'donor_total_counts.tsv.gz': a.single_cell / 'donor_total_counts.tsv.gz',
        'donor_type_samples.csv': a.single_cell / 'SG_pseudobulk_samples.csv',
        'drug_effects.csv.gz': a.drug_matrix,
        'discovery_samples.csv': ROOT / 'config/discovery_samples.csv',
        'external_samples.csv': ROOT / 'config/external_samples.csv',
        'historical_gene_lock.json': ROOT / 'config/historical_gene_lock.json'}
    recipes = json.loads((ROOT / 'config/input_serialization.json').read_text())
    prepared = {}
    for name, source in mapping.items():
        raw = source.read_bytes(); recipe = recipes[name]
        if sha(raw) != recipe['sha256'] and name.endswith('.gz'):
            decoded = gzip.decompress(raw)
            if sha(decoded) != recipe['decoded_sha256']: raise ValueError('Decoded content drift: ' + name)
            buffer = io.BytesIO()
            with gzip.GzipFile(filename=recipe['gzip_filename'], mode='wb', fileobj=buffer,
                              compresslevel=recipe['gzip_level'], mtime=recipe['gzip_mtime']) as f:
                text = io.TextIOWrapper(f, encoding='utf-8', newline='')
                text.write(decoded.decode('utf-8')); text.flush(); text.detach()
            raw = buffer.getvalue()
        if sha(raw) != recipe['sha256'] or len(raw) != recipe['bytes']:
            raise ValueError('Frozen input identity differs; no values substituted: ' + name)
        prepared[name] = raw
    a.output_dir.mkdir(parents=True, exist_ok=True)
    for name, raw in prepared.items(): (a.output_dir / name).write_bytes(raw)
    print(json.dumps({'status': 'PASS_NINE_ORIGINAL_INPUT_IDENTITIES', 'files': len(prepared),
                      'gzip_historical_mtime_is_serialization_only': True}))

if __name__ == '__main__': main()
