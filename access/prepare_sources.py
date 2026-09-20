"""Retrieve hash-locked public disease inputs, or validate a supplied source directory."""
from pathlib import Path
import argparse
import hashlib
import json
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b''): h.update(block)
    return h.hexdigest()

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source-dir', type=Path, required=True)
    p.add_argument('--work-dir', type=Path, required=True)
    p.add_argument('--download', action='store_true')
    a = p.parse_args()
    a.source_dir = a.source_dir.resolve(); a.work_dir = a.work_dir.resolve()
    if a.work_dir.exists(): p.error('Refusing existing work directory')
    sources = json.loads((ROOT / 'config/public_sources.json').read_text())
    if a.download:
        if a.source_dir.exists(): p.error('Downloads require a new source directory')
        a.source_dir.mkdir(parents=True)
        for row in sources:
            target = a.source_dir / row['filename']; count = 0
            req = urllib.request.Request(row['url'], headers={'User-Agent': 'SjD-public-code-archive/1.0'})
            with urllib.request.urlopen(req, timeout=120) as response, target.open('xb') as f:
                while block := response.read(8 * 1024 * 1024):
                    count += len(block)
                    if count > row['bytes']: raise ValueError('Source size drift; stopped: ' + row['filename'])
                    f.write(block)
            if count != row['bytes'] or sha(target) != row['sha256']:
                raise ValueError('Source identity differs: ' + row['filename'])
    for row in sources:
        file = a.source_dir / row['filename']
        if not file.is_file() or file.stat().st_size != row['bytes'] or sha(file) != row['sha256']:
            raise ValueError('Required source missing or changed: ' + row['filename'])
    a.work_dir.mkdir(parents=True)
    paths = {'bulk_archive': a.source_dir / 'GSE40611_RAW.tar', 'external_archive': a.source_dir / 'GSE23117_RAW.tar',
             'bulk_manifest': ROOT / 'config/discovery_samples.csv', 'external_manifest': ROOT / 'config/external_samples.csv',
             'annotation': a.source_dir / 'GPL570.annot.gz', 'probe_selection': ROOT / 'config/gene_probe_selection.csv'}
    (a.work_dir / 'arrays_config.json').write_text(json.dumps({'paths': {k: str(v) for k,v in paths.items()}}, indent=2), encoding='utf-8')
    (a.work_dir / 'source_identity.json').write_text(json.dumps({'status': 'PASS_FOUR_SOURCE_HASHES', 'downloaded_in_this_invocation': a.download, 'sources': sources}, indent=2), encoding='utf-8')
    print('Validated four public source files; wrote arrays_config.json')

if __name__ == '__main__': main()
