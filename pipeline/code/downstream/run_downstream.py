"""Execute frozen downstream algorithms using newly produced shadow inputs."""
from pathlib import Path
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
import shutil
import subprocess
import sys


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def index(root, module):
    folder = root / 'outputs' / module
    rows = [dict(path=p.relative_to(root).as_posix(), bytes=p.stat().st_size,
                 sha256=sha(p), provenance='New connected reproduction output')
            for p in sorted(folder.rglob('*'))
            if p.is_file() and p.name != 'artifact_index.csv']
    with (folder / 'artifact_index.csv').open('w', newline='', encoding='utf-8') as out:
        writer = csv.DictWriter(out, fieldnames=['path', 'bytes', 'sha256', 'provenance'])
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--python', required=True)
    parser.add_argument('--rscript', required=True)
    stages = ['bootstrap_summary', 'mixture_prepare', 'mixture_run', 'mixture_derived', 'axis_export', 'axis_run', 'axis_derived', 'assemble_tables', 'manuscript_figures']
    parser.add_argument('--start-at', choices=stages, default=stages[0])
    parser.add_argument('--stop-after', choices=stages, default=stages[-1])
    args = parser.parse_args()
    root = args.root.resolve()
    package = Path(__file__).resolve().parent
    logdir = root / 'work/downstream_execution'
    logdir.mkdir(parents=True, exist_ok=True)
    if (logdir / 'completed.json').exists() and args.start_at == stages[0]:
        raise RuntimeError('Completed downstream run exists; use a new shadow workspace')
    selected = stages[stages.index(args.start_at):stages.index(args.stop_after) + 1]
    if not selected:
        raise ValueError('start-at must precede stop-after')
    if 'mixture_prepare' in selected and (root / 'outputs/publication_mixture_v1/Analysis-Lock.json').exists():
        raise RuntimeError('Mixture lock exists; do not overwrite an earlier run')
    sources = json.loads((package / 'code_sources.json').read_text())
    for item in sources:
        source = package / item['snapshot']
        if sha(source) != item['snapshot_sha256']:
            raise RuntimeError(f'Code snapshot changed: {source}')
        dest = root / item['destination']
        dest.parent.mkdir(parents=True, exist_ok=True)
        if dest.exists() and sha(dest) != sha(source):
            raise RuntimeError(f'Different pre-existing code: {dest}')
        shutil.copy2(source, dest)
    for module in ['publication_bootstrap_v1', 'publication_mixture_v1', 'publication_axis_v1']:
        (root / 'outputs' / module).mkdir(parents=True, exist_ok=True)
    previous_log = logdir / 'execution.json'
    records = json.loads(previous_log.read_text()) if previous_log.exists() else []

    def run(name, command):
        if name not in selected:
            return False
        started = datetime.now(timezone.utc).isoformat()
        with (logdir / f'{name}.log').open('w', encoding='utf-8') as out:
            result = subprocess.run(command, cwd=root, stdout=out, stderr=subprocess.STDOUT)
        records.append(dict(step=name, command=command, returncode=result.returncode, started_utc=started, ended_utc=datetime.now(timezone.utc).isoformat()))
        (logdir / 'execution.json').write_text(json.dumps(records, indent=2), encoding='utf-8')
        print(name, 'returncode', result.returncode, flush=True)
        if result.returncode:
            raise RuntimeError(f'{name} failed; inspect {logdir / (name + ".log")}')
        return True

    if run('bootstrap_summary', [args.python, '-X', 'utf8', 'work/publication_bootstrap_v1/summarize_bootstrap.py']):
        index(root, 'publication_bootstrap_v1')
    run('mixture_prepare', [args.python, '-X', 'utf8', 'work/publication_mixture_v1/analyze.py', 'prepare'])
    run('mixture_run', [args.python, '-X', 'utf8', 'work/publication_mixture_v1/analyze.py', 'run'])
    if run('mixture_derived', [args.python, '-X', 'utf8', str(package / 'derive_tables.py'), '--root', str(root), '--phase', 'mixture']):
        index(root, 'publication_mixture_v1')
    run('axis_export', [args.rscript, '--vanilla', 'work/publication_axis_v1/export_inputs.R'])
    run('axis_run', [args.python, '-X', 'utf8', 'work/publication_axis_v1/analyze.py'])
    if run('axis_derived', [args.python, '-X', 'utf8', str(package / 'derive_tables.py'), '--root', str(root), '--phase', 'axis']):
        index(root, 'publication_axis_v1')
    manuscript = root / 'outputs/manuscript_v1'
    (manuscript / 'tables').mkdir(parents=True, exist_ok=True)
    mapping = list(csv.DictReader((package / 'table_mapping.csv').open(encoding='utf-8-sig')))
    if 'assemble_tables' in selected:
        for row in mapping:
            source = root / row['source']
            target = manuscript / row['output']
            shutil.copy2(source, target)
            row['sha256'] = sha(source)
            row['transformation'] = 'Identical copy from newly reproduced output'
        with (manuscript / 'table_source_manifest.csv').open('w', newline='', encoding='utf-8') as out:
            writer = csv.DictWriter(out, fieldnames=list(mapping[0]))
            writer.writeheader()
            writer.writerows(mapping)
    if run('manuscript_figures', [args.rscript, '--vanilla', 'outputs/manuscript_v1/code/figures.R', 'outputs/manuscript_v1']):
        index(root, 'manuscript_v1')
        (logdir / 'completed.json').write_text(json.dumps(dict(status='EXECUTED_PENDING_REFERENCE_COMPARISON', tables=len(mapping), figures=4, steps=records), indent=2), encoding='utf-8')


if __name__ == '__main__':
    main()
