"""Run the frozen manuscript analyses from explicit preprocessed package inputs."""
from pathlib import Path
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
import shutil
import subprocess
import sys

PACKAGE = Path(__file__).resolve().parent

def sha(path):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1048576), b''):
            digest.update(block)
    return digest.hexdigest()

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run-root', required=True, type=Path)
    parser.add_argument('--rscript', required=True, type=Path)
    parser.add_argument('--rlib', required=True, type=Path)
    parser.add_argument('--validate-only', action='store_true')
    args = parser.parse_args()
    root = args.run_root.resolve()
    if root == PACKAGE or root in PACKAGE.parents or root.is_relative_to(PACKAGE):
        raise ValueError('Run directory must be separate from the package')
    if root.exists():
        raise ValueError('Run directory already exists; choose a new empty location')
    manifest = json.loads((PACKAGE / 'package_manifest.json').read_text())
    for row in manifest['files']:
        path = (PACKAGE / row['path']).resolve()
        if not path.is_relative_to(PACKAGE):
            raise ValueError('Package member escapes package root')
        if not path.is_file() or sha(path) != row['sha256']:
            raise ValueError('Required package file missing or changed: ' + row['path'])
    if args.validate_only:
        print(json.dumps({'status':'PASS_PACKAGE_IDENTITY', 'files':len(manifest['files'])}))
        return
    root.mkdir(parents=True)
    logs = root / 'execution'
    logs.mkdir()
    for row in manifest['staging']:
        dest = (root / row['target']).resolve()
        if not dest.is_relative_to(root):
            raise ValueError('Staging target escapes run root')
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(PACKAGE / row['source'], dest)
    for name in ['outputs/publication_bootstrap_v1','outputs/public_run_v4/single_cell',
                 'outputs/public_run_v7','work/publication_bootstrap_v1']:
        (root / name).mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env.update(R_LIBS_USER=str(args.rlib.resolve()), R_LIBS_SITE=str(root / 'no-site-library'),
               R_LIBS='', PYTHONPATH='', PYTHONNOUSERSITE='1', OPENBLAS_NUM_THREADS='4', OMP_NUM_THREADS='4')
    py = [sys.executable, '-I', '-X', 'utf8']
    rr = [str(args.rscript.resolve()), '--vanilla']
    records = []
    def run(stage, command):
        print(stage, 'START', flush=True)
        started = datetime.now(timezone.utc).isoformat()
        with (logs / (stage + '.log')).open('w',encoding='utf-8') as output:
            result = subprocess.run(list(map(str, command)), cwd=root, env=env,
                                    stdout=output, stderr=subprocess.STDOUT)
        records.append({'stage':stage, 'command':list(map(str, command)), 'started_utc':started,
                        'ended_utc':datetime.now(timezone.utc).isoformat(), 'exit_code':result.returncode})
        (logs / 'stages.json').write_text(json.dumps(records,indent=2)+'\n',encoding='utf-8')
        print(stage, 'END', result.returncode, flush=True)
        if result.returncode:
            raise RuntimeError('Stage failed: ' + stage + '; inspect its log before resuming')
    (logs / 'entry_context.json').write_text(json.dumps({
        'package':str(PACKAGE), 'run_root':str(root), 'python':sys.executable,
        'rscript':str(args.rscript.resolve()),'rlib':str(args.rlib.resolve()),
        'input_entry':'Frozen preprocessed expression/counts and fixed drug-effect matrix',
        'package_manifest_sha256':sha(PACKAGE / 'package_manifest.json')},indent=2)+'\n',encoding='utf-8')
    run('check_drug_matrix', py + ['work/publication_bootstrap_v1/prepare_drugs.py'])
    run('refit_models', rr + [PACKAGE / 'code/refit_models.R', root])
    run('prepare_bootstrap', rr + ['work/publication_bootstrap_v1/prepare_bootstrap.R'])
    run('bootstrap', rr + ['work/publication_bootstrap_v1/run_bootstrap.R'])
    run('downstream', py + [PACKAGE / 'code/downstream/run_downstream.py', '--root', root,
                           '--python', sys.executable, '--rscript', args.rscript.resolve()])
    run('compare_manuscript_tables', py + [PACKAGE / 'code/compare_tables.py', '--root',root])
    (logs / 'completed.json').write_text(json.dumps({'status':'COMPLETE_PREPROCESSED_INPUT_REPRODUCTION',
        'stages':records, 'raw_preprocessing_rerun':False, 'public_release_authorized':False},indent=2)+'\n',encoding='utf-8')

if __name__ == '__main__':
    main()
