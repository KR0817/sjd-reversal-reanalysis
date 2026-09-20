"""Install pinned Windows dependencies into an explicit new target directory."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import urllib.parse
import urllib.request

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--target-dir', type=Path, required=True)
parser.add_argument('--rscript', type=Path, required=True)
parser.add_argument('--python-base', type=Path, default=Path(sys.executable))
parser.add_argument('--rtools-root', type=Path, default=Path('C:/rtools45'))
parser.add_argument('--archive-cache', type=Path)
parser.add_argument('--r-only', action='store_true')
args = parser.parse_args()
here = Path(__file__).resolve().parent
target = args.target_dir.resolve()
if target.exists():
    parser.error('Refusing existing target directory (no files changed)')
if os.name != 'nt':
    parser.error('This exact binary lock requires Windows x86_64')
if not args.rscript.is_file():
    parser.error('Rscript executable missing')
make = args.rtools_root / 'usr/bin/make.exe'
if not make.is_file():
    parser.error('Rtools45 make.exe missing; install Rtools45 before running')
target.mkdir(parents=True)
records = []
env = os.environ.copy()
env.update(PYTHONPATH='', PYTHONNOUSERSITE='1', R_LIBS='',
           R_LIBS_USER=str(target / 'Rlib'), R_LIBS_SITE=str(target / 'no-site-library'))
env['PATH'] = str(make.parent) + os.pathsep + env['PATH']

def run(name, command):
    with (target / (name + '.log')).open('w', encoding='utf-8') as stream:
        proc = subprocess.run(list(map(str, command)), cwd=target, env=env,
                              stdout=stream, stderr=subprocess.STDOUT)
    records.append({'name': name, 'command': list(map(str, command)), 'returncode': proc.returncode})
    (target / 'execution.json').write_text(json.dumps(records, indent=2) + '\n')
    if proc.returncode:
        raise RuntimeError(f'{name} failed; see {target / (name + ".log")}')

for name in ['r_dependency_target.csv', 'requirements-lock.txt']:
    shutil.copyfile(here / name, target / name)
if not args.r_only:
    run('python_venv', [args.python_base, '-m', 'venv', target / 'venv'])
    python = target / 'venv/Scripts/python.exe'
    run('python_install', [python, '-m', 'pip', '--isolated', 'install', '--require-hashes',
        '--only-binary=:all:', '--index-url', 'https://pypi.org/simple',
        '--report', target / 'python_install_report.json', '-r', here / 'requirements-lock.txt'])
    run('python_verify', [python, '-I', here / 'verify_runtime.py', target])
    run('python_check', [python, '-m', 'pip', '--isolated', 'check'])

downloads = target / 'r_downloads'
downloads.mkdir()
rows = json.loads((here / 'r_archives_lock.json').read_text(encoding='utf-8-sig'))
acquired = []
assert len(rows) == 45
for row in rows:
    assert row['status'] == 'downloaded'
    url = row['requested_url']
    parsed = urllib.parse.urlparse(url)
    if parsed.scheme != 'https' or parsed.query:
        raise ValueError('Lock must use stable HTTPS archive URL without query credentials')
    name = Path(parsed.path).name
    cache = args.archive_cache / name if args.archive_cache else None
    if cache and cache.is_file():
        payload = cache.read_bytes()
        acquisition = 'local official archive cache; SHA-256 rechecked'
    else:
        with urllib.request.urlopen(url, timeout=120) as response:
            payload = response.read()
        acquisition = 'official archive URL download; SHA-256 checked'
    if hashlib.sha256(payload).hexdigest() != row['sha256']:
        raise ValueError(f'Archive SHA-256 mismatch: {name}')
    (downloads / name).write_bytes(payload)
    acquired.append({'file': name, 'url': url, 'sha256': row['sha256'],
                     'bytes': len(payload), 'acquisition': acquisition})
(target / 'archive_verification.json').write_text(json.dumps(acquired, indent=2) + '\n')
run('r_install', [args.rscript, '--vanilla', here / 'install_r.R', downloads,
                 target / 'Rlib', here / 'r_dependency_target.csv', target / 'source_build'])
run('r_verify', [args.rscript, '--vanilla', here / 'verify_runtime.R', target / 'Rlib', target])
result = json.loads((target / 'r_verification.json').read_text())
result['provenance'] = 'Fresh installation from 40 official binary and 4 source package archives; cached archive hashes checked'
(target / 'r_verification.json').write_text(json.dumps(result, indent=2) + '\n')
summary = {'status': 'PASS', 'target': str(target), 'archive_count': len(acquired),
           'r_package_count': 44, 'r_fresh_install': True,
           'python_installed_this_invocation': not args.r_only,
           'rtools_root': str(args.rtools_root),
           'scope': 'Dependency installer verification only; no scientific analysis'}
(target / 'verification.json').write_text(json.dumps(summary, indent=2) + '\n')
print(json.dumps(summary, indent=2))
