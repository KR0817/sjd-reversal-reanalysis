"""Verify the external Python runtime without modifying the pinned lock."""
import importlib
import importlib.metadata as md
import json
import re
import sys
from pathlib import Path

out = Path(sys.argv[1]).resolve()
prefix = Path(sys.prefix).resolve()
names = {'python-dateutil': 'dateutil', 'six': 'six', 'tzdata': 'tzdata',
         'numpy': 'numpy', 'pandas': 'pandas', 'h5py': 'h5py'}
rows = []
for line in (out / 'requirements-lock.txt').read_text().splitlines():
    if not line.strip():
        continue
    name, version = re.match(r'([^=]+)==([^ ]+)', line).groups()
    mod = importlib.import_module(names[name])
    observed = md.version(name)
    path = Path(mod.__file__).resolve()
    rows.append({'distribution': name, 'version': observed, 'target_version': version,
                 'file': str(path), 'version_matches': observed == version,
                 'inside_venv': path.is_relative_to(prefix)})
assert sys.prefix != sys.base_prefix
assert len(rows) == 6 and all(x['version_matches'] and x['inside_venv'] for x in rows)
cfg = (prefix / 'pyvenv.cfg').read_text()
assert 'include-system-site-packages = false' in cfg
report = {'status': 'PASS', 'python': sys.version, 'executable': sys.executable,
          'prefix': sys.prefix, 'base_prefix': sys.base_prefix, 'sys_path': sys.path,
          'no_system_site_packages': True, 'packages': rows,
          'provenance': 'New venv; exact hash-locked PyPI install',
          'scope': 'Package import and isolation checks only; no scientific analysis'}
(out / 'python_verification.json').write_text(json.dumps(report, indent=2) + '\n')
print('EXTERNAL_PYTHON_RUNTIME_PASS')
