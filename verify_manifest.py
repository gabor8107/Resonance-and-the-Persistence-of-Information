"""Verify the clean release tree against SHA256SUMS.txt (Python standard library)."""
from pathlib import Path
import hashlib, sys
root = Path(__file__).resolve().parent
manifest = root / 'SHA256SUMS.txt'
expected = {}
for line in manifest.read_text(encoding='utf-8').splitlines():
    digest, name = line.split('  ', 1)
    expected[name] = digest
actual = {p.relative_to(root).as_posix(): p for p in root.rglob('*')
          if p.is_file() and p != manifest}
errors = []
for name, digest in expected.items():
    if name not in actual:
        errors.append('MISSING: ' + name)
    elif hashlib.sha256(actual[name].read_bytes()).hexdigest() != digest:
        errors.append('CHANGED: ' + name)
for name in sorted(set(actual) - set(expected)):
    errors.append('UNEXPECTED: ' + name)
if errors:
    print('\n'.join(errors))
    sys.exit(1)
print(f'OK: {len(expected)} files match the release manifest.')
