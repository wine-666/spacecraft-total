"""Read-only checksum validation for the published R4 engineering files."""
from pathlib import Path
import hashlib
import sys

root = Path(__file__).resolve().parent
records = (root/'SHA256SUMS.txt').read_text('utf8').splitlines()
bad = []
for record in records:
    digest, name = record.split('  ',1)
    p = (root/name).resolve()
    if not p.is_relative_to(root) or not p.is_file():
        bad.append('missing: '+name)
        continue
    with p.open('rb') as f:
        if hashlib.file_digest(f, 'sha256').hexdigest()!=digest:
            bad.append('changed: '+name)
print(f'Checked {len(records)} files, {len(bad)} issues.')
for msg in bad:
    print(msg)
sys.exit(1 if bad else 0)
