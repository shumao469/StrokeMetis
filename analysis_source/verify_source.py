from pathlib import Path
import hashlib
import json

root = Path(__file__).resolve().parent
manifest = json.loads((root / 'MANIFEST_SHA256.json').read_text(encoding='utf8'))
for entry in manifest['files']:
    path = root / entry['path']
    if not path.resolve().is_relative_to(root):
        raise SystemExit('Invalid source path')
    data = path.read_bytes()
    if len(data) != entry['bytes'] or hashlib.sha256(data).hexdigest() != entry['sha256']:
        raise SystemExit(f'Source verification failed: {entry["path"]}')
    if path.suffix == '.py':
        compile(data, str(path), 'exec')
print(f'Verified {len(manifest["files"])} source files')
