from hashlib import sha256
import json
from pathlib import Path

root = Path(__file__).resolve().parent
manifest = json.loads((root / 'MANIFEST_SHA256.json').read_text(encoding='utf-8'))
for entry in manifest['files']:
    path = root / entry['path']
    blob = path.read_bytes()
    if sha256(blob).hexdigest() != entry['sha256'] or len(blob) != entry['bytes']:
        raise SystemExit(f'Archive verification failed: {path.name}')
    if path.suffix == '.py':
        compile(blob, path.name, 'exec')
print(f'Verified {len(manifest["files"])} archive files and Python syntax.')
