"""Download official third-party inputs and verify their frozen SHA-256 digests."""
import argparse
import hashlib
import json
from pathlib import Path
import urllib.request

ROOT = Path(__file__).resolve().parent

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory', type=Path, default=ROOT/'study'/'admission'/'inputs')
    args = parser.parse_args()
    sources = json.loads((ROOT/'study/admission/inputs/sources.json').read_text(encoding='utf-8'))
    args.directory.mkdir(parents=True, exist_ok=True)
    for name, spec in sources.items():
        dest = args.directory/name
        if dest.exists():
            if hashlib.sha256(dest.read_bytes()).hexdigest() != spec['sha256']:
                raise ValueError(f'Existing file has a different hash: {name}; move it aside before retrying')
            print(f'Verified existing {name}')
            continue
        request = urllib.request.Request(spec['url'], headers={'User-Agent':'shared-record-admission-input-fetcher'})
        with urllib.request.urlopen(request, timeout=90) as response:
            payload = response.read()
        if hashlib.sha256(payload).hexdigest() != spec['sha256']:
            raise ValueError(f'Official download differs from frozen input: {name}; no file was saved')
        with dest.open('xb') as stream:
            stream.write(payload)
        print(f'Downloaded and verified {name} ({len(payload)} bytes)')

if __name__ == '__main__':
    main()
