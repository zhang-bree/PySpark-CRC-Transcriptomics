# Import or seal an explicitly provided local service cache, never publish it.
from pathlib import Path
from hashlib import file_digest
from shutil import copy2
import argparse,json

def digest(path):
    with path.open('rb') as f:return file_digest(f,'sha256').hexdigest()
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path)
    parser.add_argument('target',type=Path)
    parser.add_argument('--seal',action='store_true')
    opts=parser.parse_args()
    reference=json.loads(Path(__file__).with_name('stage3_cache_lock.json').read_bytes())
    source=opts.source
    files={name:source/name for name in reference}
    absent=[name for name,p in files.items() if not p.is_file()]
    if absent: parser.error('Missing local DAVID/STRING cache files: '+', '.join(absent))
    measured={name:digest(p) for name,p in files.items()}
    if opts.seal:
        (source/'cache_sha256.json').write_text(json.dumps(measured,indent=2)+'\n',encoding='utf8')
    else:
        manifest=source/'cache_sha256.json'
        expected=json.loads(manifest.read_bytes()) if manifest.is_file() else reference
        if measured!=expected: parser.error('DAVID/STRING cache SHA-256 mismatch.')
        for name,p in files.items():
            dest=opts.target/name
            dest.parent.mkdir(parents=True,exist_ok=True)
            copy2(p,dest)
        (opts.target/'cache_sha256.json').write_text(json.dumps(measured,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':main()
