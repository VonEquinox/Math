"""Restore or verify the two frozen DRAT certificates individually."""
import argparse, base64, hashlib, json
from pathlib import Path
p=Path(__file__).resolve().parent
ap=argparse.ArgumentParser()
ap.add_argument('--out',type=Path,default=None,help='Directory for the restored proofs; omit to verify only')
a=ap.parse_args()
for name,r in json.loads((p/'manifest.json').read_text()).items():
    width=0; digest=hashlib.sha256(); parts=[]
    for info in r['parts']:
        b=base64.b64decode((p/name/info['name']).read_bytes().strip(),validate=True)
        assert (len(b),hashlib.sha256(b).hexdigest())==(info['bytes'],info['sha256']), info['name']
        width+=len(b);digest.update(b)
        if a.out is not None: parts.append(b)
    assert (width,digest.hexdigest())==(r['bytes'],r['sha256']),name
    if a.out is not None:
        a.out.mkdir(parents=True,exist_ok=True); out=a.out/name
        if not out.exists():out.write_bytes(b''.join(parts))
        else: assert hashlib.sha256(out.read_bytes()).hexdigest()==r['sha256'],f'different existing file: {out}'
    print('PASS',name,width,digest.hexdigest())
