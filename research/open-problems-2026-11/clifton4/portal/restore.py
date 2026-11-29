"""Unpack the ordinary, readable proof/code/raw-data volumes and check their entire original file tree.
This parser never executes research code or extracts external links. Python 3.9+."""
import argparse,base64,hashlib,json,pathlib,re,zlib
P=argparse.ArgumentParser();P.add_argument('--out',type=pathlib.Path,required=True)
P.add_argument('--verify-only',action='store_true',help='check every embedded field and the tree without writing');args=P.parse_args()
root=pathlib.Path(__file__).resolve().parent
meta=dict(line.split(' ',1)for line in (root/'SNAPSHOT.txt').read_text().splitlines())
obj={};tag=b'@@RECORD '
for d in ['data','code']:
 for v in sorted((root/d).glob('卷*.md')):
  with v.open('rb')as f:
   while line:=f.readline():
    if not line.startswith(tag):continue
    r=json.loads(line[len(tag):]);p=r['p'];u=pathlib.PurePosixPath(p)
    assert not u.is_absolute() and '..'not in u.parts and p==str(u) and p
    z=f.read(r['l']);assert len(z)==r['l'];assert f.readline()==b'\n'
    if p not in obj:obj[p]={'e':r['e'],'n':r['n'],'z':r['z'],'s':r['s'],'B':{}}
    x=obj[p];assert all(x[k]==r[k]for k in ('e','n','z','s')) and 0<=r['i']<r['n']and r['i']not in x['B'];x['B'][r['i']]=z
assert len(obj)==int(meta['files']), (len(obj),meta['files'])
total=0;H=hashlib.sha256()
for p,x in sorted(obj.items()):
 assert len(x['B'])==x['n']
 b=b''.join(x['B'][i]for i in range(x['n']))
 if x['e']=='z64':b=zlib.decompress(base64.b64decode(b,validate=True))
 else:assert x['e']=='text'
 h=hashlib.sha256(b).hexdigest();assert h==x['s'] and len(b)==x['z'],p
 total+=len(b);H.update(h.encode()+b'  '+p.encode()+b'\n')
 if not args.verify_only:
  dest=(args.out/p).resolve();safe=args.out.resolve();assert dest.is_relative_to(safe) and dest!=safe;dest.parent.mkdir(parents=True,exist_ok=True)
  if dest.exists():assert dest.is_file()and hashlib.sha256(dest.read_bytes()).hexdigest()==h,'Refusing to overwrite a different file: '+p
  else:dest.write_bytes(b)
assert total==int(meta['bytes']) and H.hexdigest()==meta['sha256-tree']
print('PASS',len(obj),'files,',total,'bytes; SHA256-tree',H.hexdigest())
