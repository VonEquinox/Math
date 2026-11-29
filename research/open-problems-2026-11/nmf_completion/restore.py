#!/usr/bin/env python3
"""Materialize (or only verify) the public, uncompressed, public-text code/data books. No imports of research programs, network access or solver execution."""
import argparse,json,hashlib,struct,zlib
from pathlib import Path
ROOT=Path(__file__).resolve().parent
def sha(b):return hashlib.sha256(b).hexdigest()
def names(sub):
 out={}
 for f in sorted((ROOT/sub).glob('inventory-*.jsonl')):
  for ln in f.read_text().splitlines():
   n,d=json.loads(ln);assert n not in out;out[n]=d
 return out
def get(n,db,src):
 t=db[n];h=t['sha256']
 if 'alias' in t:
  other=db[t['alias']];assert 'alias'not in other and other['sha256']==h;t=other
 v=[]
 for file,pos,num in t['parts']:
  p=src/file;assert p.parent==src and p.suffix=='.txt'
  with p.open('rb') as f:f.seek(pos);v.append(f.read(num))
 b=b''.join(v);assert len(b)==t['bytes']and sha(b)==h,(n,len(b),h)
 return b
def safe(out,n):
 p=Path(n);assert not p.is_absolute()and '..'not in p.parts and n!='';q=(out/p).resolve();assert out.resolve()in q.parents;return q
def main():
 a=argparse.ArgumentParser();a.add_argument('--out',type=Path,help='write to new or matching directory; otherwise check only');a.add_argument('--only',choices=('sources','evidence'));o=a.parse_args();cnt=0;total=0
 def give(n,b):
  if o.out:
   p=safe(o.out,n);p.parent.mkdir(parents=True,exist_ok=True)
   if p.exists():assert p.is_file()and p.read_bytes()==b,('will not overwrite mismatching file',n)
   else:p.write_bytes(b)
  return len(b)
 for sub in ([o.only]if o.only else['sources','evidence']):
  db=names(sub)
  for n in db:b=get(n,db,ROOT/sub);total+=give(n,b);cnt+=1
  if sub=='evidence':
   gz=json.loads((ROOT/sub/'gzip-reconstruction.json').read_text())
   for n,(raw,header,level,ch,plainhash)in gz.items():
    b=get(raw,db,ROOT/sub);assert sha(b)==plainhash and level is not None
    enc=zlib.compressobj(level,zlib.DEFLATED,-15);c=bytes.fromhex(header)+enc.compress(b)+enc.flush()+struct.pack('<II',zlib.crc32(b),len(b)&0xffffffff)
    assert sha(c)==ch,(n,'deflate writer differs');total+=give(n,c);cnt+=1
 print('PASS text volumes, offsets, aliases and exact hashes. Named files',cnt,'materialized bytes incl aliases/gzip',total,'mode','write'if o.out else'check only')
if __name__=='__main__':main()
