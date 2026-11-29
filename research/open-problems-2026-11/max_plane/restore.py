#!/usr/bin/env python3
"""Materialize the readable sources, proof inputs and certificates in an empty folder.
Usage: python restore.py DEST [--prefix astra_max_plane/...] [--verify-only]
No network, no solver. NumPy is optional except for the two explicitly numeric NPZ fixtures.
"""
import argparse,gzip,hashlib,io,json,os
from pathlib import Path
from functools import lru_cache
P=Path(__file__).resolve().parent
def parse():
 for f in sorted((P/'metadata').glob('restore-index-*.jsonl')):
  for l in f.read_text(encoding='utf8').splitlines():
   if l:yield json.loads(l)
@lru_cache(maxsize=12)
def read(f):return(P/f).read_bytes()
def frag(f,x,n):
 b=read(f)[x:x+n];assert len(b)==n;return b
def records(loc):
 for f,x,n in loc:
  for l in frag(f,x,n).splitlines():
   if l:yield json.loads(l)
def unpack(r,assembled):
 op=r['kind'];loc=r['location'];p=r['path']
 if op=='copy':return read(loc)
 if op=='slice':return frag(loc,r['at'],r['bytes'])
 if op=='gzip-existing':return gzip.compress(assembled[loc],mtime=0)
 if op=='text-records':return ''.join(v['text']for i,v in enumerate(records(loc))if v['path']==p and v['part']==i).encode()
 assert op=='json-records';root=None;seen=False
 for x in records(loc):
  assert x['path']==p;at=x['at'];v=root
  for k in at[:-1]:v=v[k]
  if 'value'in x or 'container'in x:
   w=x['value']if'value'in x else ({} if x['container']=='dict' else [None]*x['length'])
   if at:v[at[-1]]=w
   else:root=w;seen=True
  else:
   w=v[at[-1]]if at else root
   if 'updates'in x:w.update(x['updates'])
   else:i=x['start'];w[i:i+len(x['values'])]=x['values']
 assert seen
 if r.get('format')=='npz':
  import numpy as np
  q=io.BytesIO();np.savez_compressed(q,**{k:np.array(v['rows'],dtype=v['dtype']).reshape(v['shape'])for k,v in root.items()});return q.getvalue()
 b=(json.dumps(root,ensure_ascii=False,separators=(',',':'))+'\n').encode();return gzip.compress(b,mtime=0)if r.get('gzip')else b
def main():
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('dest',type=Path);ap.add_argument('--prefix',default='');ap.add_argument('--verify-only',action='store_true');a=ap.parse_args();F=list(parse())
 if not a.verify_only:
  a.dest.mkdir(parents=True,exist_ok=True)
  if any(a.dest.iterdir()):ap.error('Destination must be empty; nothing was overwritten.')
 n=0;deferred={x['location']for x in F if x['kind']=='gzip-existing'};keep={}
 for r in F:
  name=r['path']
  if not name.startswith(a.prefix)and name not in deferred:continue
  rp=Path(name);assert not rp.is_absolute()and '..'not in rp.parts
  b=unpack(r,keep)
  if name in deferred:keep[name]=b
  if not name.startswith(a.prefix):continue
  if not a.verify_only:
   p=a.dest/rp;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(b)
   if p.suffix=='.sh':p.chmod(0o755)
  n+=1
 print('Verified readable reconstruction metadata and',n,'payloads.'if a.verify_only else 'payloads restored to '+str(a.dest))
if __name__=='__main__':main()
