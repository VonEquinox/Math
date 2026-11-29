from pathlib import Path
from itertools import permutations
import json,sys
from collections import Counter
d=Path(__file__).resolve().parent;p=d.parent;root=p.parents[1];out=p/'positive_real_spectrum';C=[]
def add(k,R,src):
 if not all(len(c)==7 and sum(c)==2*z for z,c in R):return
 V=[sum(sum(c[i]for i in range(6)if s>>i&1)==z for z,c in R)for s in range(64)];assert V[0]==0
 R=tuple((D,tuple(c))for D,c in R);C.append((k,R,src,tuple(V)))
for suff in ('strict_spectrum_release','spectrum_release'):
 for a in json.loads((p/suff/'certificates.json').read_text())['blocks']:
  k=a['k']
  if k<=13:add(k,[(1,c)for c,t in a['hyperplanes']for i in range(t)],suff+str(k))
for f in list(out.glob('*.json'))+list((p/'positive_spectrum').glob('k*.json')):
 z=json.loads(f.read_text());k=z['k']
 if k<=13:add(k,z['planes']if 'planes'in z else [(1,c)for c in z['rows']],f.name)
for f in (root/'small').glob('upper-*weight1.json'):
 a=f.name.split('-');k=int(a[1]);
 if k<=13:
  obj=json.loads(f.read_text());add(k,[(1,[1-int(s)for s in c])for c,t in obj.items()for _ in range(t)],f.name)
f=root/'small/upper-7-18-affine.json';a=json.loads(f.read_text());add(7,[(v['b'],v['a']+[2*v['b']-sum(v['a'])])for v in a['hyperplanes']],f.name)
jobs=[];meta=[];seen=set();target={4:11,5:13,6:15,8:20,9:23,13:32}
for j,(kk,R,z,h)in enumerate(C):
 k=kk+1
 if k not in target:continue
 for strict in(0,1):
  for q in range(1,64):
   if min(q.bit_count(),7-q.bit_count())!=2 or(strict and h[q]):continue
   n=target[k]-len(R)
   if n not in(1,2)or min(h[i] for i in range(1,64)if i!=q)<k-n:continue
   A=sum(1<<i for i in range(1,64)if i!=q and h[i]<k);L=sum(1<<i for i in range(1,64)if i!=q and h[i]<k-1);key=(k,n,strict,q,A,L)
   if key in seen:continue
   seen.add(key);jobs.append((len(jobs),k,len(R),n,strict,q,A,L));meta.append((k,R,z,q))
(d/'extend.jobs').write_text(''.join(' '.join(map(str,j))+'\n'for j in jobs));(d/'extend.input.json').write_text(json.dumps(meta));print('genuine single augmentation jobs',len(jobs))
