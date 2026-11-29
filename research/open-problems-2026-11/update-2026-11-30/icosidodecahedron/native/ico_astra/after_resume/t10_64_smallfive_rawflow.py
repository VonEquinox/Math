"""Use forced raw zeros of each of four true small-axis slots, rather than
merely the maximal submatrix cover, to constrain its original large-axis
raw nonzero support. Works at all surviving boundary pencil parameters."""
from t10_small5_q16_atlas import *
from original_eleven_cone_game import A
from t10_colored_receiver import raw
from itertools import combinations
from collections import Counter
import json
X=json.loads((P/'t10_small5_q16_candidates.json').read_text())
E0=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
def node(m):
 u=set()
 for j,(a,b)in enumerate(E0):
  if m>>j&1:u.add(a);u.add(b)
 return u
def flow(m):
 j=[j for j,a in enumerate(E0)if m>>j&1];D={k:[]for k in range(6)}
 for i in j:a,b=E0[i];D[a].append((b,i));D[b].append((a,i))
 for i in j:
  a,b=E0[i];u={a};r=[a]
  for t in r:
   for x,k in D[t]:
    if k!=i and x not in u:r.append(x);u.add(x)
  if b not in u:return False
 return True
U=(1<<32)-1
p=[sum(1<<i for i,x in enumerate(a)if x>0)for a in A];q=[sum(1<<i for i,x in enumerate(a)if x<0)for a in A]
def out(m):
 return sum(1<<i for i,v in enumerate(zip(p,q))if m&(v[0]|v[1]))
@lru_cache(None)
def prop(m,e):
 while True:
  u=m
  for i,(a,b)in enumerate(zip(p,q)):
   if e>>i&1:continue
   if not m&a:m&=~b
   if not m&b:m&=~a
  if u==m:return m
ct=Counter();outs=set();XX=0
for d,i,b,c,f,z,idx,dim,flag in X:
 y=d^f;assert y.bit_count()==1 and flag
 j=y.bit_length()-1
 for gg in z:
  r=[raw[j] if g<0 else U^g for g in gg]
  assert len(r)==4 and all(r)
  s=(r[0]&r[1],r[2]&r[3],r[0]&r[2],r[1]&r[3])
  cap=((1<<30)-1)^d
  for e in s:cap&=out(e)
  ct['max possible receiving supports',cap.bit_count()]+=1
  if cap.bit_count()<6:continue
  for n in range(6,min(8,cap.bit_count())+1):
   for zz in combinations([j for j in range(30)if cap>>j&1],n):
    m=sum(1<<j for j in zz)
    if not flow(m) or len(node(m|d))<6:continue
    if not all(m&out(prop(a,m))==m for a in s):continue
    outs.add((d,m))
print('five-group 2×2 physically forced omission vs receiver coflow',dict(ct),'actual still open raw ext pairs',len(outs),Counter(m.bit_count()for d,m in outs),flush=True)
(P/'t10_64_raw_size5_receiver_pairs.json').write_text(json.dumps(sorted(outs),separators=(',',':'))+'\n')
