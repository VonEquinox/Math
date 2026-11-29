"""Enumerate the 2629 maximal 5-cube masks; exact two-sheet trades generate other distinct 26-sheet 11-covers to try for lifting. No completeness claimed!"""
from pathlib import Path
from itertools import permutations,combinations
from collections import Counter
import numpy as np,random,json,sys,time
p=Path(__file__).resolve().parent;r=random.Random(687);S={};masks=[]
def mask(d,a):return sum(1<<s for s in range(1,32)if sum(v for i,v in enumerate(a)if s>>i&1)==d)
for l in(p.parents[2]/'astra_clifton4/real_orbits5.tsv').read_text().splitlines():
 d,*aa,m=map(int,l.split())
 for a in set(permutations(aa)):S[mask(d,a)]=(d,a)
ms=sorted(S);assert len(ms)==2629;ix={m:i for i,m in enumerate(ms)};ns=np.array(ms,dtype=np.uint32)
orig=json.loads((p.parents[1]/'small/five-small-witnesses.json').read_text())['11'];rows=tuple(sorted(ix[mask(d,a)]for d,a,w in orig for _ in range(w)))
seen={rows};Q=[rows];output=[];ct=0;beg=time.time();fn='five-bases-for-lift.json'
def unpack(rows):return [(S[ms[i]][0],S[ms[i]][1],k)for i,k in Counter(rows).items()]
while Q and len(output)<int(sys.argv[1]):
 at=r.randrange(len(Q));T=Q.pop(at);output.append(unpack(T));ct+=1
 if ct%5==0 or ct==1:(p/fn).write_text(json.dumps(output,separators=(',',':')));print('covers',ct,'frontier',len(Q),'seen',len(seen),'seconds',round(time.time()-beg,1),flush=True)
 H=[sum(ms[x]>>s&1 for x in T)for s in range(32)];assert min(H[1:])>=11;one=sum(1<<s for s,h in enumerate(H)if 0<s and h==11);two=sum(1<<s for s,h in enumerate(H)if 0<s and h==12)
 pairs=list(set(tuple(sorted(v))for v in combinations(T,2)));r.shuffle(pairs);nn=0
 for x,y in pairs:
  a,b=ms[x],ms[y];rr=list(T);rr.remove(x);rr.remove(y);tw=one&a&b;once=(one&(a|b))|(two&a&b);allidx=np.flatnonzero((ns&tw)==tw);arr=ns[allidx];pairs2=[]
  for j in range(len(arr)):
   missing=once&~int(arr[j]);hits=np.flatnonzero((arr[j:]&missing)==missing)
   for u in hits: pairs2.append((int(allidx[j]),int(allidx[j+u])))
  r.shuffle(pairs2)
  for x0,y0 in pairs2:
   n=tuple(sorted(rr+[x0,y0]));
   if n in seen:continue
   seen.add(n);Q.append(n);nn+=1
   if nn>=40:break
  if nn>=40:break
(p/fn).write_text(json.dumps(output,separators=(',',':')));print('sample done',len(output),'seen',len(seen))
