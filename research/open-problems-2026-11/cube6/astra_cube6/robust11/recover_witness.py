"""Reverse native integral Walsh solutions to 27 hyperplanes; all signed target checks use original x in {0,1}^6."""
from pathlib import Path
from itertools import product
import sys
p=Path(sys.argv[1]); st=Path(sys.argv[2]);logs=st.read_text().splitlines()
w=[i for i,a in enumerate(logs)if a.startswith('SAT ')];assert len(w)==1
_,tid,cid=map(str,logs[w[0]].split());tid=int(tid);cid=int(cid);b=next(x for x in Path(str(p)+'-upper.in').read_text().splitlines() if tuple(map(int,x.split()[:2]))==(tid,cid)); ids=list(map(int,b.split()[2:]))
planes=list(x for x in product(range(6),repeat=7) if sum(x)==5);assert len(planes)==462;vs=[planes[i]for i in ids]
for line in logs[w[0]+1:]:
 s=line.split()
 if s[0]=='TOTAL':break
 c=s[0];z,k=map(int,(s[1],s[-1]));q=[int(bool(z&(1<<j)))for j in range(7)]
 if c=='E': q=[1-t for t in q]
 else: q[int(s[2])]=3 if c=='Y' else 2
 assert sum(q)==5;vs.extend([q]*k)
assert len(vs)==27
def evaluate(vs):
 out={}
 for v in product((0,1),repeat=6):
  x=sum(t<<j for j,t in enumerate(v));s=x if x.bit_count()<=3 else 127^x;out[s]=sum(sum(t*(1-u)for t,u in zip(v,b))==1 for b in vs)
 return out
if len(sys.argv)>3:
 raw=Path(sys.argv[3]);expected=evaluate([list(map(int,v))for v in raw.read_text().split()]);assert expected==evaluate(vs)
else:
 line=next(x for x in Path(str(p)+'-targets.in').read_text().splitlines()if int(x.split()[0])==tid);ls=line.split();requested={v:11-(v==1)for v in range(1,128)if v.bit_count()<=3};requested[0]=0
 for y in ls[ls.index('P')+1:ls.index('H')]:
  if y!='T':requested[int(y)]+=1
 assert requested==evaluate(vs)
print('PASS 27 true planes exact on all 64 original cube x, including the signed target.',*[ ''.join(map(str,v)) for v in vs])
