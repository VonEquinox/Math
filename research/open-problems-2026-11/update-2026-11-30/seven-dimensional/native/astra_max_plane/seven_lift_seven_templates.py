"""Constructive search: mutate a true (6,7,18) cover within the 462 true unit rows and seek 19-sheet (7,7) via a marked cut. This does not provide a negative certificate."""
import numpy as np,json,sys,random
from itertools import permutations
from collections import Counter,deque
from pathlib import Path
from seven_split_lift import run,load,P,D
x=np.array([[(s>>i)&1 for i in range(7)]for s in range(1,64)]);L=set();a=[0]*7
def comp(s,k,p=()):
 if k==1:yield p+(s,);return
 for j in range(s+1):yield from comp(s-j,k-1,p+(j,))
L=list(tuple(1-z for z in b)for b in comp(5,7));X=(x@np.array(L).T==1).T;start=tuple(sorted(L.index(a)for a,m in load(D/'upper-7-18-affine.json').items()for j in range(m)));Q=deque([start]);seen={start};rr=random.Random(71719);sols=[];score=Counter();profiles=set();B=np.array([[(s>>j)&1 for j in range(6)]for s in range(64)])
for u in range(2500):
 if not Q:break
 t=Q.popleft();h=X[list(t)].sum(axis=0);assert min(h)>=7;cand=[]
 for a in set(t):
  h0=h-X[a];bad=h0<7;Z=np.flatnonzero(np.all(X[:,bad],axis=1));ct=list(t);ct.remove(a)
  for b in Z:
   new=tuple(sorted(ct+[int(b)]))
   if new not in seen:seen.add(new);cand.append(new)
 rr.shuffle(cand);Q.extend(cand)
 v=[L[i]for i in t]
 for j in range(7):
  vals=B@np.array([a[:j]+a[j+1:]for a in v]).T;w=sum(max(Counter(v).values())for v in vals.T);fp=(w,tuple(sorted(tuple(sorted(Counter(v).values()))for v in vals.T)));score[w]+=1
  if w<384 or fp in profiles:continue
  profiles.add(fp);sols.append((w,t,j))
print('explored',u,len(seen),'scores',score,'valid scalar classes',len(profiles),flush=True);sols.sort(reverse=True)
for i,(w,t,j)in enumerate(sols):
 C=Counter(L[a]for a in t);q=run(C,j,7,1,1.)
 if i%30==0:print('lift',i,w,flush=True)
 if q:
  Y,h=q;out=dict(n=7,k=7,m=19,source='six-unit-variant',split=j,planes=[dict(den=1,normal=a[:7],mult=v)for a,v in Y.items()if v]);(P/'certificate_examples'/'small7_k7_m19_lift_variant.json').write_text(json.dumps(out,separators=(',',':'))+'\n');print('YES',w,h,flush=True);break
