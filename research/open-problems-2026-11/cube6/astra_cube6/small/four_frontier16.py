"""Independently verify the four-dimensional unmatched five-defect case,
then seek a direct all-point witness of four genuine non-unit traces at m16.
This is stability in 3D contractions, not a value of the 6D covering function."""
from itertools import combinations_with_replacement as cwr, combinations,permutations
from collections import Counter
from pathlib import Path
import json,sys,numpy as np
R=[int(s) for s in open('raw4-catalogue.txt')];w=lambda r:3*(r&31).bit_count()+(r>>5).bit_count();E=list(combinations(range(5),2));i,j=map(np.array,zip(*E));L=np.asarray([[int(k in e) for e in E] for k in range(5)],np.int16);A=lambda h:np.array([h>>p&1 for p in range(15)],np.int16)
H=[A(m) for m in R if w(m)==9];J=[A(m) for m in R if w(m)==8];b=np.stack([x+y for x,y in cwr(J,2)]);hits=0;cases=0
for x in cwr(range(len(H)),3):
 t=sum(H[i] for i in x)+b;d=7-t[:,:5];z=d[:,i]+d[:,j]+t[:,5:]-7;n=(z.min(1)>=0)&(z%2==0).all(1)&((z@L.T)==2*d).all(1)&(z.sum(1)==22);hits+=n.sum();cases+=len(t)
assert hits==0 and cases==402600;print('PASS projected 4D 16/7 excludes all',cases,'five nonunit boundary cases (3 w9 + 2 w8 + 11 true cuts); at most four nonunit true planes',flush=True)
if '--search' not in sys.argv:sys.exit()
maxR=[r for r in R if not any(r!=h and not(r&~h) for h in R)];assert len(maxR)==95
opts={z:[r for r in R if r!=z and not(r&~z) and w(r)<12 and w(r)>=4] for z in maxR};reps=set();Eidx={e:j for j,e in enumerate(E)};perm=[]
for s in permutations(range(5)):
 a=list(s)+[5+Eidx[tuple(sorted([s[i],s[j]]))] for i,j in E];perm.append({z:sum(1<<a[i] for i in range(15) if z>>i&1) for z in maxR})
q=open('local4-raw-7-15.dat');next(q)
for l in q:
 a=tuple(sorted(map(int,l.split())));reps.add(min(tuple(sorted(s[r] for r in a)) for s in perm))
assert len(reps)==14
for aa in sorted(reps):
 for h in sorted(maxR,key=w,reverse=True):
  a=list(aa)+( [h]);hc=[sum(r>>i&1 for r in a)-7 for i in range(15)];dn=4-sum(w(r)<12 for r in a);raw=[]
  for k,z in enumerate(a):
   if w(z)!=12:continue
   for t in opts[z]:
    drop=tuple(i for i in range(15) if (z&~t)>>i&1)
    if all(hc[i] for i in drop):raw.append((k,t,drop))
  raw.sort(key=lambda r:(len(r[2]),r[0]));avail=[]
  def dfs(st,nn,used):
   if not nn:return a.copy()
   if len({x[0] for x in raw[st:] if x[0] not in used})<nn:return
   for p in range(st,len(raw)):
    k,t,drop=raw[p]
    if k in used or not all(hc[i] for i in drop):continue
    orig=a[k];a[k]=t
    for i in drop:hc[i]-=1
    ans=dfs(p+1,nn-1,used|{k})
    if ans:return ans
    a[k]=orig
    for i in drop:hc[i]+=1
  res=dfs(0,dn,set())
  if res:
   assert len(res)==16 and sum(w(x)<12 for x in res)==4 and min(sum(x>>i&1 for x in res) for i in range(15))>=7
   open('four16-four-raw.json','w').write(json.dumps(res)+'\n');print('WITNESS four sharp nonunit',res,flush=True);sys.exit()
