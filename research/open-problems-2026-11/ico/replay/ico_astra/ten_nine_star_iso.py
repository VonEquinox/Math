"""Transfer only complete native facet-star exclusions between honest slot bijections of the POSITIVE circuit hypergraph. This standalone star oracle uses no projective ranks, no side information, and no old mandatory-mark tests. Full 30-image mask exclusion also covers charts with extra nonpositive line that changes ranks. Do not transfer ordinary geometry this way."""
from ten_nine_real_native import *
from ten_nine_star_driver import complete
from itertools import chain,product,permutations
from collections import defaultdict
import math
def canon(C):
 co=[0,0]+[1]*9;ij=[tuple(i for i in range(11)if m>>i&1)for m in C]
 while 1:
  si=[(co[i],tuple(sorted((len(z),tuple(sorted(co[t]for t in z)))for z in ij if i in z)))for i in range(11)];s0={r:j for j,r in enumerate(sorted(set(si)))};nc=list(map(s0.get,si))
  if co==nc:break
  co=nc
 parts=[[i for i in range(11)if co[i]==s]for s in sorted(set(co))];ret=None;per=None
 for q in product(*[permutations(s)if i else [s]for i,s in enumerate(parts)]):
  Q=list(chain.from_iterable(q));p=[Q.index(i)for i in range(11)];v=tuple(sorted(sum(1<<p[i]for i in j)for j in ij))
  if ret is None or v<ret:ret,per=v,p
 assert set(per[:2])=={0,1};return ret,per
def go():
 X=json.load(gzip.open(P/'native.gz','rt'));C={i:list(map(int,T[0].split()[1:1+n]))for i,h,n,T,w,g in X};cert=complete();Z={};transfer={};old=P.parent/'ten_eight';O=json.load(gzip.open(old/'degree4_full_native.gz','rt'));oldCert=set()
 for f in [*old.glob('star?.log'),*old.glob('fullstar_e0_*.log')]:
  for l in f.open():
   a=l.split()
   if a and a[0]=='finished'and a[-1]=='NONE':
    i=int(a[1]);n=int(a[3]);assert int(a[7])==sum(math.comb(12,k)*math.comb(n-12,n-30-k)for k in range(min(1,n-30)+1));oldCert.add(i)
 for i in oldCert:
  r=O[str(i)][0][1].split();n=int(r[1]);v=list(map(int,r[2:2+n]));k,pm=canon(v);Z[k]=('old8',i,pm,v)
 for i in cert:
  if len(C[i])>35:continue
  k,pm=canon(C[i]);Z[k]=('here9',i,pm,C[i])
 for i,h,n,T,w,g in X:
  if i in cert or h!=12:continue
  k,pm=canon(C[i]);
  if k in Z:
   a,j,p,oldC=Z[k];inv=[p.index(t)for t in pm];assert {sum(1<<inv[t]for t in range(11)if m>>t&1)for m in C[i]}==set(oldC);transfer[i]=[a,j,inv]
 dest=P/'star_transfer.json';dest.write_text(json.dumps(transfer,separators=(',',':')));print('exact C-only star transfers',len(transfer),'source labels',list(transfer),flush=True)
if __name__=='__main__':go()
