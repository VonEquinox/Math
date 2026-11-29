"""Export finite, typed original-cell rectangle families. Geometric optional positives never forced; label 'group' is its ACTUAL failed-target occupancy."""
from polar_rankone_joint import profiles,G,S,dd,h
from refined_cnf import O,mul,sub,sign
from itertools import combinations
from pathlib import Path
from functools import lru_cache
import json,sys
@lru_cache(None)
def bads():
 E=[(i,j)for i,r in enumerate(S)for j,x in enumerate(r)if x!=O]
 return [[b for b,(p,q)in enumerate(E[:a])if i!=p and j!=q and sign(sub(mul(S[i][j],S[p][q]),mul(S[i][q],S[p][j])))>0]for a,(i,j)in enumerate(E)]
def export(D,dest):
 G0=[g for g in G if {g[j]for j in D}==set(D)];P=profiles(D);Y0=dd([],'/tmp/ico_polar_dd')[0];YD=dd(D,'/tmp/ico_polar_dd')[0];crop=lambda t,g:sum(1<<g[j]for j in D if t>>j&1)
 P=sorted({min(tuple(sorted(crop(t,g)for t in p))for g in G0)for p in P});key='_'.join(map(str,D));X=json.loads((h/f'polar_rankone_joint_{key}.json').read_text());E=[(i,j)for i,r in enumerate(S)for j,x in enumerate(r)if x!=O];es=set(E);W={};ix=0
 while es:
  i,j=min(es);o={(g[32+i],g[j])for g in G0};assert o<=es;es-=o
  for t in o:W[t]=X['w'][ix]
  ix+=1
 ww=[W[e]for e in E];assert sum(ww)==X['total'];B=bads();De=sum(1<<j for j in D);U=(1<<32)-1;full=sorted({0}|{t for p in P for t in p});idx={t:i for i,t in enumerate(full)};R={};M={}
 for t in full:
  ls=sorted(set((r,c&((U^De)|t))for r,c in (YD if not t else Y0)if not(t&~c) and c&((U^De)|t)));rows=[]
  for r,c in ls:
   vals=(k for k,(i,j)in enumerate(E)if (r>>i)&(c>>j)&1);e=list(vals);rows.append((sum(ww[k]for k in e),e))
  R[t]=rows;M[t]=max([0]+[a for a,e in rows])
 with open(dest,'w')as f:
  print(len(E),len(full),len(P),file=f)
  for w,b in zip(ww,B):print(w,len(b),*b,file=f)
  for t in full:
   print(t,M[t],len(R[t]),file=f)
   for a,e in R[t]:print(a,len(e),*e,file=f)
  for p in P:print(11-len(p),*[p.count(t)for t in full[1:]],file=f)
 print('full physical profile orbits',len(P),'label types',len(full),'row catalog counts',sum(map(len,R.values())),'D',D,flush=True)
if __name__=='__main__':export(tuple(map(int,sys.argv[2:])),sys.argv[1])
