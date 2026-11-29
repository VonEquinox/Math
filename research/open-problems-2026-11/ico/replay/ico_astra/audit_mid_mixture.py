from even_rank_one import *
from near_symmetric_support import E,D
import subprocess as sp,tempfile
def audit():
 k=json.loads((here/'midpoint_mixed_exact.json').read_text());extras=json.loads((here/'even_size_duals.json').read_text());cases=[(x['side'],0,x['good'],x['bad'],x['ngood'],x['demand'],x['terms'])for x in k]+[(x['side'],x['t'],x['maxload'],-1,11,x['demand'],x['terms'])for x in extras]
 T={};S=load(False)
 for o,(s,t,gg,bb,ng,demand,rules)in enumerate(cases):
  d=0
  for ps,w in rules:
   if len(ps)==2:
    (i,j),(a,b)=ps;assert sign(sub(mul(S[i][j],S[a][b]),mul(S[i][b],S[a][j])))>0
   orb={tuple(sorted((g[i],g[32+j])for i,j in ps))for g in G};d+=len(orb)*len(ps)*w
   for r in orb:
    if len(r)==1:r=(r[0],r[0])
    if r not in T:T[r]=[0]*len(cases)
    T[r][o]+=w
  assert d==demand
 sm=[sum(1<<j for j,x in enumerate(r)if x!=O)for r in S];pool={(1<<30)-1}
 for r in sm:pool|={a&r for a in pool}
 tool='/tmp/ico_mid_mixck';sp.run(['g++','-std=c++17','-O3','-march=native',str(here/'verify_mixed_loads.cpp'),'-o',tool],check=True)
 with tempfile.TemporaryFile(mode='w+t')as f:
  print(len(T),len(cases),len(pool),file=f);print(*sm,file=f)
  for P in (road,vc):print(*(1<<i|1<<j for i,j in P),file=f)
  for item in cases:print(*item[:6],file=f)
  for (p,q),w in T.items():print(*p,*q,*w,file=f)
  for c in pool:print(c,file=f)
  f.seek(0);sp.run([tool],stdin=f,check=True)
if __name__=='__main__':audit()
