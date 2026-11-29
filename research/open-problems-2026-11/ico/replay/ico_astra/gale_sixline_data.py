'''Bind the canonical true-rank/actual-circuit structures to the target; raw multiplicities remain recoverable from the provenance file.'''
from itertools import permutations,product,combinations
from pathlib import Path
from collections import Counter
import sys
def go(n,lo,hi,output):
 t=Path(f'/tmp/ico_gall{n}.dat').read_text().splitlines();h=3+int(t[2]);S=[];tri=list(combinations(range(6),3))
 for l in Path(f'/tmp/ico_6red{n}.list').read_text().splitlines():
  r=list(map(int,l.split()));ic,N,z=r[:3]
  if not lo<=N<=hi:continue
  m=[]
  for x in r[3:9]:m.extend(divmod(x,12))
  zero=r[9];ys=set(r[10:]);doubles=[(i,j)for i,j in combinations(range(12),2)if m[i]==m[j]];g=[];p=z;C=[1<<i for i in range(z)];dir=[-1]*z
  for i,k in enumerate(m):g.append(list(range(p,p+k)));p+=k;dir.extend([i//2]*k)
  for a in ys:
   es=[g[i]for i in range(12)if a>>i&1];assert all(es)
   C.extend(sum(1<<v for v in t)for t in product(*es))
  C=sorted(C,key=lambda x:(x.bit_count(),x));idx={v:i for i,v in enumerate(C)};assert N==len(idx)==len(C)and p==11
  pr=[(i,j)for f in g for i,j in combinations(f,2)];gg=[]
  for i,j in pr:gg.append([idx[v^(1<<i|1<<j) if (v>>i^v>>j)&1 else v]for v in C])
  rr=[]
  for q in range(64):
   gmask=[i for i in range(6)if q>>i&1];rr.append(3 if any(not(zero>>ix&1) and all(q>>i&1 for i in u)for ix,u in enumerate(tri))else min(2,len(gmask)))
  S.append((N,ic,C,gg,pr,dir,rr))
 with open(output,'w')as f:
  f.write('\n'.join(t[:h])+'\n'+str(len(S))+'\n')
  for N,ic,C,gg,pr,d,rr in sorted(S):
   print(f'sixr_{ic}',N,*C,len(gg),file=f)
   for p in gg:print(*p,file=f)
   print(len(pr),*(v for q in pr for v in q),file=f);print(*d,*rr,file=f)
 print('target',n,'N',lo,hi,'classes',len(S),flush=True)
if __name__=='__main__':go(*map(int,sys.argv[1:4]),sys.argv[4])
