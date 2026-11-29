from eleven_mixed_min import parts,profile,Y,K
import sys,json
from pathlib import Path
from functools import lru_cache
def solve(q):
 y=tuple(q*v for v in Y);B=[]
 for b in parts(9):
  if max(b)==1:continue
  z,p=profile(b)
  if all(c<=a for c,a in zip(p,y)):B.append((b,p))
 B.sort(key=lambda item:min(r//s for s,r in zip(item[1],y)if s))
 suf=[]
 from math import gcd
 for i in range(len(B)+1):suf.append(tuple(gcd(*(v[j]for b,v in B[i:])) if B[i:]else 0 for j in range(5)))
 count=0
 @lru_cache(None)
 def rec(i,r):
  nonlocal count;count+=1
  if max(r)==0:return ()
  if i==len(B):return None
  if any((v and s%v)or(v==0 and s>0)for s,v in zip(r,suf[i])):return None
  b,p=B[i];m=min(a//v for a,v in zip(r,p)if v)
  for x in range(m,-1,-1):
   s=rec(i+1,tuple(a-x*v for a,v in zip(r,p)))
   if s is not None:return ((b,x),)+s if x else s
  return None
 s=rec(0,y);print(q,'eligible',len(B),'exact nodes',count,'solution',s,flush=True)
 if s:
  f=Path(__file__).parent/'certificate_examples'/('cutless10_sym_full_q%d.json'%q);f.write_text(json.dumps(dict(n=10,k=q*K,m=7381*q,orbits=s),separators=(',',':'))+'\n')
 return s
if __name__=='__main__':
 for x in map(int,sys.argv[1:]):
  if solve(x):break
