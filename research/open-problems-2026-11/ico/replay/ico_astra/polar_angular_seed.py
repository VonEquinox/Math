"""Enumerate polar planar dictionaries with exactly three deficient slots; independent stress-line audit and seeded rigorous CSP. Restrict *only* genuine strong conclusions on what can still fail."""
from polar_capacity_census import reps
from polar_dd_audit import dd,S,A,B,I
from polar_value_capacity import pre
from polar_line_residual import ker
from gale_full_vertex_space import ref,O
from collections import Counter,defaultdict
from itertools import combinations
from pathlib import Path
import json,sys
here=Path(__file__).resolve().parent
def groups(v):
 E=[m for m in v if m.bit_count()<3];q=sum(1 for m in E if m.bit_count()==1);W={m for m in E if m.bit_count()==2};out=[]
 while W:
  t={min(W)}
  while True:
   ns={x for x in W if any(x&y for y in t)}|t
   if ns==t:break
   t=ns
  W-=t;out.append(t)
 return q,sorted(map(len,out))
def build():
 # Cross-check exact prestress: every local two-equation map injects to a 2-dimensional stress plane.
 Z=list(zip(*ker(list(zip(*A)))));T=reps(3);O0,N=dd([],'/tmp/ico_polar_dd')
 pats={};lines={}
 for d,w in T:
  skip=sum(1<<j for j in d);common=any(not(skip&~c)for r,c in O0)
  P=[ker([Z[t]for t in I[j]])[0]for j in d];rr=len(ref(P)[0]);pats[d]=(common,rr<3)
  print('target triple',d,'multiplicity',w,'all on same source line: common full Γ nonempty?',common,'all three different: surviving rank certificate?',rr<3,flush=True)
 assert pats=={(0,2,4):(False,True),(0,2,8):(True,False),(0,2,16):(True,False),(0,2,18):(True,False),(0,4,12):(False,False)}
 cert=json.loads((here/'polar_value_exact_0_2_16.json').read_text());assert cert['demand']>11*cert['max'];dropped={(0,2,16)}
 choices=[];ct=Counter()
 for s in (here/'five_dimensional_polar_dictionaries.dat').read_text().splitlines():
  name,n,*rr=s.split();v=sorted(map(int,rr),key=lambda x:(x.bit_count(),x));n=int(n)
  if n<38 or sum(x.bit_count()<3 for x in v)!=3:continue
  z,h=groups(v);assert not z;ct[tuple(h)]+=1
  for d,w in T:
   possible=(h==[3]and pats[d][0])or(h==[1,1,1]and pats[d][1])
   if not possible or d in dropped:continue
   choices.append((name+'_D'+'_'.join(map(str,d)),v,d))
 assert ct=={(1,1,1):37,(3,):24,(1,2):117}and len(choices)==85
 print('PASS 178 planar exact-three-short dictionaries: 117 split 2+1 excluded; 24 same-line left on two triple orbits and 37 distinct-lines only on antipodal triple orbit, 85 dictionary/target tests.',flush=True)
 if 'data' not in sys.argv:return
 faces={tuple(i for i,v in enumerate(r)if v==O)for r in S};edges={tuple(sorted(set(f)&set(g)))for f,g in combinations(faces,2)if len(set(f)&set(g))==2};F=sorted(faces|edges)
 with open('/tmp/ico_polar3_angular.dat','w')as f:
  print(32,len(F),file=f);print(*(sum(1<<v for v in p)for p in F),file=f);f.write(Path('/tmp/ico_gridpolar.dat').read_text());print(len(choices),file=f)
  for nm,c,d in choices:
   cs=set(c);ind={m:i for i,m in enumerate(c)};GG=[]
   for i,j in combinations(range(11),2):
    seq=[x^(1<<i|1<<j)if (x>>i^x>>j)&1 else x for x in c]
    if set(seq)==cs:GG.append([ind[x]for x in seq])
   print(nm,len(c),*c,len(GG),file=f)
   for gg in GG:print(*gg,file=f)
   print(sum(1<<j for j in d),file=f)
if __name__=='__main__':build()
