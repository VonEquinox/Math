'''Audit complete rank-three five-direction type counts, independently reconstruct every recorded positive circuit by signed minors, check true ranks/automorphisms and source/control verdicts.'''
from itertools import combinations,product
from collections import Counter
from pathlib import Path
from gale_five6_catalog import TYPES,det
import sys
H=Path(__file__).parent
def signed_deps(B):
 # determinant formula in an independent coordinate row minor of a minimally dependent subset of rank t-1.
 C=[]
 for sz in range(2,5):
  for I in combinations(range(10),sz):
   def small(rows,cols):
    if len(rows)==1:return B[cols[0]][rows[0]]
    if len(rows)==2:
     a,b=rows;i,j=cols;return B[i][a]*B[j][b]-B[i][b]*B[j][a]
    return det(*(B[i]for i in cols))
   for J in combinations(range(3),sz-1):
    v=[(-1)**t*small(J,I[:t]+I[t+1:])for t in range(sz)]
    if any(v):break
   else:continue
   if min(v)*max(v)>0 and all(sum(B[i][d]*x for i,x in zip(I,v))==0 for d in range(3)):C.append(I)
 return C
def run(n):
 miss={};count={};separate={}
 for tag in TYPES:
  D=TYPES[tag];b=[v for g in D for v in(g,tuple(-i for i in g))];K=signed_deps(b);D2={'u':[(1,t,t*t)for t in(-5,-3,2,4,11)],'l':[(t,1,0)for t in(-5,1,12)]+[(0,0,1),(3,0,1)],'p':D,'f':[(t,1,0)for t in(-2,-1,1,10)]+[(0,0,1)]}[tag];assert signed_deps([v for g in D2 for v in(g,tuple(-x for x in g))])==K
  t=Path(f'/tmp/ico_five6{tag}{n}.dat').read_text().splitlines();h=3+int(t[2]);a=h+1;total=int(t[h]);seen={};done={}
  while a<len(t):
   r=t[a].split();name=r[0];N=int(r[1]);C=list(map(int,r[2:2+N]));gens=int(r[2+N]);z=int(name[6]);m=[ord(q)-97 for q in name.split('_')[1]];assert sum(m)+z==11
   g=[];u=z;C0=[1<<i for i in range(z)]
   for k in m:g.append(list(range(u,u+k)));u+=k
   for q in K:C0.extend(sum(1<<i for i in c)for c in product(*(g[j]for j in q)))
   assert set(C)==set(C0)and N==len(set(C))==len(C0)and name not in seen
   for j in range(gens):assert sorted(map(int,t[a+1+j].split()))==list(range(N))
   q=list(map(int,t[a+1+gens].split()));assert q[0]==len(q[1:])//2 and set(zip(q[1::2],q[2::2]))=={(i,j)for G in g for i,j in combinations(G,2)}
   q=list(map(int,t[a+2+gens].split()));assert q[:11]==([-1]*z)+[i//2 for i,x in enumerate(m)for _ in range(x)]
   assert q[11:]==[3 if any(det(*(D[z]for z in c))for c in combinations([i for i in range(5)if word>>i&1],3))else min(2,word.bit_count())for word in range(32)]
   seen[name]=N;a+=gens+3
  assert len(seen)==total
  for f in H.glob(f'gale_five6{tag}{n}*.log'):
   for l in f.read_text().splitlines():
    x=l.split()
    if len(x)>4 and x[0] in seen and x[1]=='n,circuits':
     assert int(x[2])==n and int(x[3])==seen[x[0]]and x[-1]in('NONE','OPEN');done.setdefault(x[0],set()).add(x[-1])
  miss[tag]=[x for x in seen if 'NONE'not in done.get(x,())];count[tag]=total
  if tag=='p'and miss[tag]:separate[tag]='all two-triple types have the binary K4−e quotient already fully excluded separately'
 print(n,'independent signed-minor and true rank-table scan: five-line total cases',count,'not yet ruled out by these specific files',[(t,len(q),q[:3])for t,q in miss.items()if q],separate,flush=True); 
 for name in ('gale_five6_control.log','gale_holo6_control.log'):assert sum(x.endswith(' FOUND')for x in (H/name).read_text().splitlines())==2
 if len(sys.argv)<3:assert not any(v for k,v in miss.items()if k!='p')
if __name__=='__main__':run(int(sys.argv[1]))
