'''Complete over-enumeration of 7D simplicial 11-vertex g2=2 polytopes via Zheng Theorem 5.3 / Corollary 5.5 and its explicit two cases. All mergers by proved exact facet-hypergraph isomorphism.'''
from itertools import combinations,permutations,product
from collections import Counter,defaultdict
from pathlib import Path
from functools import lru_cache
import sys,json,time
from gale_lowg2 import base
H=Path(__file__).parent
def bits(x):
 while x:
  t=x&-x;yield t.bit_length()-1;x^=t
def submasks(x):
 q=x
 while q:
  yield q;q=(q-1)&x
def astack(m,F,face):
 A=set(F);A.remove(face);A.update((face^(1<<i))|1<<m for i in bits(face));return frozenset(A)
def ctri(m,F,B):
 A=set(F)-set(B);c=Counter(s^(1<<i)for s in B for i in bits(s));A.update(x|(1<<m)for x,n in c.items()if n==1);return frozenset(A)
def h2(m,F):
 return sum(any((f&bs)==bs for f in F)for bs in (1<<i|1<<j for i,j in combinations(range(m),2)))-7*m+28
def maskf(v):return sum(1<<i for i in v)
def polyF(a,b,p=False):
 m,C=base(a,b,p);return m,frozenset((1<<m)-1^x for x in C)
def products(ds):
 ia=[];t=0
 for d in ds:ia.append(range(t,t+d+1));t+=d+1
 return t,frozenset((1<<t)-1^maskf(J)for J in product(*ia))
def simplex():return 8,frozenset(255^(1<<i)for i in range(8))
class Hy:
 def __init__(self,m,F):
  self.m=m;self.F=F;C=frozenset((1<<m)-1^f for f in F);self.C=C;self.r=m-7
  cnt=[0]*(1<<m)
  for c in C:
   for w in submasks(c):cnt[w]+=1
  self.ct=cnt;cc=[cnt[1<<i]for i in range(m)];edges=[[tuple(bits(c^(1<<i)))for c in C if c>>i&1]for i in range(m)]
  for t in range(m):
   vals=[(cc[i],tuple(sorted(tuple(sorted(cc[j]for j in o))for o in edges[i])))for i in range(m)];look={v:h for h,v in enumerate(sorted(set(vals)))};nn=[look[x]for x in vals]
   if len(set(cc))==len(set(nn)):cc=nn;break
   cc=nn
  self.cls=cc
  self.sig=(m,len(F),tuple(sorted(Counter(cc).items())),tuple(sorted(tuple(sorted(cc[j]for j in bits(c)))for c in C)),tuple(sorted((min(cc[i],cc[j]),max(cc[i],cc[j]),cnt[1<<i|1<<j])for i,j in combinations(range(m),2))))
 def iso(self,B):
  if self.F==B.F:return True
  if self.sig!=B.sig:return False
  cl=self.cls;bc=B.cls;m=self.m;C=self.ct;D=B.ct;r=self.r;ord0=sorted(range(m),key=lambda i:(cl.count(cl[i]),-C[1<<i],i));allowed=[[j for j in range(m)if cl[i]==bc[j]]for i in ord0];left=[(0,0)]
  def rec(h,used,subs):
   if h==m:return True
   a=1<<ord0[h]
   for j in allowed[h]:
    b=1<<j
    if used&b:continue
    if any(C[s|a]!=D[u|b]for s,u in subs):continue
    add=[(s|a,u|b)for s,u in subs if (s|a).bit_count()<r]; 
    if rec(h+1,used|b,subs+add):return True
   return False
  return rec(0,0,left)
class Bucket:
 def __init__(self):self.groups=defaultdict(list);self.S=[];self.raw=0
 def push(self,m,F):
  self.raw+=1;A=Hy(m,F);L=self.groups[A.sig]
  if any(A.iso(B)for B in L):return False
  L.append(A);self.S.append((m,F));return True
def stacked(u,lim):
 P={m:Bucket()for m in range(8,lim+1)}
 for m,F in u:P[m].push(m,F)
 for m in range(8,lim):
  for _,F in P[m].S:
   for f in F:P[m+1].push(m+1,astack(m,F,f))
 return [x for m in P for x in P[m].S]
def sumtype(A,B):
 m,F=polyF(A,7-A);n,H0=polyF(B,7-B);assert n==m==9
 # Fix one facet in each transitive base. Keep its a-vs-b group partition. Double cosets by intersection size.
 f=min(F);h=min(H0);X=list(bits(f));Y=list(bits(h));fmiss=list(bits(511^f));hmiss=list(bits(511^h));S={};N=11
 for P in permutations(X):
  t=sum(1 for i,j in zip(Y,P)if i<B+1 and j<A+1)
  if t in S:continue
  idx=dict(zip(Y,P));idx.update(zip(hmiss,[9,10]));G=F-{f}|{maskf(idx[i]for i in bits(w))for w in H0-{h}}
  assert h2(N,G)==2;S[t]=frozenset(G)
 return list(S.values())
def gen():
 st=stacked([simplex()],10)
 g1=stacked([polyF(2,5),polyF(3,4),polyF(4,5,True)],10)
 P={m:Bucket()for m in (9,10,11)}
 for A,B in [(2,2),(2,3),(3,3)]:
  for F in sumtype(A,B):P[11].push(11,F)
 for d in [(1,2,4),(1,3,3)]:
  m,F=products(d);assert m==10 and h2(m,F)==2;P[m].push(m,F)
 for source,sz0 in [(st,3),(g1,2)]:
  for m,F in source:
   for Q in combinations(F,sz0):
    if (sum(1 for a,b in combinations(Q,2)if (a&b).bit_count()==6)<sz0-1):continue
    union=0
    for q in Q:union|=q
    if union.bit_count()!=7+sz0-1:continue
    new=ctri(m,F,Q);assert all(q.bit_count()==7 for q in new)
    if h2(m+1,new)!=2:continue
    P[m+1].push(m+1,new)
 for m in (9,10):
  for _,F in P[m].S:
   for f in F:P[m+1].push(m+1,astack(m,F,f))
 print('base counts stacked g0 by size',dict(Counter(m for m,F in st)),'g1',dict(Counter(m for m,F in g1)),flush=True)
 print('exact g2=2 7-polytope candidate nonisomorphic (possibly enlarged by nonprime recoveries)',[(m,len(B.S),B.raw)for m,B in P.items()],'by facet count',dict(sorted(Counter(len(F)for m,F in P[11].S).items())),flush=True)
 out=[]
 for m,F in P[11].S:
  assert h2(m,F)==2 and all(f.bit_count()==7 for f in F);ridges=Counter(f^(1<<i)for f in F for i in bits(f));assert all(v==2 for v in ridges.values());out.append(sorted(2047^f for f in F))
 (H/'gale_g2two_types.json').write_text(json.dumps(out,separators=(',',':'))+'\n');return out
def write(n,W):
 t=Path(f'/tmp/ico_gall{n}.dat').read_text().splitlines();h=3+int(t[2]);A=[]
 for i,C in enumerate(W):
  idx={v:j for j,v in enumerate(C)};G=[]
  for a,b in combinations(range(11),2):
   D=[v^(1<<a|1<<b)if(v>>a^v>>b)&1 else v for v in C]
   if set(D)==set(C):G.append([idx[v]for v in D])
  A.append([f'g2two_{i} {len(C)} '+' '.join(map(str,C))+f' {len(G)}',*[' '.join(map(str,g))for g in G],'0'])
 Path(f'/tmp/ico_g2two_{n}.dat').write_text('\n'.join(t[:h]+[str(len(A))]+[x for a in A for x in a])+'\n')
if __name__=='__main__':
 W=gen()
 for n in(30,32):write(n,W)
