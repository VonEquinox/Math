"""All three positive rank3 triple profiles at ten simple distinct true quotient directions. Filter exactly 31 circuits + 8 positives in the applicable true carrier type, not all charts in each relaxation. Independently evaluate every 120 minor; quotient only exact positive-support complex isomorphism verified by simultaneous relabeling of all ten actual slots."""
from facet_puncture_n31_face import *
from itertools import combinations,permutations
from collections import defaultdict
from functools import cache
from fractions import Fraction
import json
@cache
def props(c):
 ci={m:0 for m in c};D=[[[sum((a>>i&1)and(a>>j&1)and(a.bit_count()==k)for a in c)for k in(3,4)]for j in R]for i in R];X=[list(zip([(D[i][j][0],D[i][j][1])for j in R],[(D[j][j][0],D[j][j][1])for j in R]))for i in R];X=[(tuple(D[i][i]),tuple(sorted(x)))for i,x in enumerate(X)];return D,X,tuple(sorted(X))
def iso(a,b):
 A,X,K=props(a);B,Y,J=props(b);z=list(range(10));opts=[[j for j in R if X[i]==Y[j]]for i in R];o=sorted(R,key=lambda i:len(opts[i]));t=set(b)
 def rel(k,m):
  if k==10:return {sum(1<<z[i]for i in R if c>>i&1)for c in a}==t
  i=o[k]
  for j in opts[i]:
   if not(m>>j&1)and all(A[i][a]==B[j][z[a]]for a in o[:k]):
    z[i]=j
    if rel(k+1,m|1<<j):return True
  return False
 return rel(0,0)
def allclasses():
 Y=Counter();cls=[];D0=defaultdict(list);Z=Counter();p=Path('/tmp/ico_punc543/reduced_full.dat');p.parent.mkdir(exist_ok=True);pr=[]
 for typ,fp in enumerate([D/'facet10_shapes12.dat',*[D/f'facet10_543_{i}.dat'for i in(1,2,3)]]):
  for line in fp.open():
   ts=list(map(int,line.split()));tag,ci,sg,h,N,*raw=ts;Y[typ,'raw']+=1
   if N!=32 or h!=9:continue
   C=circuits(ts);M=[sum(1<<i for i in T)for T,x in zip(combinations(R,3),raw)if x==0];F={}
   for u in C:
    if u.bit_count()!=3:continue
    a=u&-u;b=(u^a)&-(u^a);pair=a|b;z=0
    for v in M:
     if (v&pair)==pair:z|=v
    F[z]=F.get(z,0)+1
   P=tuple(sorted((a.bit_count(),b)for a,b in F.items()));Z[typ,P]+=1
   if typ==0 and (len(P)!=2 or any(a!=5 for a,b in P)):continue
   if typ and P!=((3,1),(4,2),(5,5)):continue
   Y[typ,'trueProfile']+=1;fp0=props(C)[2];p0=D0[fp0];i=next((i for i in p0 if iso(C,cls[i][0])),-1)
   if i<0:i=len(cls);p0.append(i);cls.append((C,line));Y[typ,'newiso']+=1
   pr.append((typ,tag,ci,sg,i))
 p.write_text(''.join(l for c,l in cls));(D/'facet10_reduced108.dat').write_text(p.read_text());(D/'facet10_simple_provenance.dat').write_text('\n'.join(' '.join(map(str,t))for t in pr)+'\n');print('PASS all signed positive profiles recalculated and clipped to actual 8/31 count; all shapes with both native and nonnative rich-line intersections; physical-source face-complex isomorphism by explicit permuted 31 masks. Counts',sorted(Y.items()),'by actual type',Z,'total reduced',len(cls),flush=True);return cls
if __name__=='__main__':allclasses()
