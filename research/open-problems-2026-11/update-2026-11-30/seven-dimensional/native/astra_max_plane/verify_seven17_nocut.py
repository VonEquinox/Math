"""Standalone from Cramer-generated plane records: exhaustive no-cut exclusion for 17 by 6 on the seven-cube.
Standard library only, every rejection is a necessary integer condition or a finite-field obstruction."""
from itertools import combinations,combinations_with_replacement,permutations,product
from collections import Counter,defaultdict
from functools import cache
from math import prod
from pathlib import Path
import sys
P=Path(__file__).parent;allx=range(128);q=(8,28,56,35);weight=(660,5,184,243);A=(-1,0,0,0,0,1,1,1);D=(0,0,0,0,1,1,1,1);A0=(3,12,21,12);D0=(0,6,24,18);E2=[sum(1<<i for i in e)for e in combinations(range(8),2)];T=[sum(1<<i for i in e)for e in combinations(range(7),4)];Q4=T+[255^t for t in T]
def sign(x):return 1-2*(x.bit_count()&1)
def layer(x):return min(x.bit_count(),8-x.bit_count())
@cache
def points(v):
 den=sum(v)//2;z=[0]
 for c in v[:7]:z+=[h+c for h in z]
 return tuple(s for s,h in enumerate(z)if h==den)
@cache
def ft(v):return tuple(sum(sign(s&t)for s in points(v))for t in Q4)
@cache
def f8(v):
 p=points(v);u=[sum(sign(s)for s in p if sign(s&e)<0)for e in E2];return sum(sign(s)for s in p),min(u),max(u)
def sig(h):return tuple(sum(layer(s)==j for s in h)for j in range(1,5))
def standard_rank(V,p=127):
 B={}
 for v in V:
  x=[c%p for c in v]
  for j in range(len(x)):
   h=x[j]
   if h==0:continue
   if j not in B:
    m=pow(h,-1,p);B[j]=[c*m%p for c in x];break
   x=[(t-h*z)%p for t,z in zip(x,B[j])]
 return len(B)
def enum(F):
 cap=8820;dot=lambda a:sum(c*d for c,d in zip(a,weight));budget=cap*17-6*dot(q);assert budget==4566;V=sorted(F,key=lambda v:(dot(v),v));mx=[[max(a[j]for a in V[i:])for j in range(4)]for i in range(len(V))];out=[]
 def dfs(i,m,b,dem,C):
  if i==len(V):
   if m==0 and max(dem)<=0:out.append(C)
   return
  if any(x>m*y for x,y in zip(dem,mx[i])):return
  a=V[i];d=cap-dot(a);assert d>=0
  for n in (range(min(m,b//d if d else m)+1)if i+1<len(V)else(m,)):
   if n*d>b:continue
   dfs(i+1,m-n,b-n*d,tuple(x-n*y for x,y in zip(dem,a)),C+([a]*n))
 dfs(0,17,budget,tuple(6*s for s in q),[]);return out

def main(f):
 F=defaultdict(set)
 for line in Path(f).read_text().splitlines():
  vals=tuple(map(int,line.split()));s=vals[:4];den=vals[4];v=vals[5:];assert 2*den==sum(v)and sig(points(v))==s and len(v)==8;F[s].add(v)
 J=(0,0,0,0,0,1,1,2);F[sig(points(J))].add(J) # all proper cut-only traces lie in this wedge, see theorem
 assert F[A0]=={A}and F[D0]=={D}and len(F)==91
 V=enum(F);assert len(V)==100;stats=Counter();rankM=standard_rank([[sign(s&e)for s in T]for e in E2]);assert rankM==21
 for v in V:
  e=[sum(t[j]for t in v)-6*q[j]for j in range(4)];ev=e[1]+e[3];odd=e[0]+e[2];E=ev+odd;X=v.count(A0)-v.count(D0);na=v.count(A0);nd=v.count(D0);rr=[a for a in v if a not in (A0,D0)];stats['start']+=1
  ok=False
  for yy in product(*[{f8(x)for x in F[t]}for t in rr]):
   fs=[f8(A)]*na+[f8(D)]*nd+list(yy)
   if sum(x[0]for x in fs)!=ev-odd-6:continue
   L=sum(x[1]for x in fs);H=sum(x[2]for x in fs)
   if all(L+h-l<=ev and H+l-h>=-odd for m,l,h in fs):ok=True;break
  if not ok:continue
  stats['six']+=1;ok=False
  for yy in product(*[{tuple(sorted(ft(x),reverse=True))for x in F[t]}for t in rr]):
   vals=[sum(a)for a in zip(*yy)]if yy else [0]*70;best=0;S=0
   for j,h in enumerate(vals,1):
    S+=h
    if S>=j*(42-E):best=max(best,(S+j*(6+E))//48)
   if best>=X:ok=True;break
  if not ok:continue
  stats['four']+=1;ok=False
  allcand=[sorted(F[t])if j==0 else sorted({u for b in F[t]for u in permutations(b)})for j,t in enumerate(rr)]
  for yy in product(*allcand):
   fs=[sum(a)for a in zip(*(ft(x)for x in yy))]if yy else [0]*70
   O=[]
   for a,b in zip(fs[:35],fs[35:]):
    U=[]
    for x in range(-nd,na+1):
     for z in range(-nd,na+1):
      i=6+a-48*x;j=6+b-48*z
      if max(abs(i),abs(j))<=E and abs(i+j)<=2*ev and abs(i-j)<=2*odd:U.append((x,z))
    O.append(U)
   st={(0,0)}
   for L in O:st={(i+max(0,x)+max(0,z),j+max(0,-x)+max(0,-z))for i,j in st for x,z in L if i+max(0,x)+max(0,z)<=na and j+max(0,-x)+max(0,-z)<=nd}
   if not any(i-j==X for i,j in st):continue
   ok=True;stats['labeled_pair_pass']+=1
   if (na,nd)==(16,0):
    assert odd==0 and len(yy)==1 and all(s.bit_count()%2==0 for s in points(yy[0]));stats['code_obstruction']+=1;continue
   if (na,nd)==(15,1):
    assert e[3]==0 and len(yy)==1;ss=[max(i+j for i,j in L)for L in O];assert sum(ss)==15 and all(v in(0,1)for v in ss)
    for i,c in enumerate(ss):
     if not c:continue
     tt=ss.copy();tt[i]-=1;Z=[[u for u in L if sum(u)==l]for L,l in zip(O,tt)];assert all(len(u)==1 for u in Z);z=[r[0][0]for r in Z]+[r[0][1]for r in Z]
     V=[8*(6-sum(s in points(b)for b in yy))-3*16+3*sum(c*sign(s&t)for c,t in zip(z,Q4))for s in T];assert standard_rank([[sign(s&t)for s in T]for t in E2]+[V])>rankM;stats['no_balanced_orientation']+=1
    continue
   assert not yy and na==16 and nd==1 and e==[0,30,24,0];stats['integer_graph']+=1
  if ok:stats['paired']+=1
 assert stats==dict(start=100,six=33,four=7,paired=4,labeled_pair_pass=4,code_obstruction=2,no_balanced_orientation=15,integer_graph=1),stats
 bas=0
 for h in combinations_with_replacement(range(6),8):
  for c in (0,1):
   w=[(h[i]+h[j]+c)%6 for i,j in combinations(range(8),2)]
   if sum(w)<=30 and (30-sum(w))%6==0:assert max(w)==0;bas+=1
 assert bas==2
 print('full no-cut replay PASS:',dict(stats),'mod-six residue profiles',bas, '(all zero); no 17-sheet 6-cover of true non-cut affine hyperplanes in dimension 7')
if __name__=='__main__':main(sys.argv[1]if len(sys.argv)>1 else P/'verification_logs/seven_17_native_types.txt')
