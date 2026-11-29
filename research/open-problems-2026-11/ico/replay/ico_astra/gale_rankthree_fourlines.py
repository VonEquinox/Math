'''Census for a rank-three quotient with at most four distinct nonzero projective lines. At most one zero label by independent 10-minors. Genuine mixed, repeated, opposite rays included.'''
from itertools import combinations_with_replacement,combinations,product
from pathlib import Path
from collections import Counter
import sys

def collections(z,g):
 # Order-free decoration, or one distinguished line in the coplanar case handled by cycling each possible choice.
 opt=[(p,t-p)for t in range(1,12-z-g+2)for p in range(t+1)]
 def rec(lo,left,S):
  if len(S)==g:
   if not left:yield tuple(S)
   return
  for i in range(lo,len(opt)):
   p,m=opt[i];w=p+m
   if left-w<g-len(S)-1:break
   yield from rec(i,left-w,S+[opt[i]])
 yield from rec(0,11-z,[])

def enumerate0(n=30):
 ans={};mx=Counter();hist=Counter();syscount=Counter();raw=0
 for z in(0,1):
  for g in(3,4):
   for a in collections(z,g):
    pairs=sum(p*m for p,m in a);mx['independent_three']=max(mx['independent_three'],z+pairs)if g==3 else mx['independent_three'];
    if g==3:continue
    # In the one-coplanar-triple alternative, its three directions can be reoriented so unique dependency is +++; fourth must be used by an opposite pair.
    for o,(p,m)in enumerate(a):
     if p and m:
      b=a[:o]+a[o+1:];M=z+pairs+__import__('math').prod(p for p,m in b)+__import__('math').prod(m for p,m in b);mx['three_coplanar_of_four']=max(mx['three_coplanar_of_four'],M)
    # All triples independent: orient the uniquely dependent quadruple to positive coefficients, leaving only simultaneous sign change as ambiguity.
    aa=tuple(sorted(a));ff=tuple(sorted((m,p)for p,m in aa));K=(z,min(aa,ff));
    if K in ans:continue
    pprod=__import__('math').prod(p for p,m in aa);mprod=__import__('math').prod(m for p,m in aa);N=z+pairs+pprod+mprod
    if N<n:continue
    K0=K[1];ix=z;C=[1<<i for i in range(z)];parts=[]
    for p,m in K0:
     P=list(range(ix,ix+p));ix+=p;M=list(range(ix,ix+m));ix+=m;parts.append((P,M));C+= [(1<<i)|(1<<j)for i in P for j in M]
    for t in(0,1):C +=[sum(1<<i for i in w)for w in product(*[x[t]for x in parts])]
    assert len(C)==N and len(set(C))==N and ix==11
    if __import__('functools').reduce(int.__or__,C,0)!=2047:continue
    C=sorted(C,key=lambda c:(c.bit_count(),c));
    if any(sum(bool(c&(1<<i|1<<j))for c in C)<4 for i,j in combinations(range(11),2)):continue
    name=f'fourl{z}_'+''.join(f'{p}{m}'for p,m in K0);ans[K]=(name,C);hist[z,bool(pairs),N]+=1;syscount[z,bool(pairs)]+=1
 # The three independent line case actually needs *both* signs on each line to use all labels. The cheap max before that condition is still < 30.
 print('target',n,'three independent lines raw upper and a three-coplanar of four max',dict(mx),'enough four-general-line dictionaries',len(ans),'(zero,contains antipodal pairs)',dict(syscount),'sizes',dict(sorted(hist.items())),flush=True);return ans

def gen(n):
 ans=enumerate0(n);data=Path(f'/tmp/ico_gall{n}.dat').read_text().splitlines();h=3+int(data[2]);K=[]
 for nm,C in sorted(ans.values(),key=lambda t:(len(t[1]),t[0])):
  idx={c:i for i,c in enumerate(C)};g=[]
  for a,b in combinations(range(11),2):
   m=1<<a|1<<b;D=[c^m if (c>>a^c>>b)&1 else c for c in C]
   if set(D)==set(C):g.append([idx[k]for k in D])
  K.append((nm,C,g))
 with open(f'/tmp/ico_fourl{n}.dat','w')as f:
  f.write('\n'.join(data[:h])+'\n');print(len(K),file=f)
  for name,C,G in K:
   print(name,len(C),*C,len(G),file=f)
   for q in G:print(*q,file=f)
if __name__=='__main__':
 for n in(30,32):gen(n)
