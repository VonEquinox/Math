"""Each disconnected triangle with five or six genuinely failed directed
edges: if its source residual has rank one, all these target columns can
only use source profiles whose residual vanishes on that ENTIRE triangle.
Joint balance then leaves only the opposite K3. This derives the dimensional
obstruction from the real physical coefficients, not marks or enlarged covers."""
from native_graph_disconnected_k2_types import *
from fractions import Fraction
from functools import reduce
from residual_screen import sign,sub,mul,div
p0=144097404;ed=json.load((h/'ten_nine/k6Native.json').open())['edge']
def native(C):
 J=[j for j,e in enumerate(ed)if set(e)<=C];d=p0^sum(1<<j for j in J);G,H=getray(d);good=[i for i,c in enumerate(H)if c.bit_count()>=2];R=Matrix([G[i]for i in good]).T;H=[H[i]for i in good];S=load(False);X={};O={}
 for j in J:
  I=[i for i,v in enumerate(H)if v>>j&1];F=R[:,I];assert F.rank()==len(I);d=[F.gauss_jordan_solve(Matrix([r[j][k]for r in S]))[0]for k in range(2)];v={i:(Fraction(a),Fraction(b))for i,a,b in zip(I,*d)};assert all(sign(a)>=0 for a in v.values());X[j]={i:a for i,a in v.items()if sign(a)>0};O[j]=sum(1<<i for i in X[j])
 return J,H,X,O
def go(verbose):
 for C in ({1,3,5},{0,2,4}):
  J,H,X,O=native(C)
  for omitted in [None]+J:
   K=[j for j in J if j!=omitted];common=reduce(int.__and__,(O[j]for j in K));labelpriv={j:O[j]&~reduce(int.__or__,(O[i]for i in K if i!=j))for j in K};assert all(labelpriv.values());print('triangle chart',sorted(C),'target',K,'all',len(K),'have a dedicated true coefficient row','common allowed mask',common,flush=True)
   if len(K)==6:continue
   ds={};possible=1
   for j in K:
    al=set()
    for k in range(30):
     if k==j:continue
     F=sum(1<<i for i in X[j]if not H[i]>>k&1)
     if F&~common==0:al.add(F)
    ds[j]=al;possible*=len(al)
   print('five exact-dedicated-plus-one-common alternatives',[[m for m in ds[j]]for j in K],'count',possible,flush=True)
   mink={j:[m for m in ds[j]if not any(z!=m and z&m==z for z in ds[j])]for j in K};tally=Counter()
   from itertools import permutations
   for Y in product(*(mink[j] for j in K)):
    O1=(Fraction(1),Fraction(0));rho=[[O1 for l in K]for j in K]
    # A forced common primitive coordinate i at j gives t_l/t_j <= X_il/X_ij.
    for ii,j in enumerate(K):
     for ll,l in enumerate(K):
      a=[div(X[l][i],X[j][i]) for i in X[j]if Y[ii]>>i&1]
      if not a:rho[ii][ll]=None;continue
      w=a[0]
      for v in a[1:]:
       if sign(sub(v,w))<0:w=v
      rho[ii][ll]=w
    reason=0
    for q in range(2,6):
     if reason:break
     for i0 in combinations(range(5),q):
      if reason:break
      for y in permutations(i0[1:]):
       I=[i0[0],*y];w=O1
       if any(rho[a][b]is None for a,b in zip(I,I[1:]+I[:1])):continue
       for a,b in zip(I,I[1:]+I[:1]):w=mul(w,rho[a][b])
       if sign(sub(w,O1))<0:reason=q;break
    tally[reason]+=1
   print('conservative common source exact cyclic AM-GM',sorted(C),omitted,len(K),dict(tally),flush=True)

if __name__=='__main__':go(0)
