# 补充方法和独立实验：可复现源码

每个原文件有独立锚点与路径；可用仓库内的 <code>restore.py</code> 生成原生可执行目录。


<a id="item-b9cba7f22b7b"></a>

### astra_max_plane/verify_odd_twelve.py

~~~~~~py
"""Exact finite bracket on zero-sum subsets, not a bounded-denominator assumption.
Proof of coverage of every relation lattice is in ODD_TWELVE_ZH.md."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache, reduce
from itertools import product, combinations, permutations
from math import comb,gcd,lcm,factorial
from operator import or_
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def primitive(x):
 g=reduce(gcd,map(abs,x));z=tuple(v//g for v in x);return z if next(v for v in z if v)>0 else tuple(-v for v in z)
def odd(x):
 while x%2==0:x//=2
 return x
def cross(x,y):return (x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0])
def lcm_sequence(t):
 B=[F(0)]*(t+1)
 for j in range(2,t//2+1):
  B[j]=max(F(comb(3,s),comb(t+1,j+s-1)) for s in range(4))/(2 if j*2==t else 1)
 return B
@lru_cache(None)
def kernels(M):
 k=len(M);P=list(product(*(range(-x,x+1) for x in M)));idx={p:i for i,p in enumerate(P)};bit=[1<<i for i in range(len(P))];zero=(0,)*k;z0=bit[idx[zero]]
 def key(ids):return reduce(or_,(bit[i] for i in ids),0)
 bad=key(i for i,x in enumerate(P) if sum(abs(v) for v in x)==1 or (sum(v!=0 for v in x)==2 and sum(abs(v) for v in x)==2))
 out={z0}
 def add(mask):
  if not (mask&bad):out.add(mask)
 # Full rational rank k: an independent minor bounds the common denominator.
 # Its determinant is at most k! prod M by Leibniz.
 dmax=factorial(k)
 for b in M:dmax*=b
 for d in range(3,dmax+1,2):
  # Choosing each direction positive is harmless if all independent sign changes
  # are also enumerated (done below), including at the finite-rank step.
  for ab in combinations(range(1,1+d//2),k):
   if reduce(gcd,ab,d)!=1:continue
   for a in permutations(ab):
    for signs in product([1,-1],repeat=k-1):
     aa=tuple(v*s for v,s in zip(a,(1,)+signs));add(key(i for i,x in enumerate(P) if dot(aa,x)%d==0))
 # Rank 1: subgroup of a primitive line, with positive integral step h.
 if k>=2:
  us={primitive(x) for x in P if x!=zero}
  for u in us:
   L=min(m//abs(v) for m,v in zip(M,u) if v)
   for h in range(1,L+1):
    if h%2==0:continue
    add(key(idx[tuple(v*j for v in u)] for j in range(-(L//h)*h,L+1,h)))
 # Rank 2 in Z^3: saturate the integer span of two independent bounded relations.
 # Its index is the gcd of two-by-two minors; map on saturated lattice extends
 # over Z^3 because the saturation is a direct summand.
 if k==3:
  cs={(0,0,0)}
  S=[x for x in P if x!=zero and next(v for v in x if v)>0]
  for x,y in combinations(S,2):cs.add(cross(x,y))
  pars={(primitive(c),odd(reduce(gcd,map(abs,c)))) for c in cs if any(c)}
  for v,h in pars:
   rows=[(i,x) for i,x in enumerate(P) if dot(x,v)==0];full=key(i for i,x in rows)
   if not (full&bad):out.add(full);continue # dominates every finite character on this saturation
   for a in product(range(h),repeat=k):
    add(key(i for i,x in rows if dot(x,a)%h==0))
 return idx,out
def consider(ns):
 k=len(ns);t=sum(a+b for a,b in ns);B=lcm_sequence(t);den=lcm(*(x.denominator for x in B));M=tuple(max(a,b) for a,b in ns);idx,K=kernels(M)
 # weights combine all choices giving the same signed multiplicity vector.
 tab=Counter()
 V=product(*(list(product(range(a+1),range(b+1))) for a,b in ns))
 for take in V:
  j=sum(a+b for a,b in take)
  if not B[j]:continue
  mult=1
  for (a,b),(x,y) in zip(ns,take):mult*=comb(a,x)*comb(b,y)
  key=idx[tuple(x-y for x,y in take)];tab[key]+=mult*int(B[j]*den)
 yes=1<<idx[tuple(a-b for a,b in ns)];best=max((sum(v for i,v in tab.items() if (mask>>i)&1) for mask in K if mask&yes),default=0)
 return F(best,den)
def configs(t):
 # Permuting directions, or reversing simultaneously a direction and its signed
 # multiplicities, is already absorbed by the enumerated relation kernels.
 def gen(z,ns):
  if z==0:yield tuple(ns);return
  for a in range(2,z-1):
   for b in range(2,min(a,z-a)+1):
    if ns and (a,b)<ns[-1]:continue
    yield from gen(z-a-b,ns+[(a,b)])
 yield from gen(t,[])
if __name__=='__main__':
 for t in range(4,13):
  cases=list(configs(t))
  rs=[(consider(n),n) for n in cases];v,n=max(rs,default=(0,()))
  print(t,len(cases),str(v), 'limit',F(t,2)-1,'worst',n,flush=True);assert v<=F(t,2)-1

~~~~~~


<a id="item-113577e72980"></a>

### astra_max_plane/verify_one_tight.py

~~~~~~py
#!/usr/bin/env python3
"""No solver or construction module is imported; exact Fraction arithmetic and all real cube vertices."""
from fractions import Fraction as F
from math import gcd, comb
from itertools import combinations
from pathlib import Path
import json
root=Path(__file__).parent

def native_proof(J):
 n,k=J["n"],J["k"]; normal=[(a["normal"],a["mult"])for a in J["planes"]]
 assert len({tuple(c)for c,h in normal})==len(normal)
 assert all(len(c)==n and all(type(x)is int for x in c)and type(h)is int and h>0 for c,h in normal)
 assert all(sum(x<0 for x in c)<=1 and max(c)<=1 and sum(c)>=1 for c,h in normal)
 costs=[sum(h for c,h in normal if c[i])for i in range(n)]
 assert costs[0]==k and min(costs[1:])>k
 cov={}
 for j in range(1,n+1):
  for S in combinations(range(n),j):
   cov[sum(1<<i for i in S)]=sum(h for c,h in normal if sum(c[i]for i in S)==1)
 size=sum(h for c,h in normal)
 H=sum(F(1,i)for i in range(1,n+1))
 extra={S:z-k for S,z in cov.items() if z!=k}
 assert min(cov.values())==k and all(len(S)in (1,2) and cov[sum(1<<i for i in S)]==k for j in (1,2) for S in combinations(range(n),j))
 assert list(extra)==[J["excess_mask"]];E=J["excess_mask"];q=E.bit_count()*comb(n,E.bit_count())
 assert q%J["G"]==0 and extra[E]==q//J["G"] and size==J["size"]==k*H+F(1,J["G"])
 print("n=%s k=%s m=%s vertices=%s excess=%s costs=%s"%(n,k,size,len(cov),extra,costs))
def test_combinatorial(n):
 atoms=list(range(n))
 for h in range(1,n+1):
  for U in combinations(atoms,h):
   A=set(U)
   for t in range(2,h):
    for r in range(n+1):
     for S in combinations(atoms,r):
      x=len(A.intersection(S))
      lhs=sum((x-t*(i in S)==1)for i in A)
      rhs=(h-1)*(x==1)+(t+1)*(x==t+1)
      assert lhs==rhs
    for j in range(t+1,h+1):assert (t+1)*comb(j,t+1)==j*comb(j-1,t)
def arith():
 predefined=[4,5,6,7,8,7,8,8,8,9,10,11,12,13,16,16,16,13,14,15,16,15,16,16,16,17,18,23,24,23,24]
 H=F(0)
 for n in range(1,601):
  H+=F(1,n)
  if n<7:continue
  if n<=37:s=predefined[n-7]
  else:
   t=1<<(n.bit_length()-2);s=t if n<3*t else 2*t
   assert n<=3*s<=2*n
  d=H.denominator;Q=s*comb(n,s);G=gcd(d,Q)
  assert G>n*(n-1) and (G&-G)==d&-d
  k=(-pow(H.numerator,-1,d)*(d//G))%d
  assert k%2==1 and (k*H+F(1,G)).denominator==1
 print("native subset identities n=2..8; prime/layer criterion and odd classes n=7..600: PASS")
if __name__=='__main__':
 for n in range(2,9):test_combinatorial(n)
 arith()
 for s in sorted((root/'certificate_examples').glob('one_tight_raw_n*.json')):native_proof(json.loads(s.read_text()))

~~~~~~


<a id="item-c9d4e0af8b25"></a>

### astra_max_plane/verify_orbits.py

~~~~~~py
"""Build or verify a complete exact orbit/witness CSV (n<=6). Python standard library."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from functools import reduce
from math import comb, factorial, gcd, prod
from pathlib import Path
import csv

def det(a):
    a=[list(map(Q,row)) for row in a]; d=Q(1)
    for i in range(len(a)):
        j=next((j for j in range(i,len(a)) if a[j][i]),None)
        if j is None:return 0
        if i!=j:a[i],a[j]=a[j],a[i];d=-d
        d*=a[i][i]
        for j in range(i+1,len(a)):
            q=a[j][i]/a[i][i];a[j]=[x-q*y for x,y in zip(a[j],a[i])]
    assert d.denominator==1
    return int(d)

def row_record(normal):
    b,*a=normal;n=len(a)
    assert b>0 and sorted(a)==a and reduce(gcd,normal)==1
    occ=[];piv={};rows=[];witness=[]
    for x in range(1,1<<n):
        v=[(x>>j)&1 for j in range(n)]
        if sum(el*val for el,val in zip(v,a))!=b:continue
        occ.append(x)
        if len(witness)==n:continue
        r=list(map(Q,v))
        for j in range(n):
            if not r[j]:continue
            if j not in piv:
                piv[j]=[z/r[j] for z in r];rows.append(v);witness.append(x);break
            q=r[j];r=[z-q*t for z,t in zip(r,piv[j])]
    assert len(witness)==n and det(rows)
    multiplicity=factorial(n)//prod(factorial(c) for c in Counter(a).values())
    exact_weight=sum((Q(1,x.bit_count()*comb(n,x.bit_count())) for x in occ),Q())
    return [str(n),str(b),' '.join(map(str,a)),str(multiplicity),str(exact_weight.numerator),str(exact_weight.denominator),hex(sum(1<<x for x in occ)),' '.join(map(str,witness)),str(det(rows))]

def main():
    ar=ArgumentParser();ar.add_argument('certificate',type=Path);ar.add_argument('normals',nargs='*',type=Path)
    args=ar.parse_args()
    header=['n','positive_denominator','sorted_numerators','labeled_orbit_size','weight_num','weight_den','hit_mask_hex','independent_vertex_masks','witness_determinant']
    if args.normals:
        lists=[sorted(tuple(map(int,l.split())) for l in p.read_text().splitlines()) for p in args.normals]
        assert all(normals==lists[0] for normals in lists) and len(lists[0])==len(set(lists[0]))
        with args.certificate.open('w',newline='') as f:
            out=csv.writer(f,lineterminator='\n');out.writerow(header);out.writerows(row_record(k) for k in lists[0])
    with args.certificate.open(newline='') as f:
        inp=csv.reader(f);assert next(inp)==header;seen=set();weights=Counter()
        for row in inp:
            n,b,*_=row; k=(int(b),*map(int,row[2].split()));assert row==row_record(k);assert k not in seen;seen.add(k)
            weights[Q(int(row[4]),int(row[5]))]+=int(row[3])
    print(f'{len(seen)} distinct certified symmetry classes; {sum(weights.values())} labeled planes; second and maximum:', sorted(weights.items())[-2:])

if __name__=='__main__':main()

~~~~~~


<a id="item-81a5be849555"></a>

### astra_max_plane/verify_parity_capacity.py

~~~~~~py
"""Check the independent raw-exponent capacities on an actual finite-field white witness.
For each exterior subset J, run full-degree polynomial interpolation along generic
affine lines in its squared coordinates, keeping the interior labels fixed."""
import sys,json,itertools as it,numpy as np,math,random
from four_79_fixed_factor import p,N,D,S,weights,bs,sub,inv,pw,lower_coefs
from pathlib import Path
def blocks(z,C):
 B=sum(z)*inv[5]%p
 if not B:return None
 t=[(1-x*inv[B])*inv[4]%p for x in z];e=[1]+[0]*5
 for x in t:
  for j in range(5,0,-1):e[j]=(e[j]+x*e[j-1])%p
 v=C.copy()
 for j in range(4):v=v*pw[e[j+2],S[:,j]]%p
 W=np.bincount(weights,weights=v,minlength=N+1).astype('int64')%p
 h={0:np.array([1]+[0]*N,dtype='int64')};base=[bs*pw[x,:N+1]%p for x in t];U=[]
 for m in range(32):
  if m:
   bit=m&-m;h[m]=np.convolve(h[m^bit],base[bit.bit_length()-1])[:N+1]%p
  if m in sub:
   l=(D-m.bit_count())//2;U.append(pow(B,l,p)*(np.cumsum(h[m][:l+1],dtype='int64')[::-1]@W[:l+1])%p)
 return U
def run(path):
 d=json.load(open(path));C=np.array(d['coefficients'],dtype='int64');rng=random.Random(621473);out={}
 for m in (1,2,3):
  J=(1<<m)-1;d=4-m;b=(1,2,5)[d-1]
  for trial in range(3):
   a=rng.choices(range(1,p),k=5);u=rng.choices(range(1,p),k=m)+[0]*(5-m);grid=[];Y=[]
   for x in range(p):
    V=blocks([(v+w*x)%p for v,w in zip(a,u)],C)
    if V is not None:grid.append(x);Y.append(V)
    if len(grid)==N+1:break
   from five_centered_kernel import tail_kernel
   V=pw[grid,:N+1].copy();ker,_,free=tail_kernel(np.hstack((V,np.eye(N+1,dtype='int32'))),p);iv=-ker[:N+1];P=iv.astype('int64')@np.array(Y,dtype='int64')%p
   for z,T in enumerate(sub):
    e=(T&J).bit_count();bound=79-b*(4+e);NZ=np.flatnonzero(P[:,z]);actual=int(NZ[-1]) if len(NZ) else -1
    assert actual<=bound,(m,T,e,bound,actual);key=(m,T.bit_count(),e,bound);out[key]=max(out.get(key,-1),actual)
 for k,v in sorted(out.items()):print(k,'highest seen',v,'slack',k[3]-v)
 print('PASS 144 complete univariate degree checks, all parity branches, three exterior sizes',flush=True)
if __name__=='__main__':run(sys.argv[1])

~~~~~~


<a id="item-389049f3d0ce"></a>

### astra_max_plane/verify_pascal_thresholds.py

~~~~~~py
"""Independent rational arithmetic: explicit sparse Vandermonde nullvector vs closed mean;
inductive threshold table and symbolic-binomial lower envelope."""
from fractions import Fraction as F
from math import prod,comb
def explicit(t,u):
 E=list(range(0,2*u,2))+list(range(1,2*t,2));k=len(E)-1
 cs=[F((-1)**e,prod(e-z for z in E if z!=e)) for e in E]
 for d in range(k):assert sum(((-1)**e)*x*e**d for e,x in zip(E,cs))==0
 return sum(e*x for e,x in zip(E,cs))/sum(cs)
def mean(t,u):return F((2*t-1)*(u-1),t+u-2)
for t in range(1,10):
 for u in range(max(2,t),13):assert explicit(t,u)==mean(t,u)
# More efficient first two full-scale direct tests: barycentric vector without high moments
for t,u in [(20,40),(40,60),(60,79),(60,100),(100,139),(160,239)]:
 E=list(range(0,2*u,2))+list(range(1,2*t,2));cs=[F((-1)**e,prod(e-z for z in E if z!=e)) for e in E]
 assert sum(e*x for e,x in zip(E,cs))/sum(cs)==mean(t,u)
T={1:20,2:40,3:60,4:79}
for n in (5,6,7):
 U={}
 for r,t in T.items():
  if r+1 not in T:continue
  u=T[r+1];k=t+u-1;m=mean(t,u);q=F(2*k-r,n+1);U[r]=k+int(q!=m)
  print(n,r,k,m,q,U[r])
 T=U
delta=(0,5,11,17,22,9)
def B(r):return 14*r+1+(delta[r] if r<len(delta) else 0)
def tab(n):
 m=n-4;v=sum(comb(m,i)*B(i+1) for i in range(m+1));w=(7*n-13)*2**m+sum(x*(comb(m,i) if i<=m else 0) for i,x in enumerate(delta[1:]));assert v==w;return v
print('first-saving all-dimension lower bound, n=4..15:',[tab(n) for n in range(4,16)])
print('PASS',flush=True)

~~~~~~


<a id="item-45f724c6ce0f"></a>

### astra_max_plane/verify_port_collision.py

~~~~~~py
#!/usr/bin/env python3
"""Independent exact type test for the partition collision lemma by binary contingency counts."""
from functools import lru_cache
from itertools import combinations
from math import prod,factorial,comb
from fractions import Fraction
@lru_cache(None)
def ints(e,h):
    if not e:return ((),)
    return tuple((i,)+x for i in range(1,min(h,e)+1) for x in ints(e-i,i))
@lru_cache(None)
def zero(R,C):
    if not R:return int(not C)
    r,*rest=R
    if r>len(C):return 0
    # Each actual column is labelled; repeated nonzero marginals are still distinct.
    z=0
    for S in combinations(range(len(C)),r):
        t=list(C)
        for i in S:t[i]-=1
        z+=zero(tuple(rest),tuple(sorted((j for j in t if j>0),reverse=True)))
    return z
def run(e):
    F=factorial(e);M=comb(e,2);t=ints(e,e);cases=0
    for ix,R in enumerate(t):
        if max(R)==1:continue
        for C in t[ix:]:
            if max(C)==1:continue
            z=zero(R,C)*prod(factorial(x) for x in R+C)
            v=Fraction(F-z,F);a=e-len(R);b=e-len(C)
            assert v>=min(Fraction(1,e),Fraction(a+b-1,M)),(e,R,C,v)
            cases+=1
    print(f'E={e}: {cases} nontrivial row/column-type pairs, exact collision bound PASS',flush=True)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--max-e',type=int,default=12);a=p.parse_args()
    for e in range(2,a.max_e+1):run(e)

~~~~~~


<a id="item-844287ef7ac5"></a>

### astra_max_plane/verify_positive_mask_duals.py

~~~~~~py
#!/usr/bin/env python3
"""Independent exact Hasse dual verifier. Standard library only; no optimizer, no floating arithmetic."""
from itertools import permutations
from math import comb,prod
from pathlib import Path
import json,sys
def sorted_vecs(n,cap,low=0):
 if not n:yield ();return
 for v in range(low,cap//n+1):
  for tail in sorted_vecs(n-1,cap-v,v):yield (v,)+tail
def run(c):
 k,D=c['k'],c['D']; assert D==2*k-1
 ex=sorted(sorted_vecs(3,D),key=lambda a:(sum(a),a))
 measures=[sorted(set(permutations(a))) for a in ex]
 table=[]
 for neg in (1,2,3):
  for left in sorted_vecs(neg,k-1):
   for right in sorted_vecs(3-neg,k-1-sum(left)):
    deriv=left+right
    row=[sum(((-1)**((sum(t[:neg])-sum(deriv[:neg]))%2))*prod(comb(x,j) for x,j in zip(t,deriv)) for t in block) for block in measures]
    if any(row):table.append(row)
 coefficients=[0]*len(ex);indices=set()
 for i,z in c['positive_dual']:
  assert i not in indices and 0<=i<len(table);indices.add(i)
  coefficients=[a+z*b for a,b in zip(coefficients,table[i])]
 assert len(ex)==c['terms'] and min(coefficients)==c['min_coefficient']>0
 print(k,D,len(ex),len(indices),min(coefficients),flush=True)
if __name__=='__main__':
 for p in sorted((Path(__file__).parent/'certificate_examples').glob('positive_obstruction3_k*.json'),key=lambda f:int(f.stem.split('k')[-1])):run(json.loads(p.read_text()))

~~~~~~


<a id="item-a9f1a29238de"></a>

### astra_max_plane/verify_rank_kernel.py

~~~~~~py
#!/usr/bin/env python3
"""Compare every cell (n,h,p,weight) and labeled multiplicity to the independently enumerated real-flat closure lattice."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from rank_defect_kernel import kernel
import sys
D=defaultdict(Counter)
for l in Path(sys.argv[1]).read_text().splitlines():
    if l.startswith('CELL '):
        n,h,p,w,q=map(int,l.split()[1:]);D[n,h,p][F(w,factorial(n))]=q
assert D
ct=wt=orb=tr=0
for (n,h,p),cells in sorted(D.items()):
    if h-p>int(sys.argv[2]) if len(sys.argv)>2 else h-p>3:continue
    z,no=kernel(n,p,h-p,True)
    assert z==cells,(n,h,p,z,cells)
    ct+=1;wt+=len(z);orb+=no;tr+=sum(z.values())
    print(f'n={n} h={h} p={p} k={h-p} distinct_weights={len(z)} orbits={no} labeled_traces={sum(z.values())} PASS',flush=True)
print(f'joint (n,h,p) strata {ct}, weight cells {wt}, orbits {orb}, labeled traces {tr}; all match',flush=True)

~~~~~~


<a id="item-fb1d5a8417dd"></a>

### astra_max_plane/verify_reciprocal_capacity.py

~~~~~~py
"""Rebuild both cone factors directly from Cayley cubic, invert Hadamard coordinates, check
all special-point intersections and exhaust possible binary jet supports. Exact integers only."""
from itertools import combinations,product
from math import comb
import sympy as s
def cay(v):
 e1=sum(v);e2=sum(a*b for a,b in combinations(v,2));e3=sum(a*b*c for a,b,c in combinations(v,3))
 return e1**3-4*e1*e2+4*e3
def geo():
 x,y,z=s.symbols('x y z');p,A,B,C=s.symbols('p A B C',nonzero=True);one=s.Integer(1)
 # A,B,C are inverse odd coordinates on the shared plane, NOT the x,y,z macro labels.
 Q1=s.cancel(cay((x,y,y,z))/(x+z)); Q2=s.cancel(cay((x,x,y,z))/(y+z))
 assert s.expand(Q1-Q2.xreplace({x:y,y:x}))==0
 O=s.ones(4)-2*s.eye(4)
 E=s.Matrix([[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1],[1,1,1,1]])
 old=O.inv()*s.Matrix([1/A,1/B,1/B,1/C]);XX,YY,YY2,ZZ=old
 assert YY==YY2
 subs={x:XX,y:YY,z:ZZ}; L=A+2*B+C
 # Each original Q1 corresponds to exactly one power of the line L, independently of
 # the actual input polynomial and its possible multiplicity K. The factor connecting
 # first nonzero jets is a unit at every point about to be counted.
 factor=s.cancel(Q1.subs(subs)/L);assert factor==-1/(2*A*B*C)
 chart={A:1/p,B:one,C:-2-1/p}
 on=lambda expr:s.factor(expr.subs(subs).subs(chart))
 xx,qq=on(x),on(Q2);wn=[s.factor(v.subs(chart)) for v in E*s.Matrix([A,B,B,C])]
 assert all(s.cancel(v-u)==0 for v,u in zip(wn,[2*(p+1)/p,2*(p+1)/p,-4,0]))
 assert s.cancel(xx+(p*p-p-1)/(2*(2*p+1)))==0
 assert s.cancel(qq-5*(p-1)*(p+1)/(4*(2*p+1)))==0
 f=p*p-p-1; fixed=(p+1)*p*(2*p+1)
 assert s.gcd(f,f.diff(p))==1 and s.gcd(f*(p-1),fixed)==1 and s.gcd(f,p-1)==1
 for h in (f,p-1):
  for u in [*wn[:3],factor.subs(chart),chart[A],chart[B],chart[C]]:
   num,den=s.fraction(s.cancel(u))
   assert s.degree(s.gcd(num,h),p)==0 and s.degree(s.gcd(den,h),p)==0
 # A direct first-jet test on 100 polynomials with independently variable cone exponents,
 # checking that division removes only the chosen cone factor, not the other two obligations.
 X1=s.cancel(XX);Q2inv=s.cancel(Q2.subs(subs));q=s.symbols('ell')
 for j,k,t in product(range(4),range(5),range(5)):
  # P=Q1^j Q2^k x^t, substitute L=ell, divide by ell^j, then set ell=0.
  leading=s.factor(factor.subs(chart))**j*qq**k*xx**t
  num,den=s.fraction(s.cancel(leading)); target=f**t*(p-1)**k
  assert s.rem(num,target,p)==0 and s.degree(s.gcd(den,target),p)==0
 print('direct Cayley factors:',Q1,Q2)
 print('Q1 under inverse =',factor,'times L; other-sheet zeros:',xx,qq,'; even coordinates:',wn)
 print('100 independent cone/external exponents retained after taking the first nonzero jet.')
def binary():
 count=0
 for g in range(37):
  for b in range(g+1):
   cap=g-b
   for K in range(g+1):
    # Enumerate all 3-axis monomials at L-exponent K permitted by their three point orders.
    n=g-K;ex={i+j for i in range(min(n,cap)+1)for j in range(min(n-i,cap)+1)if 0<=n-i-j<=cap}
    lo=max(0,b-K);hi=min(n,2*cap)
    assert ex==set(range(lo,hi+1)) and (not ex or max(ex)-min(ex)<=2*g-3*b+K)
    count+=1
 print('complete integer binary-jet support checks',count)
if __name__=='__main__':geo();binary()

~~~~~~


<a id="item-941305bdf74c"></a>

### astra_max_plane/verify_rectangular_threshold.py

~~~~~~py
"""Independent, exact rational rank of native Cartesian Hasse jets. Directly
constructs monomial matrices: does not use the white-response equations of the proof."""
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from math import comb
import time
def raw(X,Y,k,D):
 mon=[(i,n-i)for n in range(D+1)for i in range(n+1)]
 M=[]
 for x in X:
  for y in Y:
   if x==y==0:continue
   for d in range(k):
    for a in range(d+1):
     b=d-a;M.append([comb(i,a)*comb(j,b)*x**(i-a)*y**(j-b)if i>=a and j>=b else 0 for i,j in mon])
 A=DM.from_list(M,s.ZZ);w=DM.from_list([[int(i+j==0)for i,j in mon]],s.ZZ);r=A.rank();rw=A.vstack(w).rank()
 return r,rw
def verify(X,Y,k,pred):
 t=time.monotonic()
 for D,should in [(pred-1,False),(pred,True)]:
  r,rw=raw(X,Y,k,D);assert (rw>r)==should,(X,Y,k,D,r,rw)
 print(X,Y,'k',k,'minimum',pred,'seconds',round(time.monotonic()-t,2),flush=True)
if __name__=='__main__':
 for S,T in [([0,1],[0,1]),([0,1,2],[0,1,2]),([0,1,2],[0,1,3])]:
  N=len(S)-1
  verify(S,T,3,4*N+1)
  verify(S,T,4,5*N+1+int(S!=T))
 verify([0,1,2],[0,-1,1],3,9)
 verify([0,-1,1],[0,-2,2],3,8)
 print('exact original Q-ranks: PASS')

~~~~~~


<a id="item-00d3d7e0bde2"></a>

### astra_max_plane/verify_regular_marks.py

~~~~~~py
#!/usr/bin/env python3
"""Reproduce the proposed short-orbit parity correction directly on every labeled cut (no character formula assumed in the test)."""
from itertools import product,permutations
from math import prod,lcm
from fractions import Fraction as F
def ab(ds):
 elems=list(product(*(range(d)for d in ds)));return elems,lambda u,v:tuple((x+y)%d for x,y,d in zip(u,v,ds))
def di(t):return list(product(range(t),range(2))),lambda u,v:((u[0]+(-1)**u[1]*v[0])%t,(u[1]+v[1])%2)
def sym(t,alt=False):
 def invs(z):return sum(z[j]>z[k]for j in range(t)for k in range(j+1,t))
 P=[p for p in permutations(range(t))if not alt or invs(p)%2==0];return P,lambda u,v:tuple(u[x]for x in v)
def quat():
 # Q8 elements {-1,1}*{1,i,j,k}; sign 0 positive.
 return list(product(range(4),range(2))),lambda u,v:(u[0]^v[0],(u[1]+v[1]+int(u[0]>0 and v[0]>0 and (u[0]==v[0]or (u[0],v[0])in [(2,1),(3,2),(1,3)])))%2)
def run(name,grp):
 V,mul=grp;N=len(V);idx={x:i for i,x in enumerate(V)};tab=[[idx[mul(x,y)]for y in V]for x in V];I=next(j for j,r in enumerate(tab)if r==list(range(N)));inv=[next(j for j,z in enumerate(r)if z==I)for r in tab];conj=lambda g,h:tab[tab[g][h]][inv[g]]
 assert all(tab[tab[x][y]][z]==tab[x][tab[y][z]]for x in range(N)for y in range(N)for z in range(N))
 invol={x for x in range(N)if x!=I and tab[x][x]==I};cls=[]
 while invol:
  h=min(invol);C={conj(g,h)for g in range(N)};invol-=C;cls.append((h,C))
 ord4=[x for x in range(N)if tab[x][x]!=I and tab[tab[x][x]][tab[x][x]]==I];O=[tab[ord4[0]][ord4[0]]]if ord4 else [h for h,C in cls];assert len(O)%2
 # Real edge sets from group multiplication; compute all label cuts and their K_P, enforcing correction hit divisibility directly.
 edges=[[((1<<g)|(1<<tab[g][h])) for g in range(N)if g<tab[g][h]]for h in O]; assert all(len(o)==N//2 for o in edges)
 alls=(1<<N)-1; images=[]
 for p in tab:
  im=[0]*(1<<N)
  for S in range(1,1<<N):i=(S&-S).bit_length()-1;im[S]=im[S^(1<<i)]|(1<<p[i])
  images.append(im)
 for S in range(1,1<<(N-1)):
  K=sum(im[S]in(S,alls^S)for im in images);e=sum((S&f).bit_count()==1 for o in edges for f in o);assert e%K==0,(name,S,K,e)
 print(name,N,'selected',len(O),'pair-orbits; direct marked checks',2**(N-1)-1)
if __name__=='__main__':
 for name,data in [('C4',ab([4])),('V4',ab([2,2])),('C8',ab([8])),('C4x2',ab([4,2])),('E8',ab([2,2,2])),('D8',di(4)),('Q8',quat()),('C12',ab([12])),('A4',sym(4,True)),('D12',di(6)),('E8x2',ab([2,2,2,2]))]:run(name,data)

~~~~~~


<a id="item-c11ac5c70712"></a>

### astra_max_plane/verify_second_gap_by_values.py

~~~~~~py
#!/usr/bin/env python3
"""Independent n=4, D=2k-2 rank certificate. Evaluate one-variable generating series at integer label assignments instead of extracting individual four-variable monomial rows. Only a full minor certifies anything."""
from itertools import permutations,combinations
from math import comb
import sys,random,time,json
from pathlib import Path
import numpy as np
from fast_exact_modblock import rank_full
def partition(total,parts,lo=0):
 if parts==0:
  if total==0:yield ()
  return
 if parts==1:
  if total>=lo:yield(total,)
  return
 for a in range(lo,total//parts+1):
  for rest in partition(total-a,parts-1,a):yield(a,)+rest
def run(k=39,p=65521,ns=650):
 start=time.monotonic();L=k-1;cap=L-10;sh=[v for w in range(cap+1)for v in partition(w,4)];sizes=np.array([sum(x)for x in sh],dtype=np.int64)
 exps=[];beg=[]
 for s in sh:beg.append(len(exps));exps.extend(set(permutations(s)))
 ee=np.array(exps,dtype=np.int64);beg=np.array(beg)
 cat=[comb(2*s,s)//(s+1)%p for s in range(L+1)]
 cw=np.array([0]+[(-2*cat[s-1])%p for s in range(1,L+1)],dtype=np.int64)
 rr=np.array([0,0]+[((2*m-3)*pow(cat[m-1],-1,p))%p for m in range(2,L+1)],dtype=np.int64)
 rng=random.Random(700099309);blocks=[]
 for ix in range(ns):
  s=[rng.randrange(p) for _ in range(4)];powers=np.array([[pow(x,v,p) for v in range(L+1)] for x in s],dtype=np.int64)
  ev=np.ones(len(exps),dtype=np.int64)
  for i in range(4):ev=ev*powers[i,ee[:,i]]%p
  ev=np.add.reduceat(ev,beg)%p
  e=np.array([1],dtype=np.int64)
  for a in s:e=np.convolve(e,np.array([1,-2*a,a*a%p],dtype=np.int64))%p
  series={():np.array([1]+[0]*L,dtype=np.int64)}
  def conv(T):
   if T not in series:series[T]=np.convolve(conv(T[:-1]),cw*powers[T[-1]]%p)[:L+1]%p
   return series[T]
  for h in (2,3):
   for T in combinations(range(4),h):
    moment=conv(T)*rr%p
    # [t^L] of spring(monomial)*all 1- and 2-axis factors,
    # m_alpha transform included in rr before the final convolution.
    bydegree=np.convolve(e,moment)[:L+1]%p
    blocks.append(ev*bydegree[L-sizes]%p)
 mat=np.stack(blocks);print('independent signs-series rows',mat.shape,'k',k,'degree',2*k-2,'p',p,'generation',round(time.monotonic()-start,2),flush=True)
 yes,r=rank_full(mat,p,32);print('full finite-field minor',yes,'size',r,'theorem' if yes else 'inconclusive','total',round(time.monotonic()-start,2),flush=True)
 return yes
if __name__=='__main__':
 run(*map(int,sys.argv[1:]))

~~~~~~


<a id="item-6ef87306996f"></a>

### astra_max_plane/verify_seven17_nocut.py

~~~~~~py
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

~~~~~~


<a id="item-38630e62c0ea"></a>

### astra_max_plane/verify_seven_393.py

~~~~~~py
"""Stdlib, independent native replay and full augmented symmetry group enumeration of the 393-fold certificate."""
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
from itertools import permutations,product
import json
def go():
 R=Path(__file__).parent/'certificate_examples'
 J=json.loads((R/'tight_cyclic_7_393_g0.json').read_text());C={}
 for r in J['planes']:
  a=tuple(r['normal']);d=r['mult'];assert len(a)==7 and type(d)is int and d>0 and a not in C and all(type(j)is int for j in a);C[a]=d
 m=sum(C.values());A={a+(2-sum(a),):d for a,d in C.items()};assert all(max(z)<=1 and sum(z)==2 for z in A)
 y={s:sum(d for a,d in C.items()if sum(a[i]for i in range(7)if s>>i&1)==1)for s in range(128)}
 assert m==1019 and y[0]==0 and y[15]==394 and sum(k==393 for k in y.values())==126 and F(1019)-F(363*393,140)==F(1,140)
 axis=[sum(d for a,d in C.items()if a[i]!=0)for i in range(7)]
 # All automorphisms must preserve the unique exceptional 4|4 split. Enumerate all 2*(4!)^2 and test multisets.
 G=[]
 for swap in range(2):
  x=tuple(range(4*swap,4*swap+4));z=tuple(range(4-4*swap,8-4*swap))
  for u,v in product(permutations(x),permutations(z)):
   p=u+v
   if all(A.get(tuple(a[i]for i in p))==d for a,d in A.items()):G.append(p)
 assert len(G)==9
 print('n7 k393: %d distinct units, %d sheets; exact 126x393, 1x394; native degrees %s, full stabilizer %d, harmonic optimum.'%(len(C),m,axis,len(G)))
if __name__=='__main__':go()

~~~~~~


<a id="item-2df99082fa99"></a>

### astra_max_plane/verify_seven_cutless_uniform.py

~~~~~~py
"""Independent 7D native verifier, exactly optimal fractional no-cut facet counts and primitive positive period."""
import json,sys
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
from math import lcm
R=Path(__file__).parent
w=(660,5,184,243);q=(8,28,56,35);cap=8820
rep=[(1,(-2,-2,1,1,1,1,1,1)),(1,(-1,-1,-1,1,1,1,1,1)),(1,(-1,0,0,0,0,1,1,1)),(2,(0,0,0,0,1,1,1,1))]
s=[(6,0,0,20),(5,0,30,0),(3,12,21,12),(0,6,24,18)];bs=[28,56,280,70];N=[1455,834,19220,2720]
def main(f):
 assert sum(x*y for x,y in zip(q,w))==24229 and F(24229,8820).denominator==8820
 assert all(sum(x*y for x,y in zip(v,w))==cap for v in s)
 assert all(sum(n*v[t]for n,v in zip(N,s))==8820*q[t]for t in range(4))and sum(N)==24229
 assert lcm(*[F(n,8820*c).denominator for n,c in zip(N,bs)])==246960
 J=json.loads(Path(f).read_text());seen=set();H=[0]*128;D=Counter()
 for v in J['planes']:
  u=tuple(v['normal']);d=v['den'];n=v['mult'];assert len(u)==7 and type(n)is int and n>0 and (d,u)not in seen;seen.add((d,u));a=u+(2*d-sum(u),);j=rep.index((d,tuple(sorted(a))));D[j]+=n
  for S in range(128):
   if sum(x for i,x in enumerate(u)if S>>i&1)==d:H[S]+=n
 assert J['k']==8820 and J['m']==24229 and H==[0]+[8820]*127 and [D[j]for j in range(4)]==N
 print('native levels {0:1,8820:127}, maximal-noncut types',dict(sorted(D.items())),'total',sum(D.values()),'actual first unrestricted 8820, S8 246960')
if __name__=='__main__': main(sys.argv[1]if len(sys.argv)>1 else R/'certificate_examples/cutless7_first_q01_c5c3.json')

~~~~~~


<a id="item-3cc53f9623e5"></a>

### astra_max_plane/verify_seven_eight_positive.py

~~~~~~py
"""K4,4 native real cover (no solver), then all-type near-facet replay for forcing actual cuts."""
from collections import Counter
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
import json,sys
P=Path(__file__).parent
T=[(1,1,1,-5),(1,-5,1,1),(1,1,-1,1),(0,1,1,-4),(-1,1,1,1),(1,-4,0,1)];L=[1,1,0,1,0,1];Q=[(x,)*4+t for x,t in zip(L,T)];G=[tuple(int(i in(a,b))for i in range(8))for a in range(4)for b in range(4,8)];A=G+Q;J=json.loads((P/'certificate_examples/small7_k8_m22_genuine.json').read_text());B=[]
for r in J['planes']:
 assert r['den']==1 and r['mult']==1;v=tuple(r['normal']);B.append(v+(2-sum(v),))
assert Counter(A)==Counter(B)and all(sum(a)==2 and max(a)==1 for a in A)
counts=Counter();minv=100
for k in range(5):
 for s in combinations(range(8),k):
  if k==4 and 7 in s:continue
  h=sum(sum(a[i]for i in s)==1 for a in A);counts[h]+=1
  if not s:assert h==0;continue
  g=sum(sum(a[i]for i in s)==1 for a in G);b=h-g;minv=min(minv,h)
  if k==1:assert g==4==b
  elif k==2 and min(s)<4<=max(s):assert g==6 and b==2
  else:assert g>=8
assert minv==8 and counts=={0:1,8:75,9:14,10:13,11:8,12:12,13:2,14:2,16:1};print('22 true unit planes reconstructed from K4,4 + 6 rows. Native multiset and all 128 splits:',dict(sorted(counts.items())))
w=(660,5,184,243);cap=8820;wc=lambda q:sum(x*y for x,y in zip(q,w));q=(8,28,56,35);ex=22*cap-8*wc(q);assert ex==208
near=set()
for l in Path(sys.argv[1]if len(sys.argv)>1 else P/'verification_logs/seven_17_native_types.txt').read_text().splitlines():
 s=tuple(map(int,l.split()[:4]));assert wc(s)<=cap
 if wc(s)>=cap-ex:assert wc(s)==cap;near.add(s)
assert near=={(6,0,0,20),(5,0,30,0),(3,12,21,12),(0,6,24,18)}and wc((1,6,15,10))<cap-ex
assert not any((ex-184*j)%5==0 for j in range(ex//184+1));print('21-fold capacity exclusion ratio',F(8*wc(q),cap),'; true noncut 22-fold impossible, excess=208 not representable')

~~~~~~


<a id="item-a3ee05d380a4"></a>

### astra_max_plane/verify_seven_four_symmetries.py

~~~~~~py
"""Native integer replay of the four *actual* first LP-optimal uniform periods for the 7-cube."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb
from pathlib import Path
import json
D=Path(__file__).parent/'certificate_examples'
def load(name):
 J=json.loads((D/name).read_text());C=Counter()
 for r in J['planes']:
  v=tuple(r['normal']);v=v+(2-sum(v),);c=r.get('mult',r.get('multiplicity'));assert v not in C and type(c)is int and c>0;C[v]=c
 return C
def check(C,k,name,swaps=(),rotation=False):
 for a,u in C.items():
  assert len(a)==8 and sum(a)==2 and max(a)<=1 and type(u)is int and u>0
  for i in swaps:
   b=list(a);b[i],b[i+1]=b[i+1],b[i];assert C[tuple(b)]==u
  if rotation:assert C[a[1:]+a[:1]]==u
 Y=[sum(m for a,m in C.items()if sum(a[j]for j in range(7)if S>>j&1)==1)for S in range(128)]
 assert Y[0]==0 and Y[1:]==[k]*127 and sum(C.values())==Fraction(363,140)*k
 print(name, 'k',k,'multiplicity',sum(C.values()),'distinct',len(C),'native',dict(Counter(Y)))
def main():
 check(load('first_period_n7_k140.json'),140,'unrestricted')
 B=Counter()
 for s in range(1,128):
  t=s.bit_count();assert 420%(t*comb(7,t))==0;B[tuple(s>>j&1 for j in range(7))+(2-t,)]=420//(t*comb(7,t))
 check(B,420,'visible-S7',range(6))
 check(load('seven_round_j000_k0560.json'),560,'regular-C8',rotation=True)
 v=json.loads((D/'fib_sym_first_N008.json').read_text())['pair_and_star'];assert len(v)==6
 C=Counter()
 for U in combinations(range(8),2):C[tuple(int(i in U)for i in range(8))]=v[0]
 for j,z in enumerate(v[1:],2):
  for h in range(8):
   for U in combinations([i for i in range(8)if i!=h],j+1):C[tuple(1-j if i==h else int(i in U)for i in range(8))]=z
 check(C,1680,'whole-S8',range(7))
if __name__=='__main__':main()

~~~~~~


<a id="item-19a473d9eb80"></a>

### astra_max_plane/verify_seven_six_positive.py

~~~~~~py
"""Independent 127-cut replay, a second graph-and-six-sets reconstruction, and four-shape profile checks."""
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb
import json
P=Path(__file__).parent/'certificate_examples'/'small7_k6_m17_genuine.json';J=json.loads(P.read_text());A=[]
for r in J['planes']:
 x=[F(v,r['den'])for v in r['normal']];assert len(x)==7 and r['mult']==1;A.append(tuple(x+[2-sum(x)]))
U={0,1,2,3,6};V={4,5,7};C=Counter()
for i in U:
 for j in V:
  if(i in(0,1)and j==4)or(i in(2,3)and j==5):continue
  v=tuple(int(k in(i,j))for k in range(8));C[v]+=1
def norm(pos,neg,mag):return tuple(1 if i in pos else -mag if i in neg else 0 for i in range(8))
for p,n,m in [(U,{7},3),(U,V,1),({0,1,4},{5},1),({1,2,4,5,6},{7},3),({2,3,5},{4},1),({0,3,4,5,7},{6},3)]:C[norm(p,n,m)]+=1
assert C==Counter(A)and len(C)==17;h={};T={0:Counter(),1:Counter(),2:Counter(),3:Counter(),4:Counter()}
for s in range(128):
 X={i for i in range(8)if s>>i&1};v=sum(c for a,c in C.items()if sum(a[i]for i in X)==1);xx=set(range(8))-X;assert v==sum(c for a,c in C.items()if sum(a[i]for i in xx)==1);h[s]=v;T[min(len(X),len(xx))][v]+=1
assert h[0]==0 and Counter(h[s]for s in range(1,128))=={6:57,7:26,8:32,9:6,10:5,11:1};assert len(C)==17 and all(sum(a)==2 and max(a)==1 for a in C);print('17 integer unit planes, original and complementary sides agree at all 128 cuts; native histogram',dict(sorted(Counter(h.values()).items())),'layer detail',T)
print('lower: assumed sixteen; all no-cut except 48, next <=40; total',16*48,6*127,'singleton tight',16*3,6*8,'pair excess',16*12-6*28)

~~~~~~


<a id="item-56f0a46bb9a6"></a>

### astra_max_plane/verify_seven_sym_examples.py

~~~~~~py
#!/usr/bin/env python3
'''Expand distinct native affine normals, attest full S8 invariance and the exact universal orbit lower bound.'''
import itertools,json,sys
from pathlib import Path
from collections import Counter
def check(path):
 J=json.loads(Path(path).read_text());n=7;N=8;assert J['n']==7;k=J['k'];C=Counter()
 for o in J['orbits']:
  b=o['deficit'];z=o['mult'];assert len(b)==8 and all(type(t)is int and t>=0 for t in b)and sum(b)==6 and type(z)is int and z>0
  for a in set(itertools.permutations(tuple(1-x for x in b))): C[a]+=z
 r=J['central_const'];assert type(r)is int and r>=0
 # The sole constant normalized normal is 1/4 on every augmented label; it hits exactly 4|4.
 y=[sum(v for a,v in C.items()if sum(a[i]for i in range(n)if s>>i&1)==1)+r*(s.bit_count()==4) for s in range(128)]
 assert y[0]==0 and min(y[1:])>=k
 for t in range(7):
  for a,v in C.items(): assert C[a[:t]+(a[t+1],a[t])+a[t+2:]]==v
 lower=8*sum((k+D-1)//D for D in (7,12,15))+4*(k//16)+min(k%16,4)
 assert sum(C.values())+r==J['m']==lower
 print('k',k,'full S8 optimum',lower,'native hit multiplicities',sorted(set(y[1:])))
if __name__=='__main__':
 R=Path(__file__).parent/'certificate_examples'
 for k in [12,393,404]:check(R/('seven_sym_k%d.json'%k))

~~~~~~


<a id="item-6093e7de1b96"></a>

### astra_max_plane/verify_short_periods.py

~~~~~~py
"""Exact first harmonic-equality period certificates n=7,8. Stdlib only; no search or signed deduction.
The 8D certificate input consists of SEVEN tuples only: generate 128 nonbinary planes, reconstruct
integer binary counts by Boolean Möbius inversion, then recompute the complete real-incidence vector."""
from itertools import product
from collections import Counter
from fractions import Fraction
from math import comb
from pathlib import Path
import json
GEN=[
(-2,0,1,1,0,1,1,1),(-2,0,1,1,1,1,0,1),
(-1,-1,1,1,1,1,0,1),(-2,-1,1,1,1,1,0,1),
(-2,1,-1,0,1,1,0,1),(-3,1,1,1,0,1,0,1),
(-2,-1,1,1,0,0,1,1)]
def orbit(v):
 pairs=tuple(v[2*i:2*i+2]for i in range(4));out=set()
 for f in product((0,1),repeat=4):
  q=tuple(u[::-1]if z else u for u,z in zip(pairs,f))
  for s in range(4):out.add(sum(q[s:]+q[:s],()))
 return out
def values(normals,n):
 return [sum(ct for v,ct in normals.items()if sum(a for j,a in enumerate(v)if s>>j&1)==1)for s in range(1<<n)]
def eight():
 n=8;k=280;N=1<<n;orbs=list(map(orbit,GEN));Q=set.union(*orbs);assert len(Q)==sum(map(len,orbs))==128;H=Counter({x:1 for x in Q});res=[(k if s else 0)-x for s,x in enumerate(values(H,n))]
 for i in range(n):
  for s in range(N):
   if s>>i&1:res[s]-=res[s^(1<<i)]
 for s in range(1,N):
  t=s.bit_count();assert res[s]%t==0;res[s]=res[s]//t*(-1)**(t-1)
 for i in range(n):
  for s in range(1,N):
   if not s>>i&1:res[s]-=res[s|(1<<i)]
 stat=[]
 for t in range(1,n+1):
  v=[res[s]for s in range(1,N)if s.bit_count()==t];assert min(v)>=0;stat.append((t,min(v),max(v),sum(v),sum(bool(x)for x in v)))
 for s in range(1,N):
  if res[s]:H[tuple(s>>j&1 for j in range(n))]+=res[s]
 assert len(H)==291 and sum(H.values())==761 and values(H,n)==[0]+[280]*255
 print('8D seven orbit lengths',list(map(len,orbs)), 'binary (layer,min,max,total,distinct)',stat)
 print('8D original 256 points:',Counter(values(H,n)),'total',sum(H.values()),'different',len(H))
 return H
if __name__=='__main__':
 base=Path(__file__).parent;H=eight();c=json.loads((base/'certificate_examples/first_period_n8_k280.json').read_text());assert Counter({tuple(x['normal']):x['multiplicity']for x in c['planes']})==H
 c=json.loads((base/'certificate_examples/first_period_n7_k140.json').read_text());H=Counter({tuple(x['normal']):x['multiplicity']for x in c['planes']});assert values(H,7)==[0]+[140]*127 and sum(H.values())==363
 print('7D original 128 points:',Counter(values(H,7)),'total',sum(H.values()),'different',len(H))

~~~~~~


<a id="item-997c01c5fba6"></a>

### astra_max_plane/verify_short_white_witness.py

~~~~~~py
"""Rebuild the 109-term S5 certificate in the four ORIGINAL sign coordinates.
Independent of split-ring equations and rank code. Python integers; all jets, all corners."""
from itertools import combinations
from functools import lru_cache
from collections import defaultdict
from math import comb
from pathlib import Path
import json,time
def m(a,b):return tuple(x+y for x,y in zip(a,b))
Z=(0,)*4;ONE={Z:1}
def add(a,b,s=1):
 out=a.copy()
 for x,v in b.items():out[x]=out.get(x,0)+s*v
 return {x:v for x,v in out.items()if v}
def mul(a,b):
 out=defaultdict(int)
 for x,v in a.items():
  for y,w in b.items():out[m(x,y)]+=v*w
 return {x:v for x,v in out.items()if v}
def run():
 t=time.monotonic();d=json.loads((Path(__file__).parent/'certificate_examples/centered_four_k20_D39.json').read_text())
 k=d['k'];D=d['D'];L=k-1;cap=(D-5)//2
 y=[{Z[:i]+(1,)+Z[i+1:]:1}for i in range(4)];yy={}
 for e in y:yy=add(yy,e)
 # t=(5y_i-Σy)/(5-4Σy); multiply the final ordinary 4d equation by 5^cap.
 v=[add(add({},e,5),yy,-1)for e in y]+[add({},yy,-1)]
 E=[ONE]+[{}for _ in range(5)]
 for a in v:
  for i in reversed(range(1,6)):E[i]=add(E[i],mul(a,E[i-1]))
 assert not E[1]
 B=add({Z:5},yy,-4);base=[ONE]
 for j in range(cap):base.append(mul(base[-1],B))
 @lru_cache(None)
 def product(a):
  if a==Z:return ONE
  i=next(i for i,v in enumerate(a)if v)
  b=list(a);b[i]-=1;return mul(E[i+2],product(tuple(b)))
 P={}
 for a,z in d['centered_squared_jet']:
  w=sum((i+2)*t for i,t in enumerate(a));P=add(P,mul(product(tuple(a)),base[cap-w]),z)
 assert P[Z]==5**cap*d['normalization']
 # Build f_S=P ∏_{i not in S}√(1−4y_i), then substitute all 16 true sign germs.
 cat=[comb(2*i,i)//(i+1)for i in range(k)];sqrt=[1]+[-2*c for c in cat[:-1]]
 def times(f,i):
  out=defaultdict(int)
  for a,z in f.items():
   b=list(a);d0=sum(a)
   for j in range(k-d0):
    b[i]=a[i]+j;out[tuple(b)]+=z*sqrt[j]
  return {a:z for a,z in out.items()if z}
 layers={0:P}
 for s in range(1,16):
  bit=s&-s;layers[s]=times(layers[s^bit],bit.bit_length()-1)
 peak=max((15^s).bit_count()+2*sum(a)for s,f in layers.items()for a in f);assert peak==D
 traces=[]
 for s in range(16):
  f=layers[15^s]
  for i in reversed(range(4)):
   if s>>i&1:f=times(f,i)
  traces.append(f)
 for eps in range(16):
  f=defaultdict(int)
  for s,tr in enumerate(traces):
   sign=(-1)**((s&eps).bit_count())
   for a,z in tr.items():f[a]+=sign*z
  if eps==0:assert f[Z]==16*5**cap*d['normalization']
  else:assert not any(f.values())
 print('PASS short 109-source certificate: actual four-dimensional degree',peak,'number of full k-jet positions at every original corner',comb(k+3,4),'all 15 red vanish; white',16*5**cap*d['normalization'],'integer scale 5^'+str(cap),'elapsed',round(time.monotonic()-t,2))
if __name__=='__main__':run()

~~~~~~


<a id="item-6cd2f6543ddf"></a>

### astra_max_plane/verify_shortest_trace_flats.cpp

~~~~~~cpp
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <unordered_set>
#include <vector>
using namespace std;using U=uint64_t;constexpr int prime=257;int inv_[prime];
static int bc(int n,int k){int z=1;for(int i=1;i<=k;++i)z=z*(n-i+1)/i;return z;}
static int mod(int x){x%=prime;return x<0?x+prime:x;}
static void run(int n){const int d=n+1,L=1<<n;int C[64][7]={},w[64]={},Q=1;
 for(int s=1;s<=n;s++)Q=lcm(Q,s*bc(n,s));
 for(int x=0;x<L;x++){C[x][0]=1;for(int j=0;j<n;j++)C[x][j+1]=x>>j&1;if(x){int s=__builtin_popcount(unsigned(x));w[x]=Q/(s*bc(n,s));}}
 unordered_set<U> cur{0},next;long long total=0,eq=0;array<long long,7>seen{},equal{};
 for(int r=0;r<=n;r++){
  if(r)cout<<" n="<<n<<" affine dimension="<<r-1<<" #traces="<<cur.size()<<'\n'<<flush;
  for(U F:cur){
    if(r){int s=n,mass=0;for(U a=F;a;a&=a-1){int x=__builtin_ctzll(a);s=min(s,__builtin_popcount(unsigned(x)));mass+=w[x];}if(s*mass>Q){cerr<<"counter n="<<n<<" mask="<<F<<" min="<<s<<" mass="<<mass<<"/"<<Q<<endl;exit(1);}total++;seen[s]++;if(s*mass==Q){eq++;equal[s]++;}}
   if(r==n)continue;
   int pivot[7][7]={},pr=0;
   auto reduce=[&](int*v){for(int j=0;j<d;j++)if(pivot[j][j]&&v[j]){int a=v[j];for(int l=j;l<d;l++)v[l]=mod(v[l]-a*pivot[j][l]);}};
   for(U a=F;a&&pr<r;a&=a-1){int x=__builtin_ctzll(a),v[7];copy(C[x],C[x]+d,v);reduce(v);int j=0;while(j<d&&!v[j])j++;if(j<d){int b=inv_[v[j]];for(int l=j;l<d;l++)pivot[j][l]=mod(b*v[l]);pr++;}}
   assert(pr==r);
   array<pair<U,U>,64> a;int z=0;for(int x=0;x<L;x++)if(!(F>>x&1)){int v[7];copy(C[x],C[x]+d,v);reduce(v);int j=0;while(j<d&&!v[j])j++;assert(j<d);int b=inv_[v[j]];U key=0;for(int j=0;j<d;j++)key=key*prime+mod(v[j]*b);a[z++]={key,U(1)<<x};}
   sort(a.begin(),a.begin()+z);for(int i=0;i<z;){int j=i;U add=0;while(j<z&&a[i].first==a[j].first)add|=a[j++].second;if(!(add&1))next.insert(F|add);i=j;}
  }
  cur.swap(next);next.clear();
 }
 cout<<"PASS n="<<n<<" all attainable nonempty nonorigin real hyperplane traces="<<total<<" attained equality="<<eq<<" per min:";
 for(int i=1;i<=n;i++)cout<<" "<<i<<":"<<seen[i]<<"/"<<equal[i];cout<<endl;
}
int main(int argc,char**argv){for(int i=1;i<prime;i++)for(int j=1;j<prime;j++)if(i*j%prime==1){inv_[i]=j;break;}int nmax=argc>1?atoi(argv[1]):6;assert(nmax<=6);for(int n=1;n<=nmax;n++)run(n);}

~~~~~~


<a id="item-9b98f0116330"></a>

### astra_max_plane/verify_skew_ci_multipuncture.py

~~~~~~py
"""Hasse ranks on genuinely nonCartesian intersections of split plane/P3 hypersurfaces.
No CI local parameters, no assumed axis alignment and no transformation from a rectangular grid.
Each degree class is an independent family of random rational affine hyperplanes;
all cross intersections must be finite, distinct and have nonsingular original normals mod p.
"""
import math,itertools,random,numpy as np
from functools import lru_cache
R=random.Random(611223)
def rr(A,p):
 A=np.asarray(A,dtype=np.int64).copy()%p;k=0
 if not len(A):return 0
 for j in range(A.shape[1]):
  v=np.flatnonzero(A[k:,j])
  if not len(v):continue
  h=k+int(v[0]);A[[k,h]]=A[[h,k]];t=(A[k,j:]*pow(int(A[k,j]),-1,p))%p
  ids=np.flatnonzero(A[k+1:,j])+k+1
  if len(ids):A[ids,j:]=(A[ids,j:] - A[ids,j,None]*t)%p
  k+=1
  if k==len(A):break
 return k
def xsolve(cols,p):
 a=np.array(cols,dtype='int64')%p;d=len(a)
 for j in range(d):
  v=np.flatnonzero(a[j:,j])
  if not len(v):return None
  k=j+int(v[0]);a[[j,k]]=a[[k,j]];a[j]=a[j]*pow(int(a[j,j]),-1,p)%p
  for i in range(d):
   if i!=j:a[i]=(a[i]-a[i,j]*a[j])%p
 return tuple(a[:,-1])
def build(axis,p):
 n=len(axis)
 for attempt in range(40000):
  fam=[[tuple(R.randrange(1,p) for _ in range(n+1)) for _ in range(m)] for m in axis]
  pts=[xsolve(C,p) for C in itertools.product(*fam)]
  if None not in pts and len(set(pts))==len(pts):return pts
 raise Exception('could not construct generic hyperplane families')
@lru_cache(None)
def mons(n,d):return tuple(t for t in itertools.product(range(d+1),repeat=n) if sum(t)<=d) if d>=0 else ()
def raw(x,m,d,p):
 n=len(x);mon=np.array(mons(n,d));basic=mons(n,m-1);N=len(mon);r=[]
 b=[np.array([[math.comb(k,l)*pow(int(a),k-l,p)%p if k>=l else 0 for k in range(d+1)] for l in range(m)]) for a in x]
 for e in basic:
  v=np.ones(N,dtype='int64')
  for j in range(n):v=v*b[j][e[j],mon[:,j]]%p
  r.append(v)
 return np.array(r)
checks=0
for ax,p in [((2,5),13),((2,6),17),((3,6),23),((2,2,5),29),((2,3,6),47)]:
 X=build(ax,p);N=len(X);n=len(ax);sig=sum(i-1 for i in ax);g=max(ax)-min(ax)
 @lru_cache(None)
 def ev(m,d):return [raw(x,m,d,p) for x in X]
 @lru_cache(None)
 def full(m,d):return rr(np.vstack(ev(m,d)),p)
 for t in range(1,g+1):
  for T in {tuple(range(t)),tuple(sorted(R.sample(range(N),t)))}:
   def hf(j):return rr(np.vstack([ev(1,j)[i] for i in T]),p) if j>=0 else 0
   rho=next(j for j in range(t) if hf(j)==t)
   for m in range(1,4):
    if (n,m)==(3,3) and ax==(2,3,6):continue
    D=(m-1)*min(ax)+sig-rho
    def v(d):return full(m,d)-rr(np.vstack([x for i,x in enumerate(ev(m,d)) if i not in T]),p)
    assert v(D-1)==0 and v(D)>0;(checks:=checks+2)
    for d in range(D,D+g-rho-1):
     pred=sum(t-hf(sig-1-(d-sum(a*i for a,i in zip(ax,h)))) for h in mons(n,m-1) if sum(h)==m-1)
     assert v(d)==pred,(ax,p,t,T,m,d,v(d),pred)
     checks+=1
 print('PASS nonparallel CI',ax,'char',p,'cumulative',checks,flush=True)
print('PASS',checks,'non-Cartesian joint Hasse tests')

~~~~~~


<a id="item-bfdb6f598a2b"></a>

### astra_max_plane/verify_sparse_antichain_catalog.py

~~~~~~py
"""Independent finite search over all full-rank exceptional passports for r<=4, arbitrary signs."""
from collections import defaultdict
from itertools import combinations,product
from functools import lru_cache
from fractions import Fraction as Q
from math import comb
def inv(matrix):
 r=len(matrix);a=[[Q(z>>i&1) for i in range(r)]+[Q(i==j)for i in range(r)]for j,z in enumerate(matrix)]
 for i in range(r):
  j=next((j for j in range(i,r)if a[j][i]),None)
  if j is None:return None
  a[i],a[j]=a[j],a[i];d=a[i][i];a[i]=[x/d for x in a[i]]
  for j in range(r):
   if j!=i and a[j][i]: d=a[j][i];a[j]=[x-d*y for x,y in zip(a[j],a[i])]
 return [row[r:] for row in a]
def rank(rows,r):
 piv={}
 for v in rows:
  x=[Q(v>>i&1)for i in range(r)]
  for i,p in sorted(piv.items()):
   if x[i]:
    f=x[i];x=[a-f*b for a,b in zip(x,p)]
  i=next((i for i,y in enumerate(x)if y),None)
  if i is not None:
   z=x[i];piv[i]=[y/z for y in x]
 return len(piv)
def profile(b,d):
 r=len(b);S=[Q(0)]
 for x in b:S+=[v+x for v in S]
 if any(x.denominator==1 and x<=0 for x in S[1:]):return
 H={i:int(s)for i,s in enumerate(S)if s.denominator==1 and 1<=s<=d}
 if any(s>i.bit_count()for i,s in H.items()):return
 if any(y!=x and y&x==y and H[y]>=H[x]for x in H for y in H):return
 if rank(H,r)<r:return
 return tuple(sorted((j.bit_count(),s)for j,s in H.items()))
def wt(p,r,d,n):
 W=Q(comb(n-r,d),d*comb(n,d))
 for j,s in p:W+=Q(comb(n-r,d-s),(d-s+j)*comb(n,d-s+j))
 return W
def catalog(d,r):
 found=set(); end=1<<r
 # All valid non-singleton rows correspond to s in 1..min(d,|J|).
 for M in combinations((j for j in range(1,end)if j.bit_count()>=2),r):
  T=inv(M)
  if not T:continue
  for u in product(*[range(1,min(d,j.bit_count())+1)for j in M]):
   b=tuple(sorted(sum(t*s for t,s in zip(row,u))for row in T))
   if 1 not in b:found.add(b)
 return {b:p for b in found if (p:=profile(b,d))is not None}
if __name__=='__main__':
 for d in range(1,5):
  for r in range(1,5):
   X=catalog(d,r);n=10000+d*100
   if r<=2:assert not X
   if r>=3:
    W={b:wt(p,r,d,n)for b,p in X.items()};best=max(W.values())
    assert [b for b,y in W.items()if y==best]==[(Q(1,2),)*r]
    for nn in range(d*(r-1),d*(r-1)+12):
     if nn-r<d or nn<=r:continue
     w2={b:wt(p,r,d,nn)for b,p in X.items()}
     assert w2[(Q(1,2),)*r]==max(w2.values())
     if nn>d*(r-1) or r>=4:assert sum(z==max(w2.values())for z in w2.values())==1
    if r==3:
     assert len(W)==(1 if d==1 else 2)
     if d>=2:assert max(W.values())-min(W.values())==Q(2*(n-2*d),n*(n-1)*(n-2))
   print('minimum d',d,'exception count',r,'full-rank antichain orbits',len(X),'PASS',flush=True)

~~~~~~


<a id="item-da18aacd39d4"></a>

### astra_max_plane/verify_sparse_stream.py

~~~~~~py
"""Read-only replay of an all-orbit high-dimensional negative sparse-support certificate.
Compile two independent native coefficient generators, supplying e.g. /tmp/e-neg and /tmp/e-full as last args."""
import subprocess,sys,json
from pathlib import Path
from fractions import Fraction as F
from math import comb,lcm
Q=json.loads(Path(sys.argv[1]).read_text());N=Q['N'];h=Q['smin'];y=Q['weights'];D=[comb(N,t)for t in range(1,N//2+1)];L=lcm(*D);assert len(y)==len(D) and sum(map(abs,y))*L<2**127;Y=[v*(L//d)for v,d in zip(y,D)];H=sum(F(1,i)for i in range(1,N));assert len(sys.argv)>=3
for prog in sys.argv[2:]:
 a=subprocess.run([prog,str(N),str(h)],text=True,input=' '.join(map(str,Y)),stdout=subprocess.PIPE,check=True);ct,M=map(int,a.stdout.split());assert ct==Q['all_types']and F(M,L)==F(Q['maximum']);gap=F(sum(y)*L,M)-H;assert gap==F(Q['gap'])and gap>0;print('native dimension',N-1,'support≥',h,'verified',ct,'gap',gap,flush=True)

~~~~~~


<a id="item-f4447003b4b7"></a>

### astra_max_plane/verify_sparse_thresholds.py

~~~~~~py
"""Independent, exact, integer/rational replay of the dimension transitions; grouped DEFICITS, never an LP."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb,lcm
from pathlib import Path
import json,sys
P=Path(__file__).parent
def parts(n,v=1):
 # Distinct ascending recursion, independent of original descending generator.
 if n==0:yield ();return
 for x in range(v,n+1):
  if n-x!=0 and n-x<x:continue
  for y in parts(n-x,x):yield(x,)+y
def profile(N,b):
 """H_{t}=number of t-sets having selected deficit sum t−1."""
 m=N//2;cnt=Counter(b);res={(0,0):1}
 for size,n in cnt.items():
  prev=res;res={}
  for (s,t),v in prev.items():
   for j in range(min(n,m-s,(m-1-t)//size)+1):
    key=s+j,t+j*size;res[key]=res.get(key,0)+v*comb(n,j)
 z=N-len(b)
 return [sum(d*comb(z,t-j)for (j,u),d in res.items()if u==t-1 and 0<=t-j<=z)for t in range(1,m+1)]
def go(f):
 Q=json.loads(Path(f).read_text());N=Q['N'];h=Q['smin'];m=N//2;D=[comb(N,t)for t in range(1,m+1)];H=sum(F(1,t)for t in range(1,N));l=lcm(*D)
 if Q['mode']=='yes':
  y=[F(0)for t in D];W=0
  for b,v in Q['weights']:
   assert all(type(i)is int and i>0 for i in b)and sum(b)==N-2 and N-b.count(1)>=h;c=F(v);assert c>0;W+=c
   for i,s in enumerate(profile(N,b)):y[i]+=c*F(s,D[i])
  assert all(k==1 for k in y)and W==H
  print('YES: native dimension',N-1,'all supports ≥',h,'exact',m,'layers; rational full orbits',len(Q['weights']),'mass',W)
 else:
  wt=Q['weights'];assert len(wt)==m and all(type(v)is int for v in wt);scaled=[(l//d)*v for d,v in zip(D,wt)];M=0;ct=0
  for b in parts(N-2):
   if N-b.count(1)<h:continue
   cols=profile(N,b);M=max(M,sum(x*y for x,y in zip(cols,scaled)));ct+=1
  assert M>0 and (l*sum(wt))*H.denominator>M*H.numerator
  print('NO: native dimension',N-1,'all supports ≥',h,'types',ct,'exact separating gap',F(l*sum(wt),M)-H)
if __name__=='__main__':
 if len(sys.argv)==1:
  Q=[P/'certificate_examples/sparsity_N23_s5_no.json',P/'certificate_examples/sparsity_N24_s6_yes.json']
 else:Q=sys.argv[1:]
 for path in Q:go(path)

~~~~~~


<a id="item-3105b5829cc8"></a>

### astra_max_plane/verify_ten_cutless_first.py

~~~~~~py
"""Stock-Python, independently reconstruct EVERY integral column of no-cut S11 problem and all point equations.
Only exact dot products for fan certificate; --export PATH also writes an independently validated accelerator for C++."""
from pathlib import Path
import json,sys
from math import factorial,comb,prod
from collections import Counter
from itertools import combinations
from fractions import Fraction as F
from required_cut_mass_certificates import expand,partitions
P=Path(__file__).parent/'certificate_examples'
def go(out=None):
 J=json.loads((P/'ten_cutless_fan.json').read_text());order=list(map(tuple,J['order']));A=J['columns'];K=2520;lt=[t*(11-t)for t in range(1,6)];Y=[K//v for v in lt]
 assert len(A)==len(order)==29 and set(order)=={b for b in partitions(9)if max(b)>1} and Y==J['Y']
 for b,c in zip(order,A):
  a=expand(11,b);o=factorial(11)//prod(factorial(z)for z in Counter(a).values());v=[sum(sum(a[i]for i in s)==1 for s in combinations(range(11),t))for t in range(1,6)]
  assert [F(n*o,comb(11,t)*w)for t,(n,w)in enumerate(zip(v,lt),1)]==c
  assert all(z>=0 for z in c)and sum(c)
 n=len(A);FF=J['facets'];assert len(FF)==n-4
 for i,Fan in enumerate(FF):
  assert all(sum(p*q for p,q in zip(u,v))>=0 for u in Fan for v in A[i:])
 den=J['den'];inv=J['inv'];assert all(sum(u*v for u,v in zip(row,col))==den*(i==j)for i,row in enumerate(inv)for j,col in enumerate(A[-5:]))
 G=json.loads((P/'cutless10_full_generators.json').read_text());assert set(map(int,G))=={13,16,17,*range(19,32)}
 for q,V in G.items():
  q=int(q);h=[0]*5;m=0
  for b,x in V:
   assert type(x)is int and x>0;a=expand(11,b);assert all(v<=1 for v in a)and sum(a)==2 and sum(v!=0 for v in a)>2
   o=factorial(11)//prod(factorial(v)for v in Counter(a).values());m+=x*o
   for t in range(1,6):
    w=sum(sum(a[i]for i in s)==1 for s in combinations(range(11),t));assert w*o%comb(11,t)==0;h[t-1]+=x*(w*o//comb(11,t))
  assert h==[2520*q]*5 and m==7381*q
 print('ALL 29 literal orbit columns and all integral pruning halfspaces checked; genuine positive full-S11 systems q=13,16,17 and 19..31, all native nonzero point orbits.')
 if out:
  with open(out,'w')as f:
   print(n,*Y,file=f)
   for row in A:print(*row,file=f)
   for Fan in FF:
    print(len(Fan),file=f)
    for u in Fan:print(*u,file=f)
   print(den,file=f)
   for row in inv:print(*row,file=f)
if __name__=='__main__':go(sys.argv[1]if len(sys.argv)>1 else None)

~~~~~~


<a id="item-698dd425eb89"></a>

### astra_max_plane/verify_ten_witt.py

~~~~~~py
"""Rebuild every actual orbit via an independent pass (compose permutation closure, not orbit BFS); verify all 1023 points."""
from pathlib import Path
from itertools import combinations
from collections import Counter
import sys,json
I=tuple(range(11))
for s in sys.argv[1:]:
 J=json.loads(Path(s).read_text());G={I};F={I};gens=[tuple(v)for v in J['gens']];assert all(sorted(v)==list(I)for v in gens)
 while F:
  T={tuple(g[j]for j in v)for v in F for g in gens}-G;G.update(T);F=T
 O=Counter();rs=0
 for a,v in J['orbits']:
  assert v==int(v)>0 and len(a)==11 and max(a)<=1 and sum(a)==2 and sum(u!=0 for u in a)>2
  B={tuple(a[i]for i in p)for p in G};assert not(set(O)&B);O.update({u:v for u in B});rs+=1
 assert sum(O.values())==J['m']==7381*(J['k']//2520)and J['k']%2520==0
 vals=[0]*1024
 for a,v in O.items():
  sums=[0]
  for y in a[:10]:sums+=[x+y for x in sums]
  for j,t in enumerate(sums):
   if t==1:vals[j]+=v
 assert vals[0]==0 and min(vals[1:])==max(vals[1:])==J['k'];print(J['name'],len(G),'orbits',rs,'real distinct planes',len(O),'total',sum(O.values()),'coverage',Counter(vals),flush=True)

~~~~~~


<a id="item-e09844369f89"></a>

### astra_max_plane/verify_third_positive.py

~~~~~~py
"""Direct k=60 positive control for all deficiency-three series constraints.
Use the actual 20-fold polynomial on all 16 local branches; cube it before testing."""
from itertools import combinations,permutations
from math import comb
from pathlib import Path
import json,random
def run(mod=127,samples=17):
 data=json.loads((Path(__file__).parent/'certificate_examples/catalan_four_k20_D39.json').read_text())
 R0=[(list(set(permutations(sh))),v%mod) for sh,v in data['catalan_R']]
 cat=[comb(2*j,j)//(j+1)%mod for j in range(61)]
 def mul(a,b,n):
  c=[0]*n
  for i,x in enumerate(a):
   if x:
    for j,y in enumerate(b[:n-i]):c[i+j]=(c[i+j]+x*y)%mod
   if i+1>=n:break
  return c
 def inv(a,n):
  assert a[0]%mod;x=[pow(a[0],-1,mod)]
  for i in range(1,n):x.append(-sum(x[i-j]*a[j] for j in range(1,min(len(a)-1,i)+1))*x[0]%mod)
  return x
 rng=random.Random(302994)
 for _ in range(samples):
  v=[rng.randrange(1,mod) for _ in range(4)]
  powers=[[pow(b,j,mod)for j in range(61)]for b in v]
  roots=[[1]+[(-2*cat[j-1]*pow(b,j,mod))%mod for j in range(1,60)] for b in v]
  r=[0]*20
  for ps,c in R0:
   d=sum(ps[0]);r[d]=(r[d]+c*sum(__import__('math').prod(powers[i][j]for i,j in enumerate(a)) for a in ps))%mod
  q=r
  for b in v:q=mul(q,[1,-b],20)
  assert not any(q[18:])
  p=[q[j]*pow(cat[18-j],-1,mod)%mod if j<=17 else 0 for j in range(20)]
  assert p[0]
  layers={0:[1]+[0]*59}
  for mask in range(1,16):
   bit=(mask&-mask);i=bit.bit_length()-1;layers[mask]=mul(layers[mask^bit],roots[i],60)
  # Construct actual degree-39 symbol: four-variable coefficient blocks have only <20 jets.
  trueblocks={m:mul(p,layers[15^m],20) for m in range(16)}
  lifts={m:mul(trueblocks[m],layers[m],60) for m in range(16)}
  corner=[]
  for ep in range(16):
   a=[sum((-1)**((ep&m).bit_count())*lifts[m][i] for m in lifts)%mod for i in range(60)]
   if ep:assert not any(a[:20])
   cube=mul(mul(a,a,60),a,60)
   if ep:assert not any(cube)
   corner.append(cube)
  # Top Walsh coefficient of actual product, now modulo the full order-60 jet.
  p3=mul(corner[0],inv(layers[15],60),60);p3=[x*pow(16,-1,mod)%mod for x in p3]
  assert p3[0] and not any(p3[57:]) # L=59, degree P cap 56
  q3=[(x*cat[58-i]*pow(2*(59-i)-3,-1,mod))%mod if i<=56 else 0 for i,x in enumerate(p3)]
  e=[1]
  for b in v:e=mul(e,[1,-2*b,b*b],60)
  r3=mul(q3,inv(e,60),60)
  assert not any(r3[49:]) # cap L-11=48
  for h in (2,3,4):
   for T in combinations(range(4),h):
    z=[1]
    for i in T:z=mul(z,[0]+roots[i][1:],60)
    for l in range(2 if h==2 else 1):
     # Direct shell, using actual P.
     assert sum(p3[j]*z[59-l-j] for j in range(60-l))%mod==0
     # Same sample row as the compressed R matrix, independently reconstructed.
     mom=[(z[m-l]*(2*m-3)*pow(cat[m-1],-1,mod))%mod if m>=max(2,l) else 0 for m in range(60)]
     w=mul(e,mom,60); assert sum(r3[j]*w[59-j] for j in range(49))%mod==0
 print('PASS: true 39-degree witness cubed and checked at all 16 sign branches,',samples,'independent label samples, all',17*samples,'third-gap rows; prime',mod)
if __name__=='__main__':run()

~~~~~~


<a id="item-c362202dd5cc"></a>

### astra_max_plane/verify_three_axis_budgets.py

~~~~~~py
"""Small independent coefficient and parameter checks for the capped cube classification."""
from collections import Counter
from itertools import product,combinations
from fractions import Fraction as Q
from pathlib import Path
import json
import sympy as sp
from capped_seven_certificate import check
X=sp.symbols('x:3');x,y,z=X;s=sum(X);E2=x*y+x*z+y*z;E3=x*y*z
sets={T:1-sum(X[i] for i in T) for l in (1,2,3) for T in combinations(range(3),l)}
C=(s-1)**2-(s-1)*E2+2*E3
F7=sp.prod(sets[i,]**2 for i in range(3))*sp.prod(sets[T]for T in sets if len(T)==2)*(1-s)*C
cert=check(json.loads((Path(__file__).parent/'certificate_examples'/'toric_capped_three_k7.json').read_text())['terms_bernstein_orbits'])
assert sp.Poly(F7,*X).as_dict()==cert
H=sp.prod(v for T,v in sets.items() if len(T)<=2);u=(s-1)/2;Z=tuple(t-u for t in X)+(u,);a,b,c,d=Z;J=H*(d*(a*b+a*c+b*c)-a*b*c)

def facts(P,expected_degree, Daxis, native_orders):
 P=sp.Poly(P,*X);assert P.total_degree()==expected_degree and [P.degree(i) for i in range(3)]==Daxis
 for v in product(range(2),repeat=3):
  G=P.as_expr().subs(dict(zip(X,[X[i]+a for i,a in enumerate(v)])),simultaneous=True);order=min(sum(a)for a in sp.Poly(G,*X).as_dict());assert order==native_orders[sum(v)],(v,order)
facts(J,9,[6]*3,[0,5,5,5]);facts(C,3,[2]*3,[0,2,1,1]);print('native J degree, each-axis degrees, seven multiplicities; F7 comparison including all 368 ordinary coefficients: PASS')

def ceil(x):return -((-x.numerator)//x.denominator)
base={2:(1,0,1),3:(1,1,0),4:(2,0,2),5:(2,1,1),6:(2,1,2)}
for k,(a,b,c) in base.items(): assert a+2*b+c==k and min(2*a+2*b,3*a)>=k and 3*a+3*b+c==ceil(Q(11*k,6))
for k in range(2,201):
 for d in range(k,2*k+3):
  j=min(k//5,d-k);l=k-5*j
  if l==1:constructed=9*(j-1)+11;ax=6*(j-1)+6
  else:constructed=9*j+ceil(Q(11*l,6));ax=6*j+l
  target=ceil(max(Q(9*k,5),2*k-Q(d,6)));assert constructed==target and ax<=d
 # Direct bounded integer optimization for the all-tight linear normal case.
 m=3*k-max(min(3*(k//2-c),(2*k-3*c)//2)+2*c for c in range(k//2+1));assert m==ceil(Q(11*k,6))+(k%6==1)
 if k%6==1:
  h=k//6;norms=Counter({(1,0,0):2*h,(0,1,0):2*h,(0,0,1):2*h,(1,1,0):h,(1,0,1):h+1,(0,1,1):h+1,(1,1,1):2*h-1,(1,1,-1):1});assert sum(norms.values())==ceil(Q(11*k,6))
  assert [sum(c for v,c in norms.items() if v[i]!=0)for i in range(3)]==[k,k,k+1]
  for z in product(range(2),repeat=3):
   if any(z):assert sum(c for v,c in norms.items() if sum(a*b for a,b in zip(v,z))==1)==k+(z==(1,1,0))
print('periodic products, all integer budget cells up to k=200, exact all-tight linear integer allocation and one-extra-axis covers: PASS')

~~~~~~


<a id="item-fd7aae7192ee"></a>

### astra_max_plane/verify_top_three_traces.cpp

~~~~~~cpp
// Exhaust every attainable nonempty trace on the top three layers, including nonmaximal traces.
// Use exact affine flats via rank; prime 251 exceeds all 0/1 minor determinants of orders <=8
// (Hadamard on augmented +/- matrix bound (r+1)^((r+1)/2)/2^r < 251). For n<=7.
// Trace bitsets use native upper points only; project every forbidden point as well.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <unordered_set>
#include <vector>
using namespace std; using U=uint64_t;constexpr int p=251; using Vec=array<int,8>;int inv[p];
int rmod(int a){a%=p;return a<0?a+p:a;}
void run(int n){
 int d=n-2,N=1<<n,full=N-1;
 vector<Vec> v(N);vector<int> V,idx(N,-1);
 for(int x=0;x<N;x++){v[x][0]=1;for(int j=0;j<n;j++)v[x][j+1]=x>>j&1;
 if(__builtin_popcount(unsigned(x))>=d){idx[x]=V.size();V.push_back(x);}}
 auto make=[&](const vector<int>&c,int b){U H=0;for(int x=0;x<N;x++){int s=0;for(int j=0;j<n;j++)if((full^x)>>j&1)s+=c[j];if(s==b){assert(idx[x]>=0);H|=U(1)<<idx[x];}}assert(H);return H;};
 vector<U> catalogue;unordered_set<U> tight;
 for(int z=0;z<n;z++){vector<int> c(n,1);c[z]=-1;tight.insert(make(c,0));c[z]=0;tight.insert(make(c,1));
 for(int j=z+1;j<n;j++){c[j]=0;tight.insert(make(c,0));c[j]=1;}}
 tight.insert(make(vector<int>(n,1),2));
 for(U H:tight)catalogue.push_back(H);
 for(int I=0;I<N;I++){vector<int> c(n,1);for(int j=0;j<n;j++)if(I>>j&1)c[j]=2;catalogue.push_back(make(c,2));}
 vector<int> y;for(int x:V){int t=__builtin_popcount(unsigned(full^x)); y.push_back(t==0?(n-2)*(n-1):t==1?n-2:2);}
 unordered_set<U> layer{0},next,found; long long count=0;
 for(int r=0;r<=n;r++){
  for(U H:layer){
   if(r){count++;int w=0;for(U f=H;f;f&=f-1)w+=y[__builtin_ctzll(f)];
    assert(w<=n*(n-1));if(w==n*(n-1)){assert(tight.count(H));found.insert(H);}
    bool ok=false;for(U a:catalogue)if(!(H&~a)){ok=true;break;}assert(ok);}
   if(r==n)continue;
   Vec zero{},vv;array<Vec,8> P{};int rank=0;
   auto red=[&](Vec a){for(int j=0;j<=n;j++)if(a[j]&&P[j][j]){int t=a[j];for(int i=j;i<=n;i++)a[i]=rmod(a[i]-t*P[j][i]);}return a;};
   auto norm=[&](Vec &a){int j=0;while(j<=n&&!a[j])j++;if(j<=n){int t=inv[a[j]];for(int i=j;i<=n;i++)a[i]=rmod(t*a[i]);}return j;};
   for(U x=H;x&&rank<r;x&=x-1){vv=red(v[V[__builtin_ctzll(x)]]);int j=norm(vv);if(j<=n)P[j]=vv,rank++;}assert(rank==r);
   map<Vec,pair<U,bool>> cl;
   for(int x=0;x<N;x++){if(idx[x]>=0&&(H>>idx[x]&1))continue;vv=red(v[x]);assert(norm(vv)<=n);auto& [bits,forbid]=cl[vv];if(idx[x]>=0)bits|=U(1)<<idx[x];else forbid=true;}
   for(auto &[key,res]:cl)if(!res.second&&res.first)next.insert(H|res.first);
  }layer.swap(next);next.clear();
 }
 assert(found==tight);cout<<"native top-three n="<<n<<" all allowable nonempty traces="<<count<<" all dominated; tight="<<tight.size()<<" (all found) PASS\n"<<flush;
}
int main(int ac,char**av){int nmax=ac>1?atoi(av[1]):7;assert(nmax<=7);for(int i=1;i<p;i++){for(int j=1;j<p;j++)if(i*j%p==1){inv[i]=j;break;}assert(inv[i]);}for(int n=4;n<=nmax;n++)run(n);}

~~~~~~


<a id="item-dee6aa67a9ae"></a>

### astra_max_plane/verify_totally_real_critical.py

~~~~~~py
"""Rational, globally smooth, totally real first-unsafe (6,7) example;
verify red roots without assuming real coefficients imply real support.
Native x,y Hasse ranks over good reduction F1009 (not used to infer
the positive characteristic-zero code; that follows from the real local model)."""
import sys, sympy as s, numpy as np, math
delayed=len(sys.argv)>1 and sys.argv[1]=="delayed"
from verify_guardo_first_jumps import P,basis,rowrank,dtype_poly,mult
from verify_guardo_multipuncture import evalblock
x,y,z=s.symbols('x y z')
a,b,t=6,7,2;nh=4 if delayed else 5;E=s.prod(y-c for c in range(1,nh+1));H=(x-1)*(x-2)
K=x+2 if delayed else 1; L0=x+1 if delayed else 1; cols0=(1,2,-1) if delayed else (1,2)
slopes=[(1,4),(1,7),(1,11),(2,16),(2,21),(2,28)]
A=s.prod(x-o-l*y for o,l in slopes);den=10**20
F=s.expand(den*y*K*E+A);G0=s.expand(E*H*L0);Fh=s.Poly(F,x,y).homogenize(z).as_expr()
G=None
for L in [1+x+2*y,2+3*x-5*y,5-x+3*y]:
 v=s.expand(G0+F*L);Gh=s.Poly(v,x,y).homogenize(z).as_expr()
 def smooth(B,Bh):
  C=s.groebner([B,s.diff(B,x),s.diff(B,y)],x,y,modulus=P)
  if list(C.polys)!=[s.Poly(1,x,y,modulus=P)]:return False
  inf=Bh.subs({z:0,y:1});inf=s.Poly(inf,x,modulus=P)
  hdeg=s.Poly(B,x,y).total_degree()
  return inf.gcd(inf.diff()).degree()==0 and (inf.degree()==hdeg or (inf.degree()==hdeg-1))
 assert smooth(F,Fh)
 if smooth(v,Gh):G=v;print('globally nonsingular F and G by unit gradient ideal and squarefree infinity, good prime',P,'L',str(L),flush=True);break
assert G is not None
hor=[(o+l*c,c) for c in range(1,nh+1) for o,l in slopes];assert len(set(hor))==6*nh and all(u not in cols0 for u,c in hor)
print(len(hor),'horizontal rational points, distinct, no vertical grid nodes',flush=True)
vertical=[]
for X in cols0:
 f=s.Poly(F.subs(x,X),y); assert f.degree()==6
 for c in range(nh+1):
  u,v=f.eval(c-s.Rational(1,4)),f.eval(c+s.Rational(1,4))
  assert u*v<0
 rr=(f.exquo(s.Poly(y,y)) if X in (1,2) else f).set_modulus(P).monic();assert rr.gcd(rr.diff()).degree()==0
 assert all(rr.eval(j)%P for j in range(1,nh+1)) and (X not in (1,2) or rr.eval(0)%P)
 vertical.append(np.array([int(rr.nth(k))%P for k in range(rr.degree()+1)],dtype=np.int64))
print(6*len(cols0),'real vertical roots:',nh+1,'certified disjoint opposite-sign intervals per column; if this is 5, degree 6 forces the remaining root real/simple as well; 42 total distinct',flush=True)
for m,first in ([(1,10),(2,16),(3,21)] if delayed else [(1,10),(2,15),(3,20),(4,26),(5,32)]):
 for D in [first-1,first]:
  mons=basis(2,D);ders=basis(2,m-1);ev={}
  for u,v in mons:
   vv=[pow(xx,u,P)*pow(yy,v,P)%P for xx,yy in hor]
   for X,red in zip(cols0,vertical):
    w=dtype_poly([0]*v+[pow(X,u,P)],red);vv+=list(w)
   ev[u,v]=np.array(vv,dtype=np.int32)
  nt=len(ev[0,0]);R=np.zeros((nt*len(ders),len(mons)),np.int32)
  for i,(u,v) in enumerate(ders):
   for j,(h,k) in enumerate(mons):
    if h>=u and k>=v:R[nt*i:nt*(i+1),j]=math.comb(h,u)*math.comb(k,v)%P*ev[h-u,k-v]%P
  W=np.vstack([R]+[evalblock(2,D,m,(xx,0)) for xx in (1,2)])
  dim=rowrank(W)-rowrank(R);assert (dim>0)==(D==first),(m,D,dim)
  print('native Hasse m,D,nonzero dimension',m,D,dim,flush=True)
print('PASS 42 real geometric points; all independent original-coordinate good-reduction rank tests.',flush=True)

~~~~~~


<a id="item-632558d74ab5"></a>

### astra_max_plane/verify_totally_real_mid.py

~~~~~~py
"""All 35 points of an explicit Q quintic-septic are provably distinct and real.
A sign change in each of 30 fixed intervals on the univariate resultant divided
by the five known white x roots, plus exact fiber gcd at those five, certifies
all 35. No real-root claim is taken from a floating point root finder.
"""
import sympy as S, math,random
x,y,t=S.symbols('x y t');Q=S.Rational
T=list(range(1,6));K=y-x*x;P=y-2*x+1;V=(y-5*x+6)*(y-9*x+20)
H=math.prod(y-Q(i,257) for i in range(5));s=math.prod(t-i for i in T)
rng=random.Random(874905);p=1009
for at in range(16):
 A=-1000+sum(rng.randrange(-3,4)*x**i*y**j for i in range(4) for j in range(4-i));delta=Q(1,10**6)
 C=S.Poly(P*V*V+delta*K*A,x,y).clear_denoms(convert=True)[1];cx=C.as_expr()
 cmod=S.Poly(cx,x,y,modulus=p); c=cmod.as_expr()
 top=S.Poly(sum(int(z)*x**i for (i,j),z in cmod.terms() if i+j==5),x,modulus=p)
 if top.degree()!=5 or S.gcd(top,top.diff()).degree():continue
 if list(S.groebner([c,S.diff(c,x),S.diff(c,y)],x,y,modulus=p,order='grevlex'))!=[1]:continue
 if not all(S.diff(cx,y).subs({x:i,y:i*i})!=0 for i in T):continue
 break
else:raise RuntimeError('no smooth projective quintic')
print('C integer primitive from P V^2+(y-x^2)*A / 10^6, A=',A,'p-smooth',p,flush=True)
# Simple real middle-target branches at eta=0 after dividing out the fixed T.
candidates=[]
for c0 in [Q(i,257) for i in range(5)]:
 f=S.Poly(cx.subs(y,c0),x); iv=f.intervals(eps=Q(1,10**12));assert len(iv)==5 and all(v==1 for _,v in iv),iv
 candidates += [sum(z)/2 for z,_ in iv]
candidates+=T;candidates.sort();assert len(set(candidates))==30
boundary=[S.floor(candidates[0])-1]+[(a+b)/2 for a,b in zip(candidates,candidates[1:])]+[S.ceiling(candidates[-1])+1]
# F at T has dF=F_y dK. For a fixed G1 that lifts s(t)v(t),
# the constant residue condition is sum_i v(i)/(F_y(i)*s'(i))=0.
tv=[1,1,1,1,-4];sp1=S.diff(s,t);cys=[S.diff(cx,y).subs({x:i,y:i*i}) for i in T]
vv=[d*sp1.subs(t,i)*v for d,i,v in zip(cys,T,tv)]
v0=S.interpolate(list(zip(T,vv)),t);assert sum(vv[i]/(cys[i]*sp1.subs(t,T[i])) for i in range(5))==0
sv=S.Poly(s*v0,t);G1=sum(k*x**(j%2)*y**(j//2) for (j,),k in sv.terms());assert S.expand(G1.subs({x:t,y:t*t})-sv.as_expr())==0
Pwhite=S.Poly(math.prod(x-i for i in T),x)
for e in (8,12,16,20,24,30,40):
 eta=Q(1,10**e);G=S.Poly(K*H+eta*G1,x,y).clear_denoms(convert=True)[1].primitive()[1];gx=G.as_expr()
 rr=S.Poly(S.resultant(cx,gx,y),x);rr=rr.primitive()[1];qr,rem=rr.div(Pwhite)
 assert rem.is_zero
 signs=[S.sign(qr.eval(v)) for v in boundary];cross=sum(a*b<0 for a,b in zip(map(int,signs),map(int,signs[1:])))
 print('epsilon=10^-',e,'resultant degree',rr.degree(),'residual 30 sign changes',cross,flush=True)
 if cross!=30:continue
 assert qr.degree()==30 and all(qr.eval(i)!=0 for i in T)
 for i in T:
  gap=S.gcd(S.Poly(cx.subs(x,i),y),S.Poly(gx.subs(x,i),y)).monic();assert gap==S.Poly(y-i*i,y,domain='QQ')
 print('signs',''.join('+' if z==1 else '-' for z in signs),'max integer resultant coefficient digits',max(len(str(abs(int(z)))) for z in rr.all_coeffs()),flush=True)
 print('all 35 affine points real and transverse by degree, 5 real white and 30 real red; direct residue over Q exactly zero',flush=True)
 print('quantities:',C.total_degree(),G.total_degree(),'v=',v0,flush=True);break
else:raise RuntimeError('needs smaller perturbation')

~~~~~~


<a id="item-6fd52a00fe9a"></a>

### astra_max_plane/verify_trace_fibre.py

~~~~~~py
from trace_fibre import fingerprint
from itertools import product,permutations,combinations_with_replacement
from fractions import Fraction as F
import random
def truth(c):return {s for s in range(1,1<<len(c)) if sum(x for i,x in enumerate(c) if s>>i&1)==1}
for n in range(1,6):
 perms=tuple(permutations(range(n)));maps=tuple(tuple(sum(1<<p[i] for i in range(n) if s>>i&1) for s in range(1<<n)) for p in perms);f2t={};t2f={};ct=0
 for c in combinations_with_replacement([-2,-1,0,F(1,3),F(1,2),F(2,3),1,2],n):
    T=truth(c);C=min(tuple(sorted(m[s] for s in T)) for m in maps);K=fingerprint(c)
    assert f2t.setdefault(K,C)==C and t2f.setdefault(C,K)==K
    if c[0]!=c[-1]: assert fingerprint(c[::-1])==K
    ct+=1
 print('n',n,'normals',ct,'different true S_n traces',len(t2f))
print('PASS all finite fingerprints agree exactly with complete Boolean masks quotiented by n! permutations')

~~~~~~


<a id="item-4424307fc649"></a>

### astra_max_plane/verify_two_line_codes.py

~~~~~~py
"""Independently builds original Cartesian Hasse rows on two geometric lines.
Compare the full Hilbert function of every pair of row counts, full min-distance
formula, analytic generalized weights, and samples of heterogeneous demand."""
from itertools import combinations
from math import comb
import random,numpy as np
from verify_guardo_first_jumps import P,rowrank
from verify_guardo_multipuncture import evalblock
def ih(D,A,B):
 out=0
 for i in range(D+1):
  k=D-i;u=sum(max(0,h-i) for h in A)
  v=next((j for j in range(k+1) if j+sum(max(0,h-j) for h in B)<=k),None)
  if v is not None:out+=max(0,k-u-v+1)
 return out
def closed(b,m,d):
 if d<m:return 2*b
 if d<2*m-m//b:return b
 if d<=2*m:return b-1
 return max(1,2*m+b-1-d)
def rank(cr):return rowrank(np.concatenate(cr)) if cr else 0
checks=0; rng=random.Random(818)
for b,M in ((2,5),(3,4),(4,3),(5,3)):
 x1=[(2*j+1,0) for j in range(b)];x2=[(j*j+2,j*j+9) for j in range(b)] # second row y=x+7; crossing (-7,0) unmarked
 for m in range(1,M+1):
  cb=0
  for D in range(2*m+b+1):
   A=[evalblock(2,D,m,x) for x in x1];B=[evalblock(2,D,m,x) for x in x2];ncol=comb(D+2,2)
   rfull=rank(A+B);rr={};delta=2*b;dims=[0]*(2*b+1);pred=dims.copy()
   for c in range(b+1):
    for d in range(b+1):
     sels=rng.sample(A,c)+rng.sample(B,d);nred=rank(sels)
     h=ih(D,[m]*c,[m]*d);assert ncol-nred==h,(b,m,D,c,d,h,ncol-nred)
     assert h==ih(D,[m]*d,[m]*c)
     checks+=1;cb+=1
     if rfull>nred:delta=min(delta,2*b-c-d)
     st=2*b-c-d;dims[st]=max(dims[st],rfull-nred)
     pred[st]=max(pred[st],h-ih(D,[m]*b,[m]*b))
   assert delta==closed(b,m,D),(b,m,D,delta)
   assert pred==dims,(b,m,D,pred,dims)
  print('crossing affine lines',b,'points per line',m,'fold: actual Hilbert / all generalized block weights PASS; raw ranks',cb,flush=True)
for z in range(60):
 b=rng.randrange(2,7);a=rng.randrange(2,7);X=[(i,1) for i in range(a)];Y=[(2*i+2,3*i+14) for i in range(b)]
 A=[rng.randrange(1,6) for x in X];B=[rng.randrange(1,6) for x in Y];D=rng.randrange(14);v=rank([evalblock(2,D,mm,x) for mm,x in zip(A+B,X+Y)])
 assert comb(D+2,2)-v==ih(D,A,B)==ih(D,B,A),(A,B,D,v);checks+=1
print('PASS',checks,'direct Hasse ranks over F_'+str(P))

~~~~~~


<a id="item-fb3c20585cea"></a>

### astra_max_plane/verify_two_line_enumerator.py

~~~~~~py
"""Brute-force every word over tiny fields, not an instance of shortening."""
from math import comb
from itertools import product
from collections import Counter
import numpy as np
def J(d,c1,c2,m):
 h=0
 for p in range(d+1):
  k=d-p;q=next((j for j in range(k+1) if j+c2*max(0,m-j)<=k),None)
  if q is not None:h+=max(0,k+1-c1*max(0,m-p)-q)
 return h
checks=0
for q,x,y,D,m in [(2,[0,1],[0,1],2,2),(3,[0,1],[0,2],2,2),(3,[0,2],[0,1,2],2,1),(3,[0,1],[0,1,2],2,2),(5,[1,3],[0,2,4],2,2),(2,[0,1],[0],3,2)]:
 n=len(x)+len(y);T=[(a,0) for a in x]+[(a,1) for a in y];mons=[(u,k-u) for k in range(D+1) for u in range(k+1)];rr=[(i,k-i) for k in range(m) for i in range(k+1)];E=[]
 for a,b in T:
  for i,j in rr:E.append([comb(u,i)*comb(v,j)*a**(u-i)*b**(v-j)%q if i<=u and j<=v else 0 for u,v in mons])
 E=np.array(E);seen=set();counter=Counter()
 for co in product(range(q),repeat=len(mons)):
  z=(E@co%q).astype('uint8');h=z.tobytes()
  if h in seen:continue
  seen.add(h);tag=z.reshape(n,-1).any(1);counter[int(tag[:len(x)].sum()),int(tag[len(x):].sum())]+=1
 b1=len(x);b2=len(y);base=J(D,b1,b2,m)
 for u in range(b1+1):
  for v in range(b2+1):
   ar=comb(b1,u)*comb(b2,v)*sum((-1)**(u+v-i-j)*comb(u,i)*comb(v,j)*q**(J(D,b1-i,b2-j,m)-base) for i in range(u+1) for j in range(v+1))
   assert ar==counter[u,v],(q,u,v,ar,counter[u,v]);checks+=1
 print(q,b1,b2,D,m,'enumerated words',len(seen),'distribution',sorted(counter.items()))
print('PASS',checks,'complete word-count bins')

~~~~~~


<a id="item-32af24cfa442"></a>

### astra_max_plane/verify_two_tight_table.py

~~~~~~py
"""Native all-vertex verifier, no generators/solvers/varying center logic/third-party modules.
The only mathematical lower lemma used is that all plane deficits belong to the vertex coin semigroup.
Can replace this by the published 1/n stability gap, see documentation.
"""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from math import lcm,comb
import json
def run(n,root):
 J=json.loads((root/('two_tight_native_n%d.json'%n)).read_text());L=lcm(*range(1,n+1));Q=[j*comb(n,j)for j in range(1,n+1)];assert J['L']==L and all(L%q==0 for q in Q);points=[tuple(i for i in range(n)if s>>i&1) for s in range(1,1<<n)]
 normals=J['normals'];assert len({tuple(c)for c in normals})==len(normals)and all(len(c)==n and all(type(a)is int for a in c)and max(c)<=1 and min(c[:2])>=0 and sum(a<0 for a in c)<=1 and sum(c)>=1 for c in normals)
 hits=[[i for i,S in enumerate(points)if sum(c[j]for j in S)==1]for c in normals]
 H=sum(F(1,j)for j in range(1,n+1));reachable=[False]*(2*L+1);reachable[0]=True
 for c in sorted({L//q for q in Q}):
  for j in range(c,len(reachable)):reachable[j]|=reachable[j-c]
 residues=set()
 for case in J['cases']:
  k,m=case['k'],case['m'];ref=(-k*H*L)%L;assert ref.denominator==1;ref=int(ref);sl=ref if reachable[ref] else ref+L
  assert reachable[sl] and F(m)-k*H==F(sl,L) and m==sum(case['mult'].values())
  assert k%L not in residues;residues.add(k%L)
  y=[0]*len(points);d=[0]*n
  for j,h in case['mult'].items():
   j=int(j);assert 0<=j<len(normals)and type(h)is int and h>0
   for i in hits[j]:y[i]+=h
   for r,a in enumerate(normals[j]):d[r]+=h*(a!=0)
  assert min(y)==k and d[0]==d[1]==k and {str(i+1):v-k for i,v in enumerate(y)if v!=k}==case['excess']
 assert residues==set(range(L))
 # Independent real, exact, all-tight period: all binary A with multiplicity L/q[|A|].
 rows=[0]*len(points);per_m=0
 for S in points:
  x=L//Q[len(S)-1];per_m+=x
  for h,T in enumerate(points):
   if len(set(S)&set(T))==1:rows[h]+=x
 assert set(rows)=={L}and per_m==L*H
 bound=max(c['k']for c in J['cases'])-L+1
 print('n=%d: all %d residues, %d real native rows, tight(1,2), L-period, same optimum: PASS, k >= %d'%(n,L,len(points),bound))
 return bound
if __name__=='__main__':
 pos=Path(__file__).parent/'certificate_examples'
 for n in range(3,7):run(n,pos)

~~~~~~


<a id="item-64e2a2f8e2e5"></a>

### astra_max_plane/verify_union_seven.cpp

~~~~~~cpp
/* Exact independent search on the 127 actual n=7 cube vertices; no prior union masks
   or input disk files. An orbit is marked by the seven adjacent label swaps. */
#include <iostream>
#include <vector>
#include <array>
#include <unordered_set>
#include <map>
#include <algorithm>
#include <cassert>
#include <cstdlib>
#include <cstdint>
using namespace std;using U=uint64_t;
struct B{U l,h;bool operator==(B b)const{return l==b.l&&h==b.h;}};
B operator|(B a,B b){return {a.l|b.l,a.h|b.h};}
bool inside(B a,B v){return !(a.l&~v.l)&&!(a.h&~v.h);}
struct H{size_t operator()(B v)const{U a=v.l*11400714819323198485ull,b=v.h*14029467366897019727ull; a^=a>>29;b^=b>>33;return a^(b*1609587929392839161ull);}};
int nbits(int s){return __builtin_popcount(s);}
B bit(int at){return at<64? B{1ull<<at,0}: B{0,1ull<<(at-64)};}
vector<B> F;B sl{};int cn[8]={0,7,21,35,35,21,7,1}; int wt[16][256];B pm[7][16][256];int rho[8];
void forms(int i,int remain){
 if(i<7){for(rho[i]=0;rho[i]<=remain;++rho[i])forms(i+1,remain-rho[i]);return;}
 rho[i]=remain;B v{};
 for(int s=1;s<128;++s){int z=0;for(int a=0;a<7;++a)if((s>>a)&1)z+=rho[a];if(z==nbits(s)-1)v=v|bit(s-1);}
 F.push_back(v);
}
int weight(B a){int w=0;for(int i=0;i<8;i++){w+=wt[i][(a.l>>(i*8))&255]+wt[i+8][(a.h>>(i*8))&255];}return w;}
B perm(B a,int h){B r{};for(int i=0;i<8;++i)r=r|pm[h][i][(a.l>>(8*i))&255]|pm[h][i+8][(a.h>>(8*i))&255];return r;}
int main(int argc,char**argv){int limit=argc>1?atoi(argv[1]):7200;
 for(int s=1;s<128;++s){int at=s-1,chunk=at/8,b=1<<(at%8),ss=nbits(s); if(ss==1||ss==7)sl=sl|bit(at);
 for(int v=0;v<256;++v)if(v&b)wt[chunk][v]+=5040/(ss*cn[ss]);
 for(int h=0;h<7;++h){int t=s;if(((s>>h)^(s>>(h+1)))&1)t^=(3<<h); if(t&128)t^=255;
 for(int v=0;v<256;++v)if(v&b)pm[h][chunk][v]=pm[h][chunk][v]|bit(t-1);}
 }
 forms(0,6);unordered_set<B,H> uf(F.begin(),F.end());assert(uf.size()==1716);for(B f:F)assert(weight(f)==5040);
 unordered_set<B,H> seen;seen.reserve(limit<=7200?1000000:2500000);seen.insert({0,0});
 vector<B> reps(1,B{0,0}),orb;map<int,int> mx,miss,counts;vector<int> cert(1717,10000000);
 for(size_t j=0;j<reps.size();++j){B r=reps[j];int fcount=0,w=weight(r);for(B f:F){if(inside(f,r)){++fcount;continue;}B v=r|f;if(weight(v)>limit||!seen.insert(v).second)continue;
 reps.push_back(v);orb.clear();orb.push_back(v);
 for(size_t k=0;k<orb.size();++k){B d=orb[k];for(int gen=0;gen<7;++gen){B e=perm(d,gen);if(seen.insert(e).second)orb.push_back(e);}}
 }++counts[w];mx[w]=max(mx[w],fcount);if(!inside(sl,r))miss[w]=max(miss[w],fcount);for(int i=1;i<=fcount;++i)cert[i]=min(cert[i],w);
 }
 cout<<"threshold "<<limit<<" unit planes "<<F.size()<<" distinct orbit reps "<<reps.size()<<" labeled unions "<<seen.size()<<"\n";
 int maxMiss=0;for(auto [w,f]:miss)maxMiss=max(maxMiss,f);cout<<"missing at least one singleton: max "<<maxMiss<<"\n";
 int m=0;for(auto [w,f]:mx){if(f>m)cout<<"first weight "<<w<<" supports q "<<m+1<<".."<<f<<"; orbit count at weight "<<counts[w]<<"\n";m=max(m,f);}
 if(limit==7200){assert(reps.size()==958&&seen.size()==774667&&maxMiss==15&&m==36);assert(counts[6984]==20&&counts[7020]==10);for(int i=16;i<=20;++i)assert(cert[i]==6984);for(int i=21;i<=36;++i)assert(cert[i]==7020);}
}

~~~~~~


<a id="item-a93620a2ee11"></a>

### astra_max_plane/verify_verlinde_rectangle.py

~~~~~~py
"""Exact arithmetic in F1009, construct original bivariate coefficients, verify each
Hasse jet at each original grid point. No rank, geometric or search oracle."""
import itertools,random
import numpy as np
from math import comb
p=1009
def arr(a):return np.array(a,dtype=np.int64)%p
def add(a,b):
 r=np.zeros(max(len(a),len(b)),dtype=np.int64);r[:len(a)]+=a;r[:len(b)]+=b;return r%p
def sub(a,b):return add(a,-b)
def mul(a,b):return np.convolve(a,b)%p
def pw(a,k):
 r=arr([1])
 for _ in range(k):r=mul(r,a)
 return r
def norm(ss):
 r=arr([1])
 for s in ss[1:]:r=mul(r,arr([1,-pow(s,-1,p)]))
 return r
def trim(r):
 n=np.flatnonzero(r%p)
 return (r[:n[-1]+1] if len(n) else arr([]))%p
def div(a,b):
 a=trim(a.copy());d=len(b)-1;q=arr([0]*max(0,len(a)-d));iv=pow(int(b[-1]),-1,p)
 for j in reversed(range(len(q))):c=int(a[j+d])*iv%p;q[j]=c;a[j:j+d+1]=(a[j:j+d+1]-c*b)%p
 return trim(q),trim(a[:d])
def add2(f,a,b,c=1):f[:len(a),:len(b)]=(f[:len(a),:len(b)]+c*np.outer(a,b))%p
def jets(f,S,T,k):
 def U(s,d):return arr([[comb(i,h)*pow(s,i-h,p)if i>=h else 0 for i in range(d)]for h in range(k)])
 M=[U(s,len(f))for s in S];C=[U(t,f.shape[1])for t in T]
 for i,s in enumerate(S):
  for j,t in enumerate(T):
   v=(M[i]@f%p)@C[j].T%p
   if i+j==0:assert v[0,0]==1
   else:assert not any(v[h,l] for h in range(k)for l in range(k-h)),(s,t,k)
 xx,yy=np.where(f%p);return max(xx+yy)
def universal(S,T,k):
 n=len(S);m=len(T);N=n-1;M=m-1;d=k*N+M+max(0,k-2-(N-M))
 X=norm(S);Y=norm(T);P=arr([0,*X]);Q=arr([0,*Y]);f=np.zeros((d+n+m+2,d+n+m+2),dtype=np.int64)
 # Revert Q(b)=u modulo u^k using successive coefficient extraction.
 b=arr([0]*k)
 for j in range(1,k):
  h=arr([0])
  for co in reversed(Q):h=add(mul(h,b)[:k],arr([co]))[:k]
  b[j]=((1 if j==1 else 0)-(int(h[j]) if len(h)>j else 0))%p
 bpow=[arr([1])]
 for _ in range(m):bpow.append(mul(bpow[-1],b)[:k])
 B=[arr([0]*m)for _ in range(k)]
 for a in range(1,m+1):
  for t in range(a):
   for j,h in enumerate(bpow[a-1-t]):B[j][t]=(B[j][t]+Q[a]*h)%p
 Yb=[mul(pw(Q,j),B[j])for j in range(k)];a=pw(X,k)
 for i in range(k):
  a,rem=div(a,P)
  if len(rem):
   aa=mul(pw(P,i),rem)
   for j in range(k-i):add2(f,aa,Yb[j])
 assert not len(a)
 dd=jets(f,S,T,k);assert dd<=d and dd>=k*N+M,(n,m,k,dd,d)
 return dd
def forced(S,T,k):
 N=len(S)-1;M=len(T)-1;h=k-1;X=norm(S);Y=norm(T);tX=X[:max(1,h)];XS=mul(X,tX)
 f=np.zeros((k*N+k*M+10,k*N+k*M+10),dtype=np.int64)
 if k==1:add2(f,X,Y)
 elif k==2:
  add2(f,pw(X,2),Y);add2(f,X,mul(Y,sub(Y,arr([1]))))
 else:
  add2(f,pw(X,k),Y);add2(f,mul(pw(X,k-1),tX),mul(Y,sub(Y,arr([1]))))
  c=(h-1)*Y[1]%p;root=pw(X,k-2);y=arr([0,1])
  for i,ui in enumerate(X):
   if i<h-1:
    r=h-1-i;yr=pw(Y,r);ci=XS[i];bi=ci*sub(yr,arr([1]))%p
    if i:bi=add(bi,(c*ui-ci*r*Y[1])*mul(y,yr)%p)
   else:bi=c*ui*y%p
   add2(f,arr([0]*i+list(root)),mul(pw(Y,2),bi))
 dd=jets(f,S,T,k);assert dd==k*N+M,(len(S),len(T),k,dd)
 return dd
def main():
 rng=random.Random(1789);count=[0,0]
 for n in range(2,10):
  for m in range(2,n+1):
   S=[0]+rng.sample(range(1,270),n-1);T=[0]+rng.sample(range(1,260),m-1)
   for k in range(1, min(n+2,8)+1):
    d=universal(S,T,k);count[0]+=1
    if k<=n and m<=n-k+2 and (k-1)*(m-1)<=2*(n-1):
     e=forced(S,T,k);count[1]+=1
    if (n,m,k)==(8,6,4):print('C2 counterexample size 8x6, 4-cover of degree',d,'exists without forced factors; forced axis needs 20 > 19.',flush=True)
 print('native Hasse checks for universal and prescribed factors:',count,'PASS')
if __name__=='__main__':main()

~~~~~~


<a id="item-c76ee8f652b4"></a>

### astra_max_plane/verify_white_jet_dual.py

~~~~~~py
"""Original F1009 Hasse coordinate ranks versus a whitened, white-only dual.
Nonparallel split complete intersections, arbitrary holes, and all degrees in
a band. Local inverse reversion is done from the literal defining factors.
"""
import math,random,itertools,numpy as np
from verify_guardo_first_jumps import rowrank,basis,P as p
from verify_guardo_multipuncture import evalblock
rng=random.Random(451938)
def inv(A):
 n=len(A);a=np.concatenate([np.array(A,dtype='int64')%p,np.eye(n,dtype='int64')],axis=1)
 for i in range(n):
  v=np.flatnonzero(a[i:,i])
  if not len(v):return None
  j=i+int(v[0]);a[[i,j]]=a[[j,i]];a[i]=a[i]*pow(int(a[i,i]),-1,p)%p
  t=a[:,i].copy();t[i]=0;a=(a-t[:,None]*a[i])%p
 return a[:,n:]
def sample(axes):
 n=len(axes)
 while True:
  fs=[[np.array([rng.randrange(p) for _ in range(n+1)],dtype='int64') for j in range(a)] for a in axes];pts=[]
  for S in itertools.product(*fs):
   h=np.array(S);A=inv(h[:,:n]);
   if A is None:break
   P=tuple(int(x) for x in (-A@h[:,n]%p));pts.append(P)
  else:
   if len(pts)==len(set(pts)):return fs,pts
class Ring:
 def __init__(self,n,m):
  self.n=n;self.m=m;self.sh=basis(n,m-1);self.ix={v:i for i,v in enumerate(self.sh)};self.N=len(self.sh);self.one=self.const(1);self.units=[self.mono(tuple(int(i==j) for i in range(n))) for j in range(n)] if m>1 else None
  self.muldata=[([self.ix[t] for t in itertools.product(*(range(j+1) for j in s))],[self.ix[tuple(si-ti for si,ti in zip(s,t))] for t in itertools.product(*(range(j+1) for j in s))]) for s in self.sh]
 def const(self,a):
  v=np.zeros(len(self.sh),dtype='int64');v[0]=a;return v
 def mono(self,e):
  v=self.const(0);v[self.ix[e]]=1;return v
 def mul(self,a,b):return np.array([a[i]@b[j]%p for i,j in self.muldata],dtype='int64')
 def lin(self,x,l):
  return (sum(z*q for z,q in zip(x,l[:-1]))+self.const(l[-1]))%p
 def prod(self,li):
  a=self.one
  for v in li:a=self.mul(a,v)
  return a
 def vals(self,fs,x):
  return [self.prod([self.lin(x,l) for l in lines]) for lines in fs]
 def inverse(self,fs,P):
  n=self.n;b=self.m
  x=[self.const(v) for v in P];J=np.zeros((n,n),dtype='int64')
  for i,ls in enumerate(fs):
   vs=np.array([int(l@np.array(P+(1,)))%p for l in ls]);assert np.sum(vs==0)==1
   j=int(np.flatnonzero(vs==0)[0]);vf=1
   for z in vs[vs!=0]:vf=vf*int(z)%p
   J[i]=ls[j][:n]*vf%p
  Ji=inv(J);assert Ji is not None
  for k in range(1,b):
   defect=np.array([(v-u)%p for v,u in zip(self.vals(fs,x),self.units)]);ix=[i for i,s in enumerate(self.sh) if sum(s)==k];cor=(-Ji@defect[:,ix])%p
   for j in range(n):x[j][ix]=cor[j]
  if b>1:assert all(np.array_equal(v,u) for v,u in zip(self.vals(fs,x),self.units))
  return x
 def cachemon(self,xx,maxd):
  tab={tuple([0]*len(xx)):self.one}
  for e in basis(self.n,maxd)[1:]:
   i=next(i for i in range(len(e)) if e[i]);q=list(e);q[i]-=1;tab[e]=self.mul(tab[tuple(q)],xx[i])
  return tab
 def rows(self,axes,D,tables):
  n=self.n;k=self.m;sig=sum(axes)-n;M=self.N;rows=[]
  for b in self.sh:
   if sum(b)!=k-1:continue
   lim=sig-1+sum(i*j for i,j in zip(b,axes))-D
   if lim<0:continue
   ks=np.array([self.ix.get(tuple(bi-gi for bi,gi in zip(b,g)),M) for g in self.sh]);qs=basis(n,lim)
   for q in qs:rows.append(np.concatenate([np.r_[tab[q],0][ks] for tab in tables]))
  return np.array(rows,dtype='int32').reshape(-1,M*len(tables))
def run(axes,mmax):
 n=len(axes);fs,pts=sample(axes);perm=rng.sample(list(range(len(pts))),len(pts));counts=[1,min(3,len(pts)-1),min(5,len(pts)-1),len(pts)];tests=0
 for m in range(1,mmax+1):
  r=Ring(n,m);sig=sum(axes)-n;maxd=sig-1+max(axes)*(m-1)
  tabs=[r.cachemon(r.inverse(fs,P),maxd) for P in pts]
  for D in range(0,maxd+3):
   E=[evalblock(n,D,m,P) for P in pts];ra=rowrank(np.vstack(E))
   for w in sorted(set(counts)):
    T=perm[:w];red=perm[w:];expected=ra-(rowrank(np.vstack([E[j] for j in red])) if red else 0)
    # Dual function does not receive any red point, red block or defining factor.
    A=r.rows(axes,D,[tabs[i] for i in T]);got=w*r.N-rowrank(A)
    assert got==expected,(axes,m,D,w,got,expected);tests+=1
  print('axes',axes,'m',m,'white sizes',counts,'total raw dual comparisons so far',tests,flush=True)
 return tests
if __name__=='__main__':
 tests=sum(run(axes,m) for axes,m in [((2,3),4),((3,3),3),((3,4),3),((2,2,2),3),((2,2,3),3)])
 print('PASS',tests,'white-only dual vs native red/white Hasse ranks, prime',p,flush=True)

~~~~~~


<a id="item-cac5fadfcd02"></a>

### astra_max_plane/verify_white_unit_gauge.py

~~~~~~py
"""Independent literal truncated ring gauge coefficients over small fields."""
import numpy as np, random
import verify_white_jet_dual as w
from verify_white_residue_weights import recip
rng=random.Random(584273);tot=0
for p in (2,3,5,7,1009):
 w.p=p
 for n in (1,2,3):
  for m in range(1,7):
   A=w.Ring(n,m);top=np.array([i for i,h in enumerate(A.sh) if sum(h)==m-1]);N=A.N;deg=np.array([sum(h) for h in A.sh])
   for _ in range(4):
    U=np.array([rng.randrange(p) for _ in range(N)],dtype=np.int64);U[0]=rng.randrange(1,p);iv=recip(A,U);Euler=U*deg%p;factor=(A.one+A.mul(Euler,iv))%p
    us=[A.one]
    for i in range(m-1):us.append(A.mul(us[-1],iv))
    for j,alpha in enumerate(A.sh):
     # Pull back literal coefficient of s^alpha against the Jacobian-adjusted functional.
     z=A.mul(A.mono(alpha),A.mul(us[m-1-sum(alpha)],factor))
     assert np.array_equal(z[top],(top==j).astype(np.int64)),(p,n,m,alpha)
     tot+=len(top)
 print('p',p,'cumulative top-row basis coefficients',tot,flush=True)
print('PASS',tot,'literal coefficients, including m>p.',flush=True)

~~~~~~


<a id="item-cfa759f6c971"></a>

### astra_max_plane/young_uniform_test.py

~~~~~~py
"""Exact modular/Hermite test data for the signed unit orbit lattice of Young subgroups on cuts."""
import sys,itertools
from math import lcm,comb,gcd,prod,factorial
from collections import Counter
from fractions import Fraction as F
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form
def parts(k,maxv=999):
 if not k:yield ();return
 for i in range(min(k,maxv),0,-1):
  for r in parts(k-i,i):yield(i,)+r
def go(sizes):
 N=sum(sizes);nr=len(sizes);nz=N-2;types=[]
 for l in sizes:
  P=[[(0,)*l]]+[[tuple(a)+(0,)*(l-len(a))for a in parts(q)if len(a)<=l]for q in range(1,nz+1)]; types.append(P)
 pts=[s for s in itertools.product(*(range(a+1)for a in sizes))if sum(s) and s<=tuple(a-i for a,i in zip(sizes,s))];g=lambda s:gcd(*s);d=sum(F(1,i)for i in range(1,N)).denominator;D=lcm(d,*(g(s)*g(tuple(n-t for n,t in zip(sizes,s)))for s in pts))
 cols=[]
 def step(i,rem,V):
  if i<nr:
   for h in range(rem+1):
    for s in types[i][h]:step(i+1,rem-h,V+[s])
  elif rem==0:
   a=[tuple(1-b for b in l)for l in V];M=prod(factorial(n)//prod(factorial(t)for t in Counter(y).values())for n,y in zip(sizes,a));subs=[]
   for aa,n in zip(a,sizes):
    sub=[]
    for t in range(n+1):sub.append(Counter(sum(aa[j]for j in S)for S in itertools.combinations(range(n),t)))
    subs.append(sub)
   z=[]
   for p in pts:
    zz=Counter({0:1})
    for j,t in enumerate(p):
     n=Counter()
     for k,v in zz.items():
      for b,w in subs[j][t].items():n[b+k]+=w*v
     zz=n
    z.append(M*zz[1]//prod(comb(a,t)for a,t in zip(sizes,p)))
   cols.append(z)
 step(0,nz,[]);A=Matrix(cols).T;H=hermite_normal_form(A);Y=H.inv()*Matrix([1]*len(pts));true=lcm(*(int(x.q)for x in Y))
 print('young',sizes,'rows',len(pts),'types',len(cols),'D',D,'true',true,flush=True)
if __name__=='__main__':
 for n in map(int,sys.argv[1:]):
  for s in parts(n):
   if len(s)<=4:go(s)

~~~~~~


<a id="item-bd97ae0e3c27"></a>

### astra_clifton4/real_types.cpp

~~~~~~cpp
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <set>
#include <string>
#include <vector>
using namespace std;using U=uint64_t;
int main(int argc,char**argv){
 int n=argc>1?stoi(argv[1]):6;
 if(n<1||n>6)return 2;
 const int end=1<<n; int boundA[]={0,1,1,1,2,3,6},boundD[]={0,1,1,2,3,6,14};
 // D is a nonzero binary n by n determinant, |D| <= (n+1)^((n+1)/2)/2^n.
 // Each numerator is a binary determinant with one constant column, bounded by
 // the same formula in dimension n-1 (subtract row 1, then adjust column signs).
 const int M=boundA[n],D=boundD[n]; set<U> traces;int orbs=0;array<int,6>a{};int inv[17]={};
 for(int i=1;i<17;i++)for(int j=1;j<17;j++)if(i*j%17==1)inv[i]=j;
 for(int d=1;d<=D;d++){
  auto rec=[&](auto&&self,int i,int lo)->void{
   if(i<n){for(int j=lo;j<=M;j++){a[i]=j;self(self,i+1,j);}return;}
   int g=d;for(int j=0;j<n;j++)g=gcd(g,a[j]);if(g!=1)return;
   int mat[6][6]={},rank=0,sum[64]={};U sec=0;
   for(int h=1;h<end;h++){sum[h]=sum[h&(h-1)]+a[__builtin_ctz(h)];if(sum[h]==d)sec|=1ull<<(h-1);}
   if(__builtin_popcountll(sec)<n)return;
   U w=sec;
   while(w&&rank<n){int v[6]={}, h=__builtin_ctzll(w)+1;w&=w-1;
    for(int j=0;j<n;j++)v[j]=(h>>j)&1;
    for(int j=0;j<n;j++)if(v[j]){
     if(!mat[j][j]){int u=inv[v[j]];for(int k=j;k<n;k++)mat[j][k]=v[k]*u%17;rank++;break;}
     int t=v[j];for(int k=j;k<n;k++)v[k]=(v[k]+17*17-t*mat[j][k])%17;
    }
   }
   if(rank<n)return;orbs++;
   // One maximal orbit. Record exact primitive normal beside its base trace.
   cout<<d;for(int i=0;i<n;i++)cout<<" "<<a[i];cout<<" "<<sec<<"\n";
   do{U z=0;int sums[64]={};for(int h=1;h<end;h++){sums[h]=sums[h&(h-1)]+a[__builtin_ctz(h)];if(sums[h]==d)z|=1ull<<(h-1);}traces.insert(z);}while(next_permutation(a.begin(),a.begin()+n));
  };rec(rec,0,-M);
 }
 cerr<<"n="<<n<<" maximal_orbits="<<orbs<<" traces="<<traces.size()<<endl;
 if(argc>2){ofstream f(argv[2]);for(auto w:traces)f<<w<<"\n";}
}

~~~~~~


<a id="item-7586ef7094aa"></a>

### astra_cube6/extra22/quartic22.cpp

~~~~~~cpp
// Independent, integer-only reconstruction of ALL possible upper (types 5, 41,
// 32 and 221) parts of a sharp 31-cover in dimension six. Unlike switch.py it
// reconstructs the switching class from degree TWO, not degree four. No solver,
// external data files or precomputed hypergraphs. C++17 standard library only.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <vector>
#include <unordered_set>
using namespace std;
using u32=uint32_t;using ll=long long;
using Bv=array<int,7>;using W=array<int,64>;using G=array<int,7>;using R=vector<int>;
const int I7=127;int pop(int m){return __builtin_popcount((unsigned)m);}
vector<Bv> cols;map<Bv,int> colid;vector<int> split,walsh,edge,tr;int sr[128],wid[128],er[128];
vector<W> fw;vector<G> permutations7;vector<array<int,128>> pm;vector<vector<int>> pc;
array<int,7> c5;int c32[7][7],c41[7][7];vector<int> c221[7];vector<int> sorted32;
int targetK=22;
void comp(int left,int i,Bv& b){
 if(i==6){b[i]=left;cols.push_back(b);return;}
 for(int a=0;a<=left;a++){b[i]=a;comp(left-a,i+1,b);}
}
void makemasks(int start,int n,int m,vector<int>& out){
 if(!n){out.push_back(m);return;}for(int j=start;j<7;j++)makemasks(j+1,n-1,m|(1<<j),out);
}
int mk(Bv b){return colid.at(b);}
void init(){
 Bv b{};comp(5,0,b);assert(cols.size()==462);
 for(int j=0;j<462;j++)colid[cols[j]]=j;
 for(int s:{1,2,3})makemasks(0,s,0,split);
 for(int s:{0,2,4,6})makemasks(0,s,0,walsh);
 makemasks(0,2,0,edge);makemasks(0,3,0,tr);
 for(int i=0;i<63;i++)sr[split[i]]=i;
 for(int i=0;i<64;i++)wid[walsh[i]]=i;
 for(int i=0;i<21;i++)er[edge[i]]=i;
 // Direct incidence sum in 64 unordered bipartitions (the empty split is never hit).
 for(auto b:cols){W w{};int wt=0;for(int s:split){
  int tot=0;for(int i=0;i<7;i++)if(s>>i&1)tot+=b[i];
  if(tot!=pop(s)-1)continue;wt+=pop(s)==1?10:pop(s)==2?2:1;
  for(int h=0;h<64;h++)w[h]+=(pop(s&walsh[h])%2?-1:1);
 }assert(wt==60);fw.push_back(w);}
 for(int i=0;i<7;i++){
  Bv x{};x[i]=5;c5[i]=mk(x);
  for(int j=0;j<7;j++)if(i!=j){
   x={};x[i]=3;x[j]=2;c32[i][j]=mk(x);sorted32.push_back(mk(x));
   x={};x[i]=1;x[j]=4;c41[i][j]=mk(x);
  }
  for(int h:edge)if(!(h>>i&1)){
   x={};x[i]=1;for(int j=0;j<7;j++)if(h>>j&1)x[j]=2;c221[i].push_back(mk(x));
  }
 }
 G g={0,1,2,3,4,5,6};
 do{permutations7.push_back(g);array<int,128> m{};vector<int> cm;
 for(int a=0;a<128;a++)for(int i=0;i<7;i++)if(a>>i&1)m[a]|=1<<g[i];
 for(auto c:cols){Bv nc{};for(int i=0;i<7;i++)nc[g[i]]=c[i];cm.push_back(mk(nc));}
 pm.push_back(m);pc.push_back(cm);
 }while(next_permutation(g.begin(),g.end()));
}

using code=uint64_t;
code toCode(const R&p){code a=0;for(int j:p)a=(a<<6)+j;return a;}
bool poss(const R&p){
 int d=0;Bv v{};for(int j:p){int u=split[j];int w=pop(u)==3?1:-1;d+=(w<0);for(int i=0;i<7;i++)if(u>>i&1)v[i]+=w;}
 int cap=(7*targetK+6-5*d)/30;for(int a=0;a<5;a++){int s=0;for(int i=0;i<7;i++)s+=((a-v[i])%5+5)%5;if(s<=cap)return true;}return false;
}
vector<R> extend(const vector<R>& prev,const vector<int>& add,bool last){
 unordered_set<code> seen;vector<R> next;
 for(auto &r:prev)for(int val:add){
  R w=r;w.push_back(sr[val]);sort(w.begin(),w.end());if(last&&!poss(w))continue;
  if(seen.count(toCode(w)))continue;
  R best=w,im(w.size());
  for(auto&perm:pm){
   for(size_t i=0;i<w.size();i++)im[i]=sr[perm[split[w[i]]]];
   sort(im.begin(),im.end());seen.insert(toCode(im));if(im<best)best=im;
  }
  next.push_back(best);
 }sort(next.begin(),next.end());return next;
}
vector<pair<R,int>> defects(){
 vector<pair<R,int>> ret;for(int d=0;d<=3;d++){
  int n=6-2*d;vector<R> s(1);for(int j=0;j<d;j++)s=extend(s,edge,j+1==d&&!n);
  for(int j=0;j<n;j++)s=extend(s,tr,j+1==n);
  for(auto&r:s)ret.push_back({r,0});cerr<<"d="<<d<<" permitted-profile-orbits="<<s.size()<<endl;
 }sort(ret.begin(),ret.end());return ret;
}
struct Cases{
 int id;R p;W wtar{};vector<int> Gid;Bv nd,ones,ones221,n5;vector<int> sel32;
 set<vector<int>> finalset;set<vector<int>> preseen;array<int,35> ds;array<int,21> dp;
 ll raw=0,seenSwitch=0,passed=0;ofstream& flow;ofstream& colout;
 Cases(int i,const R& prof,ofstream&f,ofstream&fcol):id(i),p(prof),flow(f),colout(fcol){
  for(int h=0;h<64;h++){int t=walsh[h];wtar[h]=h? -targetK:63*targetK;for(int i:p)wtar[h]+=(pop(t&split[i])%2?-1:1);}
  for(int g=0;g<(int)pm.size();g++){R v;for(int i:p)v.push_back(sr[pm[g][split[i]]]);sort(v.begin(),v.end());if(v==p)Gid.push_back(g);}
 }
 W fwcols(const vector<int>&cs){W a{};for(int j:cs)for(int h=0;h<64;h++)a[h]+=fw[j][h];return a;}
 void finish(vector<int>& cs){
   ++raw;W a=fwcols(cs);for(int t:walsh)if(pop(t)==6)assert(a[wid[t]]==wtar[wid[t]]);
   for(int h=0;h<35;h++){int t=127^tr[h];int val=a[wid[t]]-wtar[wid[t]];if(val<0||val%8)return;ds[h]=val/8;}
   for(int h=0;h<21;h++){int t=edge[h];int val=a[wid[t]]-wtar[wid[t]];if(val%8)return;dp[h]=val/8;}
   // Necessary local capacity test exactly matching the optional high-level preprocessing.
   int ub[21];for(int i=0;i<21;i++){ub[i]=99;for(int s=0;s<35;s++)if((tr[s]&edge[i])==edge[i])ub[i]=min(ub[i],ds[s]);}
   for(int s=0;s<35;s++){int g=0;for(int i=0;i<21;i++)if((tr[s]&edge[i])==edge[i])g+=2*ub[i];if(ds[s]%3>g)return;}
   ++passed;vector<int> best,im;for(int g:Gid){im.clear();for(int j:cs)im.push_back(pc[g][j]);sort(im.begin(),im.end());if(best.empty()||im<best)best=im;}finalset.insert(best);
 }
 void assign221(int i,int left,int start,vector<int>& cs){
  if(i==7){finish(cs);return;}
  if(!left){if(i==6)finish(cs);else assign221(i+1,ones221[i+1],0,cs);return;}
  for(int j=start;j<15;j++){cs.push_back(c221[i][j]);assign221(i,left-1,j,cs);cs.pop_back();}
 }
 void row41(int v,int to,int rem,u32 beta,const array<int,7>&order,vector<int>& cs){
  if(v==7){if(!beta)assign221(0,ones221[0],0,cs);return;}
  int i=order[v];if(to==7){
    if(rem)return;u32 done=0;for(int h=0;h<v;h++)done|=1u<<er[(1<<i)|(1<<order[h])];if(beta&done)return;
    row41(v+1,0,v==6?0:ones[order[v+1]],beta,order,cs);return;
  }
  if(i==to){row41(v,to+1,rem,beta,order,cs);return;}
  int old=-1;for(int h=0;h<v;h++)if(order[h]==to)old=h;
  int e=er[(1<<i)|(1<<to)];
  for(int n=0;n<=rem;n++){
   if(old>=0&&((int(beta>>e)^n)&1))continue;
   for(int j=0;j<n;j++)cs.push_back(c41[i][to]);
   row41(v,to+1,rem-n,beta^((n&1)<<e),order,cs);for(int j=0;j<n;j++)cs.pop_back();
  }
 }
 vector<int> key(int g,u32 beta){vector<int> k(24,0);auto &pg=permutations7[g];
   for(int i=0;i<7;i++){k[pg[i]]=n5[i];k[7+pg[i]]=ones[i];k[14+pg[i]]=ones221[i];}
   for(int e=0;e<21;e++)if((beta>>e)&1)k[21]|=1u<<er[pm[g][edge[e]]];
   k[22]=sel32.size();vector<int> es;for(int j:sel32)es.push_back(pc[g][j]);sort(es.begin(),es.end());k.insert(k.end(),es.begin(),es.end());return k;
 }
 void switchpair(const W&a,vector<int>& cs){

  // Quartic-only reconstruction. For 4-system T and R=T^c a triple, the
  // parity of edges induced by R is c(T)+l(T)+N41. Signs apply to RAS
  // using the exact original F_T(a) of 5,32 columns and tail costs.
  int triNeed[128]={};const int n41=accumulate(ones.begin(),ones.end(),0);
  for(int r:tr){
   int t=127^r,sm=0,ls=0;for(int i=0;i<7;i++){if(r>>i&1)sm+=nd[i];else ls+=ones[i];}
   int residual=wtar[wid[t]]-a[wid[t]]-2*sm;if(residual%4)return;
   triNeed[r]=(residual/4+ls+n41)&1;
  }
  // Fix all edges incident to 7 as zero by switching; remaining graph is unique.
  u32 gamma=0;for(int e=0;e<21;e++)if(!(edge[e]&64) && triNeed[edge[e]|64])gamma|=1u<<e;
  for(int r:tr){int sum=0;for(int e=0;e<21;e++)if((edge[e]&r)==edge[e] && (gamma>>e&1))sum++;if((sum&1)!=triNeed[r])return;}
  int nm=accumulate(ones.begin(),ones.end(),0);
  for(int s=0;s<64;s++){
   u32 beta=gamma;for(int j=0;j<21;j++)if(pop(s&edge[j])&1)beta^=1u<<j;
   int m=pop(beta);if(m>nm || ((m^nm)&1))continue;
   // Necessary Hall inequality for one outgoing arc assigned to each odd undirected edge.
   bool ok=true;for(int mask=0;mask<128&&ok;mask++){
    int need=0,avail=0;for(int j=0;j<21;j++)if(((beta>>j)&1)&&(edge[j]&mask)==edge[j])need++;for(int i=0;i<7;i++)if(mask>>i&1)avail+=ones[i];if(need>avail)ok=false;
   }if(!ok)continue;
   // Optional quotient by already seen high-specification space under stabilizer.
   vector<int> kmin,kt;for(int g:Gid){kt=key(g,beta);if(kmin.empty()||kt<kmin)kmin=kt;}if(!preseen.insert(kmin).second)continue;++seenSwitch;
   array<int,7> order={0,1,2,3,4,5,6};stable_sort(order.begin(),order.end(),[&](int i,int j){return ones[i]<ones[j];});
   row41(0,0,ones[order[0]],beta,order,cs);
  }
 }
 void sh(int v,const W&a,vector<int>&cs){if(v==7){switchpair(a,cs);return;}
  for(int h=0;2*h<=nd[v];h++){ones221[v]=h;ones[v]=nd[v]-2*h;sh(v+1,a,cs);}
 }
 void try32(int left,int last,vector<int>&cs){
  if(left){for(int j=last;j<42;j++){int col=sorted32[j];cs.push_back(col);sel32.push_back(col);try32(left-1,j,cs);sel32.pop_back();cs.pop_back();}return;}
  W a=fwcols(cs);for(int i=0;i<7;i++){int h=wid[127^(1<<i)];int z=a[h]-wtar[h];if(z<0||z%10)return;nd[i]=z/10;}
  sh(0,a,cs);
 }
 void visit5(int h,int left){
  if(h<7){for(int v=0;v<=left;v++){n5[h]=v;visit5(h+1,left-v);}return;}
  if(left)return;
  int nm=accumulate(n5.begin(),n5.end(),0);vector<int> cs;for(int i=0;i<7;i++)cs.insert(cs.end(),n5[i],c5[i]);
  int d=0;for(int j:p)d+=(pop(split[j])==2);int cap=7*targetK+6-5*d;
  // Congruence differences independent of #32; early purely generic restriction.
  int req=-1;int nv=0;for(int i=0;i<7;i++){int v=n5[i];for(int j:p)if((split[j]>>i)&1)v+=(pop(split[j])==3?1:-1);v=(v%5+5)%5;if(i&&v!=req)return;req=v;}
  for(int c=0;30*nm+35*c<=cap;c++){
   if((cap-30*nm-35*c)%10!=0)continue;try32(c,0,cs);
  }
 }
 void run(){
  int d=0;for(int j:p)d+=(pop(split[j])==2);for(int m=0;30*m<=7*targetK+6-5*d;m++)visit5(0,m);
  int ix=0;for(auto cs:finalset){const W a=fwcols(cs);
   flow<<id<<' '<<ix;for(int h:tr)flow<<' '<<(a[wid[h^127]]-wtar[wid[h^127]])/8;for(int h:edge)flow<<' '<<(a[wid[h]]-wtar[wid[h]])/8;flow<<'\n';
   colout<<id<<' '<<ix;for(int j:cs)colout<<' '<<j;colout<<'\n';ix++;
  }cout<<id<<" switch="<<seenSwitch<<" raw="<<raw<<" feasible-quota="<<passed<<" high-orbits="<<ix<<endl;
 }
};
int main(int ac,char**av){
 init();auto d=defects();string pre=ac>1?av[1]:"replay";ofstream f(pre+"-lower.txt");ofstream cs(pre+"-high.txt");
 int lo=ac>2?atoi(av[2]):0,hi=ac>3?atoi(av[3]):(int)d.size();
 ofstream prof(pre+"-defects.txt");for(int i=0;i<(int)d.size();i++){
 prof<<i;for(int j:d[i].first)prof<<' '<<split[j];prof<<'\n';
 if(i<lo||i>=hi)continue;Cases h(i,d[i].first,f,cs);h.run();f.flush();cs.flush();}
return 0;
}

~~~~~~


<a id="item-5459fc79970f"></a>

### astra_cube6/robust11/three_patterns/small_pair_table/lift7_support/two_cuts.py

~~~~~~py
"""A 16-plane true 6-cover in dim 6 uses >=2 actual cut sheets (with multiplicity). Direct finite verifier, primitive real native tables n=5,6. No floating/integer solver."""
from itertools import combinations,permutations,product
from pathlib import Path
import sys
from collections import Counter
G=set()
for l in Path(sys.argv[1]).read_text().splitlines():
 d,*s,_=map(int,l.split());G.add((d,tuple(sorted(s+[2*d-sum(s)]))))
assert len(G)==243
cut=(1,(0,0,0,0,0,1,1));t=[(3,(0,1,1,1,1,1,1)),(1,(-1,0,0,0,1,1,1)),(2,(0,0,0,1,1,1,1)),(1,(-1,-1,0,1,1,1,1)),(1,(-2,-1,1,1,1,1,1))]
z=lambda d,c:tuple(sum(sum(S)==d for S in combinations(c,j))for j in (1,2,3));fee=lambda l:60-sum(a*v for a,v in zip((5,1,3),l))
assert all(fee(z(d,c))>=(-20 if(d,c)==cut else 0)for d,c in G)
assert {H for H in G if H!=cut and fee(z(*H))<=14}==set(t)
assert [fee(z(*c))for c in t]==[0,0,0,0,5];S=[z(*c)for c in t]
st=[(2,10,20),(42,126,210)];kept={}
for a in product(range(16),range(16),range(16),range(16),range(3)):
 if sum(a)!=15:continue
 D=tuple(st[0][j]-st[1][j]+sum(x*l[j]for x,l in zip(a,S))for j in range(3))
 if min(D)>=0:kept[a]=D
assert len(kept)==4
for j,(d,c)in enumerate(t+[cut]):
 W={}
 for q in combinations(range(7),4):
  mask=sum(1<<i for i in q);W[q]=sum(1-2*((s&mask).bit_count()%2)for s in range(64)if sum(c[i]for i in range(6)if s>>i&1)==d)
 if j==1 or j==2:
  supp=tuple(i for i,v in enumerate(c)if v)
  assert W.pop(supp)==(-24 if j==1 else 24)and set(W.values())=={0}
 else:assert max(W.values())==[4,None,None,4,3,0][j]
for (a,b,c,d,e),D in kept.items():
 assert b>c and -24+4*a+4*d+3*e < -6-sum(D);print((a,b,c,d,e),'excess',D,'contradictory fourth Walsh bounds',-24+4*a+4*d+3*e,'<',-6-sum(D))
# If a noncut sheet can enlarge only to a cut, its intersection with this 5-cube is a proper affine section. Every 5-cube section avoids some vertex; XOR can place that vertex at the origin. Maximize thereafter in the original 5-cube chart.
sets=set()
for l in Path(sys.argv[2]).read_text().splitlines():
 d,*a,_=map(int,l.split())
 for c in set(permutations(a)):
  sets.add(tuple(s for s in range(32)if sum(c[i]for i in range(5)if s>>i&1)==d))
assert len(sets)==2629;mx=max(sum((5,1,3,3,1,5)[(s^i).bit_count()]for s in h)for h in sets for i in range(32));assert mx==40;print('PASS incl all 2629 extreme genuine 5-D traces ×32 vertex flips in a cut. ≥2 actual 6-D cut sheets. Not necessarily distinct.')

~~~~~~


<a id="item-25f5d576ffe2"></a>

### astra_cube6/small/audit_triangle7.py

~~~~~~py
"""Ledger audit for no cut triangle in an 18-plane seven-cover (no timeouts as negatives).
Not a new execution of the mathematical filters/LP. --replay-last independently
restarts the final six exact coupled-sheet cases (NO stored proof results read).
"""
from pathlib import Path
from itertools import combinations
from collections import Counter
import sys,subprocess,tempfile,os
import numpy as np
P=Path(__file__).resolve().parent;os.chdir(P)
def key(p,n=None):
 s={};z=0
 for l in open(p):
  a=l.split(None,2);k=(int(a[0]),int(a[1]));assert k not in s,(p,k);s[k]=a[2];z+=1
 if n is not None:assert len(s)==n,(p,len(s),n)
 return s
def keys(p,n):return set(key(p,n))
def lg(f,term):a=Path(f).read_text();assert term in a and 'WITNESS' not in a,(f,term);return a
def dom(stage,F,T,n,m,phrase):
 a=keys(F,n);b=keys(T,m);assert b<=a;lg(stage,phrase);return b
def groups(f):return {int(l.split()[0]) for l in open(f)}
def tree(I,pp,with_n=0):
 a=key(I);q={};assert not [p for p in Path(pp).glob('s*.log') if 'WITNESS' in p.read_text()]
 for p in Path(pp).glob('s*.log'):
  for l in p.open():
   u=l.split()
   if 'opt' not in u:continue
   k=int(u[0]),int(u[2]);assert k not in q and u[u.index('yes')+1]=='0';q[k]=u[u.index('closed')+1]=='1'
 assert set(q)==set(a);o=keys(Path(pp)/'open.in',with_n);assert o=={k for k,v in q.items() if not v};return o
G={int(v[0]):int(v[1]) for l in open('six7.graphs') if(v:=l.split())};E=list(combinations(range(7),2));T=[sum(1<<E.index(z) for z in combinations(t,2)) for t in combinations(range(7),3)];qt={g for g,m in G.items() if any(m&t==t for t in T)};closed={int(l.split()[0]) for l in open('six7-feas0.log') if ' cert 1 'in l};assert len(G)==579 and len(qt)==474 and len(closed)==272
imp=key('all-tri7-group.in',204);assert {i for i,j in imp}==qt-closed
for (g,o),l in imp.items():
 a=list(map(int,l.split()));assert o==0 and a[:2]==[1,0] and a[3]==len(a)-4 and a[2]==18-G[g].bit_count();assert set(a[4:])==set(map(int,np.load(f'six7-col1/g{g}.npy')))
f=dom('all-tri7-f.log','all-tri7-group.in','all-tri7-f.in',204,199,'TOTAL 204 -> 199');marks={}
for l in open('all-tri7-split.log'):
 g,pi,b1,b2,c=map(int,l.split());assert g not in marks and G[g]&T[pi]==T[pi] and b1==b2;marks[g]=(b1,c)
assert set(marks)=={i for i,j in f};c=Counter(i for i,j in keys('all-tri7-split.in',59813));assert c==Counter({i:b for i,(_,b) in marks.items()});assert sum(a for a,b in marks.values())==69812
dom('all-tri7-split4.log','all-tri7-split.in','all-tri7-split4.in',59813,57152,'TOTAL 59813 -> 57152')
x=dom('all-tri7-flatmixed.log','all-tri7-split4.in','all-tri7-flatmixed.in',57152,50824,'TOTAL 57152 -> 50824')
covered=set();rep=set();ext=set()
for l in open('tri7-canonical.in.orbits'):
 g,j,n,go,*mem=map(int,l.split());assert j==min(mem) and len(set(mem))==n and len(mem)==n;v={(g,i) for i in mem};av=x&v;assert not(covered&av);covered|=av
 if go:assert av==v;rep.add((g,j))
 else:assert av!=v;ext|=av
assert x==covered and rep==keys('tri7-canonical.in',29712) and len(ext)==30
dom('tri7-canon1.log','tri7-canonical.in','tri7-canon1.in',29712,23781,'TOTAL 29712 -> 23781')
dom('tri7-canon2.log','tri7-canon1.in','tri7-canon2.in',23781,13973,'TOTAL 23781 -> 13973')
tree('tri7-canon2.in','tri7-mixed50',2065)
dom('tri7-m50-forced.log','tri7-mixed50/open.in','tri7-m50-forced.in',2065,1281,'TOTAL 2065 -> 1281')
dom('tri7-m50-join.log','tri7-m50-forced.in','tri7-m50-join.in',1281,172,'TOTAL 1281 -> 172')
last=tree('tri7-m50-join.in','tri7-mixed500',6);assert last=={(17,255),(17,950),(76,106),(76,177),(87,147),(174,147)}
dom('tri7-m500-join.log','tri7-mixed500/open.in','tri7-m500-join.in',6,0,'TOTAL 6 -> 0')
print('PASS ledger all 474/579 triangle roots split 270 previously closed + 204/307 exceptional; rigorously no untouched labeled template or unclosed/positive solver key. 69,812 -> 59,813 -> 57,152 -> 50,824 -> 29,712 -> 23,781 -> 13,973 -> 2,065 -> 1,281 -> 172 -> 6 -> 0.')
if '--replay-last'in sys.argv:
 with tempfile.TemporaryDirectory() as w:
  w=Path(w);subprocess.run(['c++','-O3','-std=c++17','sheet_elimination.cpp','-o',w/'ex'],check=True);z=subprocess.run([w/'ex','six7','tri7-mixed500/open.in',w/'open.in','all-tri7-split.log','120000','200','1000'],check=True,capture_output=True,text=True);assert 'TOTAL 6 -> 0' in z.stdout and not(w/'open.in').read_text();print(z.stdout.strip())

~~~~~~


<a id="item-1d346cc41327"></a>

### astra_cube6/small/edge5_builder.py

~~~~~~py
from pathlib import Path
s=Path('edge4_orbits.cpp').read_text().replace('struct Row{int id,c,w;','struct Row{int id,c,w,s,p,t;')
s=s.replace("Row r{j0,24-n,0,m};","Row r{j0,24-n,0,0,0,0,m};")
s=s.replace('r.w+=t==1?10:t==2?2:1;','r.w+=t==1?10:t==2?2:1;if(t==1)r.s++;if(t==2)r.p++;if(t==3)r.t++;')
s=s.replace('assert(Ed==3||Ed==4);','assert(Ed>=3&&Ed<=7);')
a=s.index('void test(')
s=s[:a]+'''long long spectra=0;vector<array<int,3>>typ;vector<int>wt,los;vector<vector<int>>child;vector<int>zflag;int tri[35],miss[42];
bool nativeM(int A,int B,int C,int q){int h=B-A-C;int d6[7]={},k[7],r[35],rr[7][7]{},bmod[7]{};for(int t=35;t<42;t++)d6[miss[t]]=7+sf[t];for(int i=0;i<7;i++){if((d6[i]-h)%2)return false;k[i]=(d6[i]-h)/2;}
 for(int t=0;t<35;t++){int n=7+sf[t]+2*h,T=tri[t];for(int u=T;u;u&=u-1)n-=d6[__builtin_ctz(u)];if(n%4)return false;r[t]=n/4;for(int u=T;u;u&=u-1){int i=__builtin_ctz(u);bmod[i]+=r[t];for(int v=T&(T-1);v;v&=v-1){}for(int j=i+1;j<7;j++)if(T>>j&1)rr[i][j]+=r[t];}}
 int ba[7],ca[7],pa[7],z0[7][7]{},z1[7][7]{},order[7];for(int i=0;i<7;i++)bmod[i]=(bmod[i]-B)%3,bmod[i]=(bmod[i]+3)%3,order[i]=i;
 sort(order,order+7,[&](int i,int j){return k[i]>k[j];});auto go=[&](auto&&rec,int u,int bleft,int aleft)->bool{if(u==7){if(bleft||aleft)return false;for(int i=0;i<7;i++){int m=0,n=0;for(int j=0;j<7;j++)m+=z0[i][j],n+=z1[i][j];if(2*ca[i]<m||2*ca[i]>n)return false;}return true;}
 int i=order[u];for(int b=bmod[i];b<=min(B,bleft);b+=3){for(int a=max(0,b+k[i]-C);a<=min(aleft,b+k[i]);a++){ba[i]=b;ca[i]=b+k[i]-a;bool ok=1;for(int x=0;x<u;x++){int j=order[x];int m=b+ba[j]-2*ca[i]-2*ca[j]-rr[min(i,j)][max(i,j)];m=(m%3+3)%3;int z=max(0,ca[i]+ca[j]-C),y=min(ca[i],ca[j]);z+=((m-z)%3+3)%3;y-=((y-m)%3+3)%3;if(z>y){ok=0;break;}z0[i][j]=z0[j][i]=z;z1[i][j]=z1[j][i]=y;}if(ok&&rec(rec,u+1,bleft-b,aleft-a))return true;}}return false;};return go(go,0,2*B,A);}
''' +s[a:]
s=s.replace('void test(int loss,int bw){','void test(int loss,int bw,int flag){')
s=s.replace('int d=2*z-h;', 'if(!(flag>>z&1))continue;int d=2*z-h;')
s=s.replace('if(check)yes=1;','if(check){spectra++;if(nativeM(r1,r2,r3,q))yes=1;}')
a=s.index('void dfs(');b=s.index('int main(',a)
s=s[:a]+'''vector<int>lens;long long raw=0,profile=0;void trie(int no,int prev,int loss,int bw,int a,int b,int t,int q){int h=slots-q;for(int z=0;z<=min(h,(51-bw)/30);z++)if(2*Ed+3*(h-z)+a>=49&&10*Ed+9*(h-z)+6*z+b>=147&&20*Ed+12*(h-z)+18*z+t>=245){zflag[no]|=1<<z;profile++;}
 for(int i=max(0,prev);i<typ.size();i++){if(loss+los[i]>D||bw+60-wt[i]>51)continue;int j=child.size();child.push_back(vector<int>(typ.size(),-1));zflag.push_back(0);trie(j,i,loss+los[i],bw+60-wt[i],a+typ[i][0],b+typ[i][1],t+typ[i][2],q+1);if(zflag[j]||any_of(child[j].begin(),child[j].end(),[](int v){return v>=0;}))child[no][i]=j;else{assert(j+1==child.size());child.pop_back();zflag.pop_back();}}}
void walk(int no,int g,int last,int jlast,int loss,int bw){raw++;if(zflag[no])test(loss,bw,zflag[no]);for(auto [typ,j]:vector<pair<int,int>>{}){}for(int ty=0;ty<typ.size();ty++){int nn=child[no][ty];if(nn<0)continue;bool sub=any_of(child[nn].begin(),child[nn].end(),[](int x){return x>=0;});auto&ops=reps(g,ty);for(auto it=lower_bound(ops.begin(),ops.end(),ty==last?jlast:0);it!=ops.end();++it){int j=*it;auto&r=R[j];for(int t=0;t<42;t++)sf[t]+=r.F[t];selector.push_back(j);if(sub)walk(nn,fix(g,r.H),ty,j,loss+r.c,bw+60-r.w);else if(zflag[nn])test(loss+r.c,bw+60-r.w,zflag[nn]);selector.pop_back();for(int t=0;t<42;t++)sf[t]-=r.F[t];}}}
'''+s[b:]
a=s.index('by.resize(D+1);');b=s.index('vector<int>p={0,1,2,3,4,5,6}',a)
s=s[:a]+'''map<array<int,3>,int>ct,idx;for(auto&r:R)ct[{r.s,r.p,r.t}]++;for(auto [t,_]:ct)typ.push_back(t);sort(typ.begin(),typ.end(),[&](auto a,auto b){return ct[a]!=ct[b]?ct[a]<ct[b]:a<b;});by.resize(typ.size());for(int j=0;j<typ.size();j++){auto a=typ[j];idx[a]=j;wt.push_back(10*a[0]+2*a[1]+a[2]);los.push_back(24-a[0]-a[1]-a[2]);}for(int i=0;i<R.size();i++){auto&r=R[i];index_[r.H]=i;by[idx[{r.s,r.p,r.t}]].push_back(i);}for(int i=0;i<35;i++)tri[i]=127^F[i];for(int i=35;i<42;i++)miss[i]=__builtin_ctz(127^F[i]);child.emplace_back(typ.size(),-1);zflag.push_back(0);trie(0,0,0,0,0,0,0,0);cout<<"precomputed joint cardinal/weight/global layer census "<<profile<<" feasible patterns, trie nodes "<<child.size()<<endl;''' +s[b:]
s=s.replace('dfs(0,-1,0,0);','walk(0,0,-1,0,0,0);cout<<"pre-marginal spectra "<<spectra<<", expanded internal prefixes "<<raw<<endl;')
Path('edge5_orbits.cpp').write_text(s)

~~~~~~


<a id="item-3e32e809a90e"></a>

### astra_cube6/small/edge5_excess.cpp

~~~~~~cpp
// Reconstruct actual nonnegative pointwise excess from 4- and 6-character residues.
// Small triple layer: invert pair triangle sums mod 2 and mod 3; permit all
// multiples of 6 up to the pair degree limit. Large triple layer: enumerate
// actual pair multigraph and residual triple hypergraph by degree equations.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using V7=array<int,7>;using V21=array<int,21>;using V35=array<int,35>;int pc(U a){return __builtin_popcountll(a);}int mod(int a,int k){return(a%k+k)%k;}vector<int>V,E,T,F;int ei[128],ti[128],vi[128],ci[128];vector<U>H;vector<array<int,35>>HW;vector<array<int,7>>H6;vector<int>lo;array<int,35>r,base4;V7 s6;int slots,E0,Z,q,t1,t2,t3,c0,sid;ofstream out;V7 a{},dg{},cg{};V21 b{},co{};V35 c{};long long trials=0,explicit_=0;vector<int>inc[7];
void consume(){V35 d;int dd=0,p=0;for(int k=0;k<35;k++){int t=T[k],r0=0,cc=0;for(int i=0;i<21;i++)if((E[i]&t)==E[i])r0+=b[i]-co[i];for(int u=t;u;u&=u-1)cc+=s6[__builtin_ctz(u)];int w=cc-2*c0+4*(r0+2*c[k]);if((w-base4[k])%24)return;d[k]=(w-base4[k])/24;dd+=d[k];p+=max(0,d[k]);}if(dd!=2*Z-(slots-q)||p>Z)return;explicit_++;out<<sid<<' '<<q<<' '<<Z;for(auto j:lo)out<<' '<<j;for(auto x:a)out<<' '<<x;for(auto x:b)out<<' '<<x;for(auto x:c)out<<' '<<x;for(auto x:d)out<<' '<<x;out<<'\n';}
void calcCo(){co={};cg={};for(int k=0;k<35;k++)if(c[k]){for(int i=0;i<21;i++)if((E[i]&T[k])==E[i])co[i]+=c[k];for(int j=0;j<7;j++)if(T[k]>>j&1)cg[j]+=c[k];}}
void recB(int i,int left,V7 rem){if(!left){for(int k:rem)if(k)return;consume();return;}for(;i<21;i++){int v=E[i],a=__builtin_ctz(v),z=__builtin_ctz(v&(v-1));if(rem[a]<6||rem[z]<6)continue;rem[a]-=6;rem[z]-=6;b[i]+=6;recB(i,left-6,rem);b[i]-=6;rem[a]+=6;rem[z]+=6;}}
void fromsmall(){trials++;calcCo();for(int i=0;i<7;i++){int u=s6[i]-c0;if(u%2)return;dg[i]=a[i]+cg[i]-u/2;if(dg[i]<0||dg[i]>t2)return;}V35 R;for(int k=0;k<35;k++){int z=0;for(int j=0;j<21;j++)if((E[j]&T[k])==E[j])z+=co[j];R[k]=mod(r[k]+z-2*c[k],6);}
 V21 par;for(int j=0;j<21;j++){int p=E[j],u=__builtin_ctz(p),v=__builtin_ctz(p&(p-1));int z=-dg[u]-dg[v];for(int k=0;k<7;k++)if(!(p>>k&1))z+=R[ti[p|(1<<k)]];if(z%3)return;par[j]=mod(z/3,2);}
 auto tr=[&](int i,int j,int k){return R[ti[(1<<i)|(1<<j)|(1<<k)]];};auto xs=[&](int i,int j,int k){return mod(2*(tr(0,i,j)+tr(0,i,k)+tr(0,j,k)-tr(i,j,k)),3);};
 for(int x=0;x<3;x++){int X[7]{};X[1]=x;for(int i=2;i<7;i++){vector<int>oth;for(int j=1;j<7;j++)if(j!=1&&j!=i)oth.push_back(j);int h=oth[0],k=oth[1];X[i]=mod(x+xs(i,h,k)-xs(1,h,k),3);}bool ok=true;int left=t2;V7 rem=dg;
  for(int j=0;j<21;j++){int p=E[j],i=__builtin_ctz(p),h=__builtin_ctz(p&(p-1));int m=i==0?X[h]:mod(tr(0,i,h)-X[i]-X[h],3);b[j]=m+((m%2!=par[j])?3:0);left-=b[j];rem[i]-=b[j];rem[h]-=b[j];if(rem[i]<0||rem[h]<0){ok=false;break;}}if(ok&&left>=0&&!mod(left,6))recB(0,left,rem);}}
void smallA(int i,int rem){if(!rem){fromsmall();return;}for(;i<7;i++){a[i]++;smallA(i,rem-1);a[i]--;}}
void smallC(int k,int rem){if(!rem){smallA(0,t1);return;}for(;k<35;k++){c[k]++;smallC(k,rem-1);c[k]--;}}
void bigC(int I,int st,int len,V7 rem){if(!len){for(int x:rem)if(x)return;trials++;calcCo();consume();return;}
 if(I==7)return;if(!rem[I]){bigC(I+1,0,len,rem);return;}
 // choose all triples with the least currently unresolved vertex. The global
 // vertex order is irrelevant, but every triple is selected once nondecreasingly.
 for(int k=st;k<35;k++){int t=T[k];if(__builtin_ctz(t)!=I)continue;bool ok=1;for(int z=t;z;z&=z-1)if(!rem[__builtin_ctz(z)])ok=0;if(!ok)continue;for(int z=t;z;z&=z-1)rem[__builtin_ctz(z)]--;c[k]++;bigC(I,k,len-1,rem);c[k]--;for(int z=t;z;z&=z-1)rem[__builtin_ctz(z)]++;}}
void bigB(int j,int len){if(!len){V7 req{};for(int i=0;i<7;i++){int v=s6[i]-c0;if(v%2)return;req[i]=v/2;for(int k:inc[i])req[i]+=b[k];if(req[i]<0||req[i]>t3)return;}bigC(0,0,t3,req);return;}for(;j<21;j++){b[j]++;bigB(j,len-1);b[j]--;}}
long long dgsets=0,pairsets=0,triangs=0;V21 lowC,hiC;V7 bmod,k6;V21 rs;
void triDecomp(V21 pair){int best=-1,fre=50;vector<int>opts;for(int j=0;j<21;j++)if(pair[j]){vector<int>t;int cap=0;for(int k=0;k<35;k++)if((T[k]&E[j])==E[j]){int u=T[k]^E[j],a=__builtin_ctz(E[j]),b=__builtin_ctz(E[j]&(E[j]-1));int v=min(pair[ei[u|(1<<a)]],pair[ei[u|(1<<b)]]);if(v){t.push_back(k);cap+=v;}}if(cap<pair[j])return;if(t.size()<fre){best=j;fre=t.size();opts=t;}}
 if(best<0){triangs++;fromsmall();return;}int l=pair[best];pair[best]=0;auto dfs=[&](auto&&f,int j,int need)->void{if(j==opts.size()){if(!need)triDecomp(pair);return;}int k=opts[j],u=T[k]^E[best],a=__builtin_ctz(E[best]),b=__builtin_ctz(E[best]&(E[best]-1));int x=ei[u|(1<<a)],y=ei[u|(1<<b)],m=min({need,pair[x],pair[y]});for(int h=(j+1==opts.size()?need:0);h<=m;h++){c[k]+=h;pair[x]-=h;pair[y]-=h;f(f,j+1,need-h);pair[x]+=h;pair[y]+=h;c[k]-=h;}};dfs(dfs,0,l);}
void addC(int j,V21 cm,V7 rem){if(j==21){if(any_of(rem.begin(),rem.end(),[](int x){return x!=0;}))return;pairsets++;triDecomp(cm);return;}int u=__builtin_ctz(E[j]),v=__builtin_ctz(E[j]&(E[j]-1));for(int t=0;t<=min({rem[u],rem[v],hiC[j]-lowC[j]});t+=3){cm[j]=lowC[j]+t;rem[u]-=t;rem[v]-=t;addC(j+1,cm,rem);rem[u]+=t;rem[v]+=t;}}
void DfsMarg(int i,int rb,int ra){if(i==7){if(rb||ra)return;V7 s{};for(int j=0;j<7;j++)s[j]=2*cg[j];for(int j=0;j<21;j++)for(int k=0;k<7;k++)if(E[j]>>k&1)s[k]-=lowC[j];if(any_of(s.begin(),s.end(),[](int a){return a<0||a%3;}))return;dgsets++;addC(0,lowC,s);return;}
 for(int b=bmod[i];b<=min(t2,rb);b+=3)for(int aa=max(0,b+k6[i]-t3);aa<=min(ra,b+k6[i]);aa++){a[i]=aa;dg[i]=b;cg[i]=b+k6[i]-aa;bool ok=1;for(int j=0;j<i;j++){int t=ei[(1<<i)|(1<<j)],rr=mod(b+dg[j]-2*cg[i]-2*cg[j]-rs[t],3);int u=max(0,cg[i]+cg[j]-t3),v=min(cg[i],cg[j]);u+=mod(rr-u,3);v-=mod(v-rr,3);lowC[t]=u;hiC[t]=v;if(u>v){ok=0;break;}}if(ok)DfsMarg(i+1,rb-b,ra-aa);}}
void check5(){bmod={};rs={};for(int k=0;k<35;k++){for(int i=0;i<7;i++)if(T[k]>>i&1)bmod[i]+=r[k];for(int j=0;j<21;j++)if((T[k]&E[j])==E[j])rs[j]+=r[k];}for(int i=0;i<7;i++)bmod[i]=mod(bmod[i]-t2,3),k6[i]=(s6[i]-c0)/2;DfsMarg(0,2*t2,t1);}
int main(int ac,char**av){for(int v=1;v<128;v++){if(pc(v)<=3)vi[v]=V.size(),V.push_back(v);if(pc(v)==2)ei[v]=E.size(),E.push_back(v);if(pc(v)==3)ti[v]=T.size(),T.push_back(v);}for(int i=0;i<7;i++)for(int j=0;j<21;j++)if(E[j]>>i&1)inc[i].push_back(j);ifstream f("nonedge.bin",ios::binary);U v;while(f.read((char*)&v,8))H.push_back(v);ifstream m(av[1]);out.open(av[2]);int with=0;while(m>>q>>E0>>Z){a={};b={};c={};lo.resize(q);for(int&j:lo)m>>j;for(int j=0,x;j<70;j++)m>>x;for(int mask=1;mask<128;mask++)if(pc(mask)==6)m>>s6[__builtin_ctz(127^mask)];slots=18-atoi(av[3]);int b4=0;for(int k=0;k<35;k++){int s=7;for(int j:lo)for(U h=H[j];h;h&=h-1)s+=(pc((127^T[k])&V[__builtin_ctzll(h)])&1)?-1:1;base4[k]=s;b4+=s;}b4+=24*(2*Z-(slots-q));long long start=explicit_;for(t1=0;t1<=E0;t1++)for(t2=0;t1+t2<=E0;t2++){t3=E0-t1-t2;if(-5*t1-5*t2+3*t3!=b4||-5*t1+3*t2-t3!=accumulate(s6.begin(),s6.end(),0))continue;c0=t2-t1-t3;for(int k=0;k<35;k++){int ss=base4[k]+2*c0;for(int i=0;i<7;i++)if(T[k]>>i&1)ss-=s6[i];assert(!(ss%4));r[k]=ss/4;}
 check5();}
 cout<<sid<<" explicit excess/residual spectra "<<explicit_-start<<endl;with+=explicit_!=start;sid++;}cout<<"exact codegree-degree systems "<<dgsets<<", edge-codegree multigraphs "<<pairsets<<", actual triple decompositions "<<triangs<<endl;cout<<"TOTAL "<<sid<<" strata with exact nonnegative excess "<<with<<", labeled spectra "<<explicit_<<", checked nonnegative layer patterns "<<trials<<endl;}

~~~~~~


<a id="item-4b837971cf0b"></a>

### astra_cube6/small/edge5_orbits.cpp

~~~~~~cpp
// All placements of low-cardinality atoms modulo label S7, using canonical
// augmentation: sorted multiset in global lexicographically least orbit image;
// after any prefix is fixed, next member must be smallest in its remaining orbit.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;int pc(U x){return __builtin_popcountll(x);}struct Row{int id,c,w,s,p,t;U H;array<int,42>F;};int Ed,D,slots;vector<Row>R;vector<int>V,F,selector;array<int,42>sf{};int ix[128];vector<array<unsigned char,63>>per;vector<array<array<U,256>,8>>tab;vector<vector<int>>G;map<vector<int>,int>gids;unordered_map<U,int>index_;vector<vector<int>>by;map<pair<int,int>,vector<int>>RR;ofstream fs;long long nodes=0,kept=0;map<pair<int,int>,pair<long long,long long>>cnt;
U im(int p,U x){U r=0;for(int j=0;j<8;j++){r|=tab[p][j][x&255];x>>=8;}return r;}
int group(vector<int>g){auto z=gids.find(g);if(z!=gids.end())return z->second;int id=G.size();gids[g]=id;G.push_back(move(g));return id;}
int fix(int g,U m){if(G[g].size()==1)return g;vector<int>p;for(int k:G[g])if(im(k,m)==m)p.push_back(k);return group(move(p));}
const vector<int>& reps(int g,int c){if(G[g].size()==1)return by[c];auto a=make_pair(g,c);auto t=RR.find(a);if(t!=RR.end())return t->second;auto&y=RR[a];unordered_set<int>seen;for(int j:by[c])if(!seen.count(j)){y.push_back(j);for(int k:G[g])seen.insert(index_.at(im(k,R[j].H)));}return y;}
int flo(int a,int b){return a>=0?a/b:-((-a+b-1)/b);}int cei(int a,int b){return -flo(-a,b);}
long long spectra=0;vector<array<int,3>>typ;vector<int>wt,los;vector<vector<int>>child;vector<int>zflag;int tri[35],miss[42];
bool nativeM(int A,int B,int C,int q){int h=B-A-C;int d6[7]={},k[7],r[35],rr[7][7]{},bmod[7]{};for(int t=35;t<42;t++)d6[miss[t]]=7+sf[t];for(int i=0;i<7;i++){if((d6[i]-h)%2)return false;k[i]=(d6[i]-h)/2;}
 for(int t=0;t<35;t++){int n=7+sf[t]+2*h,T=tri[t];for(int u=T;u;u&=u-1)n-=d6[__builtin_ctz(u)];if(n%4)return false;r[t]=n/4;for(int u=T;u;u&=u-1){int i=__builtin_ctz(u);bmod[i]+=r[t];for(int v=T&(T-1);v;v&=v-1){}for(int j=i+1;j<7;j++)if(T>>j&1)rr[i][j]+=r[t];}}
 int ba[7],ca[7],pa[7],z0[7][7]{},z1[7][7]{},order[7];for(int i=0;i<7;i++)bmod[i]=(bmod[i]-B)%3,bmod[i]=(bmod[i]+3)%3,order[i]=i;
 sort(order,order+7,[&](int i,int j){return k[i]>k[j];});auto go=[&](auto&&rec,int u,int bleft,int aleft)->bool{if(u==7){if(bleft||aleft)return false;for(int i=0;i<7;i++){int m=0,n=0;for(int j=0;j<7;j++)m+=z0[i][j],n+=z1[i][j];if(2*ca[i]<m||2*ca[i]>n)return false;}return true;}
 int i=order[u];for(int b=bmod[i];b<=min(B,bleft);b+=3){for(int a=max(0,b+k[i]-C);a<=min(aleft,b+k[i]);a++){ba[i]=b;ca[i]=b+k[i]-a;bool ok=1;for(int x=0;x<u;x++){int j=order[x];int m=b+ba[j]-2*ca[i]-2*ca[j]-rr[min(i,j)][max(i,j)];m=(m%3+3)%3;int z=max(0,ca[i]+ca[j]-C),y=min(ca[i],ca[j]);z+=((m-z)%3+3)%3;y-=((y-m)%3+3)%3;if(z>y){ok=0;break;}z0[i][j]=z0[j][i]=z;z1[i][j]=z1[j][i]=y;}if(ok&&rec(rec,u+1,bleft-b,aleft-a))return true;}}return false;};return go(go,0,2*B,A);}
void test(int loss,int bw,int flag){nodes++;int q=selector.size(),e=D-loss,h=slots-q;auto&bin=cnt[{q,e}];bin.first++;array<int,42>ex{};int a6=0;for(int i=35;i<42;i++){ex[i]=7+sf[i];if(abs(ex[i])>e)return;a6+=ex[i];}
 for(int z=0;z<=min(h,(51-bw)/30);z++){int sumL=0,sumU=0,p0=0,cheap=0,b4=0;bool ok=1;array<int,35>mn,mx;for(int i=0;i<35;i++){int a=7+sf[i];mn[i]=max(-h,cei(-e-a,24));mx[i]=min(z,flo(e-a,24));if(mn[i]>mx[i]){ok=0;break;}sumL+=mn[i];sumU+=mx[i];p0+=max(0,mn[i]);cheap+=max(0,min(0,mx[i])-min(0,mn[i]));b4+=a;}
  if(!ok)continue;if(!(flag>>z&1))continue;int d=2*z-h;if(d<sumL||d>sumU||p0+max(0,d-sumL-cheap)>z)continue;b4+=24*d;bool yes=0;for(int r1=0;r1<=e;r1++)for(int r2=0;r2+r1<=e;r2++){int r3=e-r1-r2;if(-5*r1-5*r2+3*r3!=b4||-5*r1+3*r2-r3!=a6)continue;
   // Individual 6-character marginals are signed singleton, pair, triple degrees.
   bool check=1;for(int i=35;i<42;i++){int l=ex[i]-(r2-r1-r3);if(l%2||l/2 < -r2||l/2>r1+r3)check=0;}if(check){spectra++;if(nativeM(r1,r2,r3,q))yes=1;}}if(!yes)continue;
  kept++;bin.second++;fs<<q<<' '<<e<<' '<<z;for(int j:selector)fs<<' '<<R[j].id;for(int i=0;i<35;i++)fs<<' '<<mn[i]<<' '<<mx[i];for(int i=35;i<42;i++)fs<<' '<<ex[i];fs<<'\n';}}
vector<int>lens;long long raw=0,profile=0;void trie(int no,int prev,int loss,int bw,int a,int b,int t,int q){int h=slots-q;for(int z=0;z<=min(h,(51-bw)/30);z++)if(2*Ed+3*(h-z)+a>=49&&10*Ed+9*(h-z)+6*z+b>=147&&20*Ed+12*(h-z)+18*z+t>=245){zflag[no]|=1<<z;profile++;}
 for(int i=max(0,prev);i<typ.size();i++){if(loss+los[i]>D||bw+60-wt[i]>51)continue;int j=child.size();child.push_back(vector<int>(typ.size(),-1));zflag.push_back(0);trie(j,i,loss+los[i],bw+60-wt[i],a+typ[i][0],b+typ[i][1],t+typ[i][2],q+1);if(zflag[j]||any_of(child[j].begin(),child[j].end(),[](int v){return v>=0;}))child[no][i]=j;else{assert(j+1==child.size());child.pop_back();zflag.pop_back();}}}
void walk(int no,int g,int last,int jlast,int loss,int bw){raw++;if(zflag[no])test(loss,bw,zflag[no]);for(auto [typ,j]:vector<pair<int,int>>{}){}for(int ty=0;ty<typ.size();ty++){int nn=child[no][ty];if(nn<0)continue;bool sub=any_of(child[nn].begin(),child[nn].end(),[](int x){return x>=0;});auto&ops=reps(g,ty);for(auto it=lower_bound(ops.begin(),ops.end(),ty==last?jlast:0);it!=ops.end();++it){int j=*it;auto&r=R[j];for(int t=0;t<42;t++)sf[t]+=r.F[t];selector.push_back(j);if(sub)walk(nn,fix(g,r.H),ty,j,loss+r.c,bw+60-r.w);else if(zflag[nn])test(loss+r.c,bw+60-r.w,zflag[nn]);selector.pop_back();for(int t=0;t<42;t++)sf[t]-=r.F[t];}}}
int main(int ac,char**av){Ed=atoi(av[1]);assert(Ed>=3&&Ed<=7);D=8*Ed-9;slots=18-Ed;fs.open(av[2]);for(int x=1;x<128;x++){if(pc(x)<=3)ix[x]=V.size(),V.push_back(x);if(pc(x)==4)F.push_back(x);}for(int x=1;x<128;x++)if(pc(x)==6)F.push_back(x);vector<U>sg;for(int t:F){U h=0;for(int i=0;i<63;i++)if(pc(t&V[i])&1)h|=1ULL<<i;sg.push_back(h);}ifstream f("nonedge.bin",ios::binary);U m;int j0=0;while(f.read((char*)&m,8)){int n=pc(m);if(n<24&&24-n<=D){Row r{j0,24-n,0,0,0,0,m};for(U v=m;v;v&=v-1){int t=pc(V[__builtin_ctzll(v)]);r.w+=t==1?10:t==2?2:1;if(t==1)r.s++;if(t==2)r.p++;if(t==3)r.t++;}for(int i=0;i<42;i++)r.F[i]=n-2*pc(m&sg[i]);R.push_back(r);}j0++;}sort(R.begin(),R.end(),[](auto&a,auto&b){return a.c!=b.c?a.c<b.c:a.id<b.id;});map<array<int,3>,int>ct,idx;for(auto&r:R)ct[{r.s,r.p,r.t}]++;for(auto [t,_]:ct)typ.push_back(t);sort(typ.begin(),typ.end(),[&](auto a,auto b){return ct[a]!=ct[b]?ct[a]<ct[b]:a<b;});by.resize(typ.size());for(int j=0;j<typ.size();j++){auto a=typ[j];idx[a]=j;wt.push_back(10*a[0]+2*a[1]+a[2]);los.push_back(24-a[0]-a[1]-a[2]);}for(int i=0;i<R.size();i++){auto&r=R[i];index_[r.H]=i;by[idx[{r.s,r.p,r.t}]].push_back(i);}for(int i=0;i<35;i++)tri[i]=127^F[i];for(int i=35;i<42;i++)miss[i]=__builtin_ctz(127^F[i]);child.emplace_back(typ.size(),-1);zflag.push_back(0);trie(0,0,0,0,0,0,0,0);cout<<"precomputed joint cardinal/weight/global layer census "<<profile<<" feasible patterns, trie nodes "<<child.size()<<endl;vector<int>p={0,1,2,3,4,5,6};do{array<unsigned char,63>x;for(int i=0;i<63;i++){int v=0;for(int k=0;k<7;k++)if(V[i]>>k&1)v|=1<<p[k];x[i]=ix[v];}per.push_back(x);array<array<U,256>,8>m{};for(int c=0;c<8;c++)for(int a=1;a<256;a++){int u=c*8+__builtin_ctz(a);m[c][a]=m[c][a&(a-1)]|(u==63?0:1ULL<<x[u]);}tab.push_back(m);}while(next_permutation(p.begin(),p.end()));
 vector<int>ps(5040);iota(ps.begin(),ps.end(),0);group(ps);walk(0,0,-1,0,0,0);cout<<"pre-marginal spectra "<<spectra<<", expanded internal prefixes "<<raw<<endl;cout<<"edges "<<Ed<<" label-fixed prefix nodes "<<nodes<<" moment-admissible strata "<<kept<<" subgroup count "<<G.size()<<endl;for(auto[k,v]:cnt)if(v.second)cout<<k.first<<' '<<k.second<<" : "<<v.first<<" -> "<<v.second<<endl;}

~~~~~~


<a id="item-b39ca2b52380"></a>

### astra_cube6/small/enum5_k6.py

~~~~~~py
"""Five-dimensional maximal 14-plane almost-6-covers. Repetitions allowed."""
from pathlib import Path
import itertools as it, numpy as np, time,json,sys,math,os
from collections import Counter
from scipy.optimize import linprog
p=Path(os.environ.get("CUBE_OUT",Path(__file__).resolve().parent))
LPW=set()
def from_orig():
 dc=set()
 fpath=os.environ.get('CUBE5_TABLE') or (Path(__file__).resolve().parent.parents[1]/'astra_clifton4/real_orbits5.tsv')
 for line in Path(fpath).open():
  d,*nums,m=map(int,line.split())
  for a in set(it.permutations(nums)):
   dc.add(sum(1<<(x-1) for x in range(1,32) if sum(a[i] for i in range(5) if x>>i&1)==d))
 return sorted(dc)
R=from_orig();assert len(R)==2629
N=6;K=6;planes=14
V=range(1,32);non=sorted(h for h in R if h.bit_count()<16);T=np.array(non,dtype=np.int64)
A=np.array([[(int(h)>>(v-1))&1 for v in V] for h in T],dtype=np.int64); assert len(T)==2614
ee=list(it.combinations(range(6),2));cuts=[sum(1<<(v-1) for v in V if ((v>>i)^(v>>j))&1) for i,j in ee]
eMasks=[(1<<i)|(1<<j) for i,j in ee]
def parts():
 Q=[]
 def go(A,i):
  if i==6:
   if not (2<=len(A)<=5):return
   # known f(1,6)=6, f(2,6)=9, f(3,6)=11, f(4,6)=13.
   allowed=planes-{2:6,3:9,4:11,5:13}[len(A)];ei=sum(1<<j for j,s in enumerate(eMasks) if any((a&s)==s for a in A))
   xy=sum(1<<(x-1) for x in V if all(x&a==a or x&a==0 for a in A))
   Q.append((allowed,ei,xy));return
  for j in range(len(A)):go(A[:j]+[A[j]|1<<i]+A[j+1:],i+1)
  go(A+[1<<i],i+1)
 go([1],1);return Q
partsall=parts()
def graphreps():
 trans=[[1<<ee.index(tuple(sorted((s[i],s[j])))) for i,j in ee] for s in it.permutations(range(6))]
 seen=set();ans=[]
 for m in range(1,1<<15):
  # total point count forces ≥5 cuts. Duplicates impossible by contraction.
  if m in seen or not 5<=m.bit_count()<=14:continue
  ids=[j for j in range(15) if m>>j&1]
  seen.update(sum(z[i] for i in ids) for z in trans)
  if any((m&ei).bit_count()>al for al,ei,xy in partsall):continue
  ans.append((m,ids))
 return sorted(ans,key=lambda v:(len(v[1]),v[1]))
def enum(g):
 m,idx=g;b0=planes-len(idx)
 want=np.array([max(0,K-sum((cuts[i]>>(v-1))&1 for i in idx)) for v in V],dtype=np.int64)
 permit=np.ones(len(T),dtype=bool)
 for al,ei,xy in partsall:
  if (m&ei).bit_count()==al:permit&=(T&xy)!=0
 solutions=[];nodes=0; leaves=Counter()
 def dfs(J,d,b,sel):
  nonlocal nodes;nodes+=1;active=np.where(d>0)[0]
  if not len(active):
   if b:raise AssertionError('f(5,6)>=14')
   solutions.append(tuple(sorted(sel)));return
  if b<max(d) or not len(J):return
  for h in range(6):
   if not len(J):return
   ar=A[np.ix_(J,active)];dd=d[active];cnt=ar.sum(0)
   if not min(cnt):return
   if b==1:
    solutions.extend(tuple(sorted(sel+[int(T[j])])) for j in J[np.all(ar==1,1)]);return
   # Direct exact integer inequalities. LP supplies proposal only.
   ws=[np.ones_like(dd),dd]
   changed=False
   for y in ws:
    w=ar@y;C=int(w.max());rhs=int(dd@y)
    if rhs>b*C:return
    keep=w>=rhs-(b-1)*C
    if not keep.all():J=J[keep];changed=True;break
   if changed:continue
   if len(J)<35:break
   res=linprog(-dd,A_ub=ar,b_ub=np.ones(len(J)),bounds=(0,1));assert res.success
   y=np.maximum(np.rint(res.x*100000).astype('int64'),0);assert int(np.max(y))<=100001 and int(np.max(y))*31*max(K,b)<2**63;vf=np.zeros(31,dtype='int64');vf[active]=y;LPW.add(tuple(map(int,vf)));w=ar@y;C=int(w.max());rhs=int(dd@y)
   if rhs>b*C:return
   keep=w>=rhs-(b-1)*C
   if keep.all():break
   J=J[keep]
  if not len(J):return
  ar=A[np.ix_(J,active)];cnt=ar.sum(0)
  if not min(cnt):return
  v=active[np.argmin(cnt/d[active])];hits=J[A[J,v]>0];hits=sorted(hits,key=lambda j:(-int(A[j]@d),int(j)))
  avail=np.ones(len(T),bool)
  for y in hits:
   dfs(J[avail[J]],np.maximum(d-A[y],0),b-1,sel+[int(T[y])]);avail[y]=False
 dfs(np.flatnonzero(permit),want,b0,[])
 assert len(solutions)==len(set(solutions))
 return solutions,nodes
if __name__=='__main__':
 gr=graphreps();print('graphs',len(gr),Counter(len(y) for x,y in gr),flush=True);out=(p/'five6');out.mkdir(exist_ok=True)
 ids=set(map(int,sys.argv[1:])) if len(sys.argv)>1 else range(len(gr))
 for i,g in enumerate(gr):
  if i not in ids:continue
  t=time.monotonic();s,n=enum(g);print(i,len(g[1]),len(s),n,round(time.monotonic()-t,3),flush=True)
  (out/f'g{i}.json').write_text(json.dumps({'cuts':[ee[j] for j in g[1]],'solutions':s,'nodes':n}))

 if LPW:(out/"weights.txt").write_text("".join(" ".join(map(str,vec))+"\n" for vec in sorted(LPW)))

~~~~~~


<a id="item-a6a4fb1067f2"></a>

### astra_cube6/small/lifts318.cpp

~~~~~~cpp
// All 53 published intermediate cover lists x 6 split labels; do not quotient by S5.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using P=array<int,7>;using V=array<int,63>;
U cv(const P& a,int d){U m=0;for(int x=1;x<64;x++){int z=0;for(int j=0;j<6;j++)if(x>>j&1)z+=a[j];if(z==d)m|=1ull<<(x-1);}return m;}
vector<U> cols;
struct Test{long long nodes=0;bool yes=false;array<U,10>witness={};
 void dfs(vector<vector<U>> cand,const vector<int>&idx,V need){
   ++nodes;bool done=true;for(int v:need)if(v>0)done=false;if(done){yes=true;return;}
   int n=idx.size();if(!n)return;
   vector<U>must(n);for(;;){
     V upper{};vector<U>supp(n,0);bool change=false;
     for(int j=0;j<n;j++){if(cand[j].empty())return;for(auto c:cand[j])supp[j]|=c;U m=supp[j];while(m){int i=__builtin_ctzll(m);m&=m-1;upper[i]++;}}
     U eq=0;for(int i=0;i<63;i++){if(need[i]>upper[i])return;if(need[i]>0&&need[i]==upper[i])eq|=1ull<<i;}
     for(int j=0;j<n;j++){U req=eq&supp[j];int old=cand[j].size();cand[j].erase(remove_if(cand[j].begin(),cand[j].end(),[&](U c){return (c&req)!=req;}),cand[j].end());if(cand[j].empty())return;if((int)cand[j].size()<old)change=true;}
     if(!change)break;
   }
   // independent search: pick the legal group having fewest options, then exhaust it.
   int q=0;for(int j=1;j<n;j++)if(cand[j].size()<cand[q].size())q=j;
   auto sub=cand;sub.erase(sub.begin()+q);auto rest=idx;rest.erase(rest.begin()+q);
   for(U m:cand[q]){V d=need;for(U s=m;s;s&=s-1)d[__builtin_ctzll(s)]--;dfs(sub,rest,d);if(yes){witness[idx[q]]=m;return;}}
 }
};
int main(int ac,char**v){string path=ac>1?v[1]:".";ifstream fs(path+"/classes.txt");int d,wt;while(fs>>d>>wt){P a;for(auto&x:a)fs>>x;do cols.push_back(cv(a,d));while(next_permutation(a.begin(),a.end()));}sort(cols.begin(),cols.end());assert(cols.size()==223559&&adjacent_find(cols.begin(),cols.end())==cols.end());
 ifstream fc(path+"/all318.txt");U h[10];long long tot=0;int ct=0,big=0;
 while(fc>>h[0]){for(int j=1;j<10;j++)fc>>h[j];U tight=0;
  for(int i=0;i<31;i++){int c=0;for(auto m:h)c+=(m>>i)&1;assert(c>=4);if(c==4)tight|=1ull<<i;}
  vector<vector<U>> cands(10);for(int j=0;j<10;j++){U req=h[j]&tight;for(U m:cols){U low=m&0x7fffffffull;if((low&~h[j])==0 && (low&req)==req)cands[j].push_back(m);}big=max(big,(int)cands[j].size());}
  V nd;for(int i=0;i<63;i++)nd[i]=(i<31?4:3);
  vector<int>idx={0,1,2,3,4,5,6,7,8,9};Test S;S.dfs(cands,idx,nd);tot+=S.nodes;if(S.yes){cerr<<"FEASIBLE "<<ct<<endl;return 1;}ct++;
 }assert(ct==318);cout<<"PASS: all 318 pointed envelopes, 223559 original normals, max group "<<big<<", exact nodes "<<tot<<", zero extensions"<<endl;
}

~~~~~~


<a id="item-299d5a0a81dd"></a>

### astra_cube6/small8proof/catalog.cpp

~~~~~~cpp
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using P=array<int,7>;int pc(U a){return __builtin_popcountll(a);}
int main(){vector<int>v;for(int x=1;x<128;x++)if(pc(x)<=3)v.push_back(x);ifstream f("classes.txt");int d,w;P a;vector<U>all;ofstream bin("nonedge.bin",ios::binary);
 while(f>>d>>w){for(int&x:a)f>>x;do{U m=0;for(int i=0;i<63;i++){int z=0;for(int j=0;j<7;j++)if((v[i]>>j)&1)z+=a[j];if(z==d)m|=1ull<<i;}all.push_back(m);if(pc(m)!=32)bin.write((char*)&m,8);}while(next_permutation(a.begin(),a.end()));}
 sort(all.begin(),all.end());assert(all.size()==223559&&unique(all.begin(),all.end())==all.end());cout<<"six-dimensional real maximal supports "<<all.size()<<", non-cut supports "<<count_if(all.begin(),all.end(),[](U m){return pc(m)!=32;})<<endl;return 0;}

~~~~~~


<a id="item-bdacf2e493fe"></a>

### astra_cube6/small8proof/replay8.py

~~~~~~py
"""From-scratch search of f(6,8): no stored catalogue, claim or numerical status
is accepted as an impossibility. Requires Python/NumPy/SciPy and a C++17
compiler with HiGHS C API (system install, or the library bundled by CasADi).
Any cutoffs leave an explicitly named open list; no timeout counts as proof.
An optional --work directory retains reconstructible intermediates.
"""
import argparse,os,sys,tempfile,subprocess,shutil,json,collections,itertools,time
from pathlib import Path
p=Path(__file__).resolve().parent
def execute(cmd,wd,env=None,output=None):
 print(' '.join(map(str,cmd[:4])),flush=True)
 z=subprocess.run(list(map(str,cmd)),cwd=wd,env=env,check=True,text=True,capture_output=True)
 if output is not None:Path(output).write_text(z.stdout)
 return z.stdout,z.stderr
def checklab(fn):
 c=json.loads(fn.read_text());n=sum(c.values());K=int(fn.name.split('-')[1]);V=[]
 for s in range(64):V.append(sum(z for b,z in c.items() if sum(1-int(b[i]) for i in range(6) if s>>i&1)==1))
 assert V[0]==0 and min(V[1:])>=K;return dict(Counter(V[1:]))
Counter=collections.Counter
def main(t):
 if any(t.iterdir()):raise RuntimeError('fresh empty work directory required (never silently trust a cache)')
 scripts=['six_lp_first.py','filter_sig6.py','sig6.py','positive_groups.py','split_K25.py']
 for s in scripts+['upper-7-19-weight1.json','upper-8-21-weight1.json','upper-10-26-weight1.json']:shutil.copy(p/s,t/s)
 cpp=os.environ.get('CXX','c++');flags=[cpp,'-std=c++17','-O3']
 inc=os.environ.get('HIGHS_INCLUDE_DIR');lib=os.environ.get('HIGHS_LIB_DIR')
 if not inc:
  try:import importlib.util;cas=importlib.util.find_spec('casadi').submodule_search_locations[0];inc=str(Path(cas)/'include/highs');lib=cas
  except (AttributeError,TypeError):
   inc=next((str(x) for x in [Path('/usr/include/highs'),Path('/usr/local/include/highs')] if (x/'interfaces/highs_c_api.h').exists()),None)
 if not inc:raise RuntimeError('set HIGHS_INCLUDE_DIR and optionally HIGHS_LIB_DIR')
 more=['-I'+inc]+(['-L'+lib,'-Wl,-rpath,'+lib] if lib else [])+['-lhighs']
 for name in ['enumerate_maximal','catalog','graph6all','six_exact_lp','sig_moments','sig_mcut','sig_mcut_cross','sig_search_cut']:
  execute(flags+[p/(name+'.cpp'),'-o',t/name]+(more if name in {'six_exact_lp','sig_search_cut'} else []),t)
 src,err=execute([t/'enumerate_maximal',6],t);assert 'traces=223559' in err
 classes={}
 for ln in src.splitlines():
  d,*a,old=map(int,ln.split());a=tuple(sorted(a+[2*d-sum(a)]));se=[sum(a[i] for i in range(7) if z>>i&1)==d for z in range(128)]
  w=sum((10,2,1)[z.bit_count()-1] for z in range(1,128) if z.bit_count()<=3 and se[z]);classes[d,a]=w
 assert len(classes)==243
 # Ordering of noncuts only matters within this fresh, coherent run.
 (t/'classes.txt').write_text(''.join(' '.join(map(str,[d,w,*a]))+'\n' for (d,a),w in sorted(classes.items(),key=lambda z:(-z[1],z[0][0],z[0][1]))))
 s,_=execute([t/'catalog'],t);assert '223538' in s;print(s,end='')
 s,_=execute([t/'graph6all',8,20,19,t,t/'six8'],t);assert 'retained 681' in s;print(s,end='')
 env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
 for mode in [0,1]:execute([sys.executable,t/'six_lp_first.py',8,mode],t,env,t/f'weights{mode}.log')
 import numpy as np
 root=[(int(x.stem[1:]),np.load(x)) for x in (t/'six8-col1').glob('g*.npy')];assert len(root)==681;root.sort(key=lambda v:(len(v[1]),v[0]))
 (t/'stage1.in').write_text(''.join(' '.join(map(str,[g,len(x),*x]))+'\n' for g,x in root))
 s,_=execute([t/'six_exact_lp',8,20,600,1,'six8','stage1.in'],t,env,t/'coarse.log')
 if 'WITNESS' in s:raise RuntimeError('unexpected possible witness; check directly before interpretation')
 s0=[x.split() for x in s.splitlines() if ' cert ' in x];assert len(s0)==681 and {int(x[0]) for x in s0}==set(range(681))
 coarse={int(x[0]) for x in s0 if x[4]=='1'};print('whole graph certificates',len(coarse),'uncut',681-len(coarse),flush=True)
 execute([sys.executable,t/'sig6.py',8,20],t,env,t/'types.log')
 execute([sys.executable,t/'filter_sig6.py',8,1,t/'coarse.log'],t,env,t/'typeweights.log')
 data=list((t/'six8-sig1').glob('g*.txt'));assert {int(x.stem[1:]) for x in data}==set(range(681))-coarse
 strs=[]
 for f in data:
  for l in f.open():
   a=list(map(int,l.split()));n=a[2];assert len(a)==3+3*n+sum(a[5:3+3*n:3]);strs.append((sum(a[5:3+3*n:3]),int(a[0]),int(a[1]),l))
 strs.sort();(t/'stage2.in').write_text(''.join(v[3] for v in strs))
 s,_=execute([t/'sig_moments','six8','stage2.in','t2a.in',0],t);print(s,end='')
 inp='t2a.in'
 for j in range(12):
  ou=f't2b{j}.in';s,_=execute([t/'sig_moments','six8',inp,ou,1],t);print(s,end='')
  if (t/inp).read_bytes()==(t/ou).read_bytes():inp=ou;break
  inp=ou
 # Independently verify positive control programs use the full type families,
 # not only the positive witness itself. Run K=8 here; all three witnesses were
 # previously checked by direct original-coordinate evaluation.
 execute([sys.executable,t/'positive_groups.py'],t,env)
 for K,M in [(7,19),(8,21),(10,26)]:
  pre=f'group-positive-{K}';execute([t/'sig_moments',pre,pre+'.in',pre+'-r.in',1],t)
  execute([t/'sig_mcut',pre,pre+'-r.in',pre+'.rows',96],t)
  ss,_=execute([t/'sig_search_cut',K,M,pre,pre+'-r.in',100000,pre+'.rows'],t)
  assert 'yes 1' in ss;checklab(t/f'upper-{K}-{M}-weight1.json')
 print('PASS positive controls',flush=True)
 todo=(t/inp).read_text().splitlines(keepends=True);total=len(todo)
 # The two difficult K(2,5) strata are partitioned by stabilizers of the actual plane multiset, not by demanding an invariant optimum.
 # Each signed moment filter is an additional necessary condition; no-orbit-missing checks also work when no child passes.
 graph_masks=[int(l.split()[1]) for l in (t/'six8.graphs').open()]
 E=list(itertools.combinations(range(7),2))
 def isK25(i):
  mask=graph_masks[i]
  deg=[sum((mask>>j)&1 for j,e in enumerate(E) if a in e) for a in range(7)]
  return sorted(deg)==[2,2,2,2,2,5,5] and not any(deg[a]==5 and deg[b]==5 for j,(a,b) in enumerate(E) if (mask>>j)&1)
 split=[];other=[]
 for line in todo:
  g,o,*_=map(int,line.split());(split if isK25(g) and o in (12,29) else other).append(line)
 if split:
  (t/'orbits.in').write_text(''.join(split));s,_=execute([sys.executable,t/'split_K25.py','orbits.in','suborbits.in'],t,env);print(s,end='')
  s,_=execute([t/'sig_moments','six8','suborbits.in','suborbits-m.in',1],t);print(s,end='')
  execute([t/'sig_mcut_cross','six8','suborbits-m.in','suborbits.rows',400],t)
  s,_=execute([t/'sig_search_cut',8,20,'six8','suborbits-m.in',250000,'suborbits.rows'],t,env,t/'split.log')
  cells=[q.split() for q in s.splitlines() if ' opt ' in q];ex=[tuple(map(int,ln.split()[:2])) for ln in (t/'suborbits-m.in').open()]
  got=[(int(q[0]),int(q[2])) for q in cells];assert ex==got and all(q[q.index('yes')+1]=='0' for q in cells)
  if all(q[q.index('closed')+1]=='1' for q in cells):todo=other
  print('stabilizer cases closed',sum(q[q.index('closed')+1]=='1' for q in cells),'of',len(cells),flush=True)
 for stage,(tool,cap,nrows) in enumerate([('sig_mcut',1200,96),('sig_mcut_cross',5000,400),('sig_mcut_cross',30000,600),('sig_mcut_cross',250000,600)]):
  if not todo:break
  ifn=f'step-{stage}.in';rows=f'step-{stage}.rows';(t/ifn).write_text(''.join(todo))
  execute([t/tool,'six8',ifn,rows,nrows],t)
  s,_=execute([t/'sig_search_cut',8,20,'six8',ifn,cap,rows],t,env,t/f'proof-{stage}.log')
  if 'yes 1' in s or 'WITNESS' in s:raise RuntimeError('unexpected possible witness; check directly before interpretation')
  records=[l.split() for l in s.splitlines() if ' opt ' in l];assert len(records)==len(todo)
  nx=[]
  for ln,r in zip(todo,records):
   g,o,*_=map(int,ln.split());assert int(r[0])==g and int(r[2])==o
   if r[r.index('closed')+1]!='1':nx.append(ln)
  print('stage',stage,'closed',len(todo)-len(nx),'unresolved',len(nx),flush=True);todo=nx
 if todo:
  (t/'OPEN.in').write_text(''.join(todo));print('NOT A PROOF: remaining profile count',len(todo));return 2
 print('PASS: all 681 cut-graph orbits eliminated, all',total,'moment-admissible profiles replayed, f(6,8)=21');return 0
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--work',type=Path);op=ap.parse_args()
 if op.work:
  t=op.work.resolve();t.mkdir(parents=True,exist_ok=True);sys.exit(main(t))
 with tempfile.TemporaryDirectory(prefix='cube8-independent-') as w:sys.exit(main(Path(w)))

~~~~~~
