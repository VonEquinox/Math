# 极大迹的尖锐权重：可复现源码

每个原文件有独立锚点与路径；可用仓库内的 <code>restore.py</code> 生成原生可执行目录。


<a id="item-41fa54afa54b"></a>

### astra_max_plane/finite_audit.cpp

~~~~~~cpp
// Exhaustive maximal origin-avoiding Boolean cube hyperplanes up to coordinate permutation.
// n<=6. Cramer's rule + 0/1 Hadamard bound, gcd normalization; exact ranks and weights.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <numeric>
#include <vector>
using namespace std;
ofstream cert; int n,D,a[6],fact[8],sumv[64],w[64]; uint64_t masks[16];
long long total=0,orbits=0,ones=0,frac=0,frworst=0,eq=0,pt[721]{}; vector<vector<int>> equals;
// coefficient-space rank over F_127 is exact: every 0/1 n x n minor has abs determinant <127.
bool rank_full(uint64_t mask){int row[6][6]{};bool used[6]{};int r=0;while(mask){int x=__builtin_ctzll(mask);mask&=mask-1;if(!x)continue;int v[6];for(int i=0;i<n;++i)v[i]=(x>>i)&1;for(int i=0;i<n;++i)if(v[i]){if(!used[i]){used[i]=true;copy(v,v+n,row[i]);if(++r==n)return true;break;}int u=v[i],s=row[i][i];for(int j=i+1;j<n;++j){v[j]=(s*v[j]-u*row[i][j])%127;if(v[j]<0)v[j]+=127;}v[i]=0;}}return false;}
void test(){int g=0;for(int i=0;i<n;++i)g=gcd(g,a[i]);if(!g)return;fill(masks,masks+D+1,0);for(int x=1;x<(1<<n);++x){int v=sumv[x^(x&-x)]+a[__builtin_ctz(x)];sumv[x]=v;if(v>=1&&v<=D)masks[v]|=uint64_t(1)<<x;}for(int b=1;b<=D;++b){uint64_t h=masks[b];if(gcd(b,g)>1||__builtin_popcountll(h)<n||!rank_full(h))continue;int orbit=fact[n];for(int i=0,j=0;i<n;i=j){j=i+1;while(j<n&&a[i]==a[j])++j;orbit/=fact[j-i];}if(cert.is_open()){cert<<b;for(int i=0;i<n;++i)cert<<" "<<a[i];cert<<"\n";}int wt=0;while(h){int x=__builtin_ctzll(h);h&=h-1;wt+=w[x];}assert(wt<=fact[n]);total+=orbit;++orbits;pt[wt]+=orbit;if(b>1){frac+=orbit;frworst=max<long long>(frworst,wt);assert(2*n*(fact[n]-wt)>=3*fact[n]);}if(wt==fact[n]){ones+=orbit;continue;}assert((n-1)*(fact[n]-wt)>=fact[n]);if((n-1)*(fact[n]-wt)==fact[n]){eq+=orbit;vector<int> p{b};p.insert(p.end(),a,a+n);equals.push_back(p);}}}
void gen(int j,int low){if(j==n){test();return;}for(a[j]=low;a[j]<=D;++a[j])gen(j+1,a[j]);}
int main(int argc,char** argv){if(argc!=2&&argc!=3)return 1;if(argc==3)cert.open(argv[2]);n=stoi(argv[1]);if(n<2||n>6)return 1;fact[0]=1;for(int i=1;i<=7;++i)fact[i]=i*fact[i-1];int64_t numerator=1;for(int i=0;i<=n;++i)numerator*=n+1;D=0;while(int64_t(D+1)*(D+1)*(int64_t(1)<<(2*n))<=numerator)++D;for(int x=1;x<(1<<n);++x){int k=__builtin_popcount(x);w[x]=fact[k-1]*fact[n-k];}gen(0,-D);cout<<"n="<<n<<" determinant_bound="<<D<<" total="<<total<<" coord_orbits="<<orbits<<" unit="<<ones<<" bound_equality="<<eq<<" fractional="<<frac<<" max_fractional_weight="<<frworst<<"/"<<fact[n]<<"\n";for(auto &a:equals){cout<<"  equality b="<<a[0]<<" a=";for(int i=1;i<=n;++i)cout<<' '<<a[i];cout<<'\n';}cout<<"  weight histogram, units 1/"<<fact[n]<<":";for(int i=0;i<=fact[n];++i)if(pt[i])cout<<' '<<i<<':'<<pt[i];cout<<'\n';}

~~~~~~


<a id="item-1c6e3f231190"></a>

### astra_max_plane/hermite_mixed_weight.py

~~~~~~py
"""Direct numerical projective S5/Hermite formulation. Modular consistency alone is not a proof."""
from itertools import product
from math import comb
import sys,numpy as np,sympy as s
def weighted(weights,cap):
 if not weights:yield ();return
 for i in range(cap//weights[0]+1):
  for p in weighted(weights[1:],cap-i*weights[0]):yield(i,)+p
def gauss(A,p):
 A=A.copy().astype(np.int64);n,m=A.shape;r=0
 for j in range(m):
  i=np.flatnonzero(A[r:,j])
  if not len(i):continue
  z=r+int(i[0]);A[[r,z]]=A[[z,r]]
  t=pow(int(A[r,j]),-1,p);A[r]=A[r]*t%p;A[r+1:]=(A[r+1:]-A[r+1:,j,None]*A[r])%p;r+=1
  if r==n:break
 return r
def run(k,bneed,D,p=127):
 v=s.symbols('c2:6');t=s.symbols('t');H=t**5-t**4+sum(a*t**(3-i)for i,a in enumerate(v));alpha=s.Rational(1,3)
 A=[s.expand(H.diff(t,4-i).subs(t,alpha)/s.factorial(4-i))for i in range(1,5)]
 B=[H.subs(t,1),H.diff(t).subs(t,1),H.diff(t,2).subs(t,1)/2,H.subs(t,-1)]
 y=s.symbols('b:4'); sol=s.solve([b-z for b,z in zip(B,y)],v,dict=True)[0]
 def mod(x):
  x=s.Rational(x);return int(x.p)*pow(int(x.q),-1,p)%p
 cc=[[mod(s.expand(a.subs(sol)).coeff(b))for b in y]+[mod(a.subs(sol).subs(dict.fromkeys(y,0)))]for a in A]
 whiteproj={v[i]:(-1)**(i+2)*comb(5,i+2)*s.Rational(1,5)**(i+2) for i in range(4)}
 wa=[mod(a.subs(whiteproj)) for a in A]
 beta=list(weighted([3,2,1,2],bneed-1)); bi={b:i for i,b in enumerate(beta)}; r=len(beta)
 move=[]
 for j in range(4):
  old=[];new=[]
  for i,b in enumerate(beta):
   z=list(b);z[j]+=1;z=tuple(z)
   if z in bi:old.append(i);new.append(bi[z])
  move.append((np.array(old),np.array(new)))
 def mult(f,j):
  a=f*cc[j][-1]
  for i,(u,vv) in enumerate(move):a[vv]+=f[u]*cc[j][i]
  return a%p
 n=sum(1 for x in weighted([2,3,4,5],D) if sum((i+1)*z for i,z in enumerate(x))>=k)
 M=np.empty((r,n),dtype=np.uint8);start=np.zeros(r,dtype=np.int32);start[bi[(0,0,0,0)]]=1; pos=0
 def dfs(j,fac,ordA,cost,av):
  nonlocal pos
  if j==4:
   if ordA>=k:M[:,pos]=fac;pos+=1
   return
  while cost<=D:
   dfs(j+1,fac,ordA,cost,av);cost+=2+j;ordA+=1+j;av=av*wa[j]%p;fac=mult(fac,j)
 dfs(0,start,0,0,1);assert pos==n
 from four_catalan_third import compact_full
 print('A,B,D',k,bneed,D,'matrix',M.shape,flush=True)
 ok,piv=compact_full(M,p);print('full minor',ok,piv,flush=True)
if __name__=='__main__':
 import sys
 if len(sys.argv)>1:run(*map(int,sys.argv[1:]))
 else:
  for gap in (7,5):
   for target in range(39,30,-1):
    a=target-2*gap;b=target-3*gap;d=a+b-2
    if b>=16:run(a,b,d)

~~~~~~


<a id="item-261f31b8a5d7"></a>

### astra_max_plane/maximal_knapsack_calibration.py

~~~~~~py
#!/usr/bin/env python3
"""Construct a positive inclusion-maximal Boolean hyperplane with #SAT as a single hitting layer.
All coefficients are rational, represented with one integer denominator. The explicit square incidence
matrix (rows given as 0-based supports) certifies maximality, not just a numerical rank.
JSON input: {"variables":3,"clauses":[[1,-2,3],[-1],[2,3]]}; output can be saved independently.
"""
from fractions import Fraction as F
from math import comb,factorial,prod
from itertools import product
import sys,json

def fixed_knapsack(v,cs):
    cs=[list(z) for z in cs]
    if not all(1<=abs(j)<=v for C in cs for j in C) or not all(len(C)<=3 for C in cs):raise ValueError('invalid 3CNF')
    while v+len(cs)<9:v+=1;cs.append([v])
    k=len(cs);T=sum(10**i for i in range(v+k))+4*sum(10**i for i in range(v+k,v+2*k));a=[]
    for j in range(1,v+1):
        for val in (0,1):
            a.append(10**(j-1)+sum(10**(v+k+s)*sum((lit>0)==val for lit in C if abs(lit)==j) for s,C in enumerate(cs)))
    for s in range(k):
        for j in (1,2,3):a.append(10**(v+s)+j*10**(v+k+s))
    return a,T,v+k

def calibrate(a,T,ell,M=None):
    if ell<9 or min(a)<1 or T<=0:raise ValueError('positive inputs and layer >=9 required')
    if M is None:M=10**len(str(100*ell*(sum(a)+T+1)))
    Q=ell*M+T;den=4*Q;numerator=[];rows=[];hard=[];Y={};cp={}
    def lab(x):
        assert 0<x<den
        numerator.append(x);return len(numerator)-1
    def hit(*ids):
        assert len(set(ids))==len(ids) and sum(numerator[j] for j in ids)==den
        rows.append(ids)
    A=[lab(Q) for _ in range(4)];ab=lab(3*Q)
    for x in A:hit(x,ab)
    hit(*A)
    Y[0]=A[0];Y[1]=lab(Q+1)
    def dup(i):
        if i not in cp:
            bar=lab(den-numerator[i]);clone=lab(numerator[i]);hit(i,bar);hit(clone,bar);cp[i]=clone
        return cp[i]
    def add(i,j):
        assert i in Y and j in Y and i+j<=Q
        if i+j in Y:return i+j
        l=Y[i];r=dup(l) if i==j else Y[j]
        Y[i+j]=lab(Q+i+j);aux=lab(2*Q-i-j);hit(l,r,aux);hit(Y[i+j],A[0],aux)
        return i+j
    def times(i,d):
        assert d>=1
        k=i
        for j in range(1,d):k=add(k,i)
        return k
    L=len(str(Q));power=1
    for i in range(1,L):power=times(power,10)
    def digits(j):
        y=0
        for i,ch in enumerate(str(j)[::-1]):
            if ch!='0':
                v=times(10**i,int(ch));y=v if not y else add(y,v)
        assert y==j
        return y
    digits(Q);halfbar=lab(2*Q);hit(A[0],A[1],halfbar);hit(Y[Q],halfbar)
    for x in a:
        t=4*(M+x);digits(t);h=lab(t);z=lab(3*Q-t);hit(h,A[0],z);hit(Y[t],z);hard.append(h)
    assert len(rows)==len(numerator)
    ref=set(hard);ming=min(numerator[i] for i in hard);calmin=min(s for i,s in enumerate(numerator) if i not in ref)
    assert (ell+1)*ming>den and (ell-1)*ming+calmin>den and calmin>=Q
    return dict(denominator=den,numerators=numerator,rank_rows=rows,hard_indices=hard,layer=ell,Q=Q,hard_count=len(a),expected_determinant_absolute=den)

def determinant_mod(C,prime=1000003):
    n=len(C['numerators']);A=[{j:1 for j in row} for row in C['rank_rows']];ans=1
    for col in range(n):
        pivot=next((i for i in range(col,n) if A[i].get(col,0)%prime),None)
        if pivot is None:return 0
        if pivot!=col:A[col],A[pivot]=A[pivot],A[col];ans=-ans
        row=A[col];lead=row[col]%prime;ans=ans*lead%prime;inv=pow(lead,prime-2,prime)
        for i in range(col+1,n):
            z=A[i].get(col,0)*inv%prime
            if z:
                for j,v in row.items():
                    t=(A[i].get(j,0)-z*v)%prime
                    if t:A[i][j]=t
                    else:A[i].pop(j,None)
    return ans%prime

def recover_layer(values,n_base,ell):
    """Exact interpolation of A_ell from l weights of unit paddings at N=n_base,...; n_base is initial pre-padding dimension."""
    assert len(values)==ell
    xs=[];ys=[];at=ell-1
    for N,w in values:
        xs.append(N);ys.append(prod(N-j for j in range(ell))*(w-F(N-n_base,N)))
    return sum(y*prod(F(at-b,a-b) for b in xs if b!=a) for a,y in zip(xs,ys))/factorial(ell-1)

if __name__=='__main__':
    a=json.loads(sys.argv[1]) if len(sys.argv)>1 else json.load(sys.stdin)
    K=fixed_knapsack(a['variables'],a['clauses']);C=calibrate(*K);print(json.dumps(C,separators=(',',':')))

~~~~~~


<a id="item-ec395093ee0c"></a>

### astra_max_plane/rank_defect_kernel.py

~~~~~~py
#!/usr/bin/env python3
"""All rank h=p+k traces of n-cube with exactly p augmented singleton hits.
No real normal enumeration. --orbits also lists frequency of labeled traces.
The potentially large dependence on k in this transparent verifier is intentional."""
from itertools import product,combinations,permutations
from functools import lru_cache
from fractions import Fraction as F
from math import comb, factorial,prod
from collections import Counter
import argparse
def comps(n,d):
    if d==1:
        yield n,
    else:
        for i in range(n+1):
            for r in comps(n-i,d-1):yield (i,)+r
def invert(M):
    n=len(M); mat=[[F(x) for x in row]+[F(i==j) for j in range(n)] for i,row in enumerate(M)]
    for i in range(n):
        h=next((h for h in range(i,n) if mat[h][i]),None)
        if h is None:return
        mat[i],mat[h]=mat[h],mat[i]
        z=mat[i][i];mat[i]=[q/z for q in mat[i]]
        for h in range(n):
            if h!=i and mat[h][i]:
                z=mat[h][i];mat[h]=[x-z*y for x,y in zip(mat[h],mat[i])]
    return [r[n:] for r in mat]
@lru_cache(None)
def alphas(D,k):
    rows=lambda B:[[(v>>j)&1 for j in range(k)] for v in B]
    for B in combinations(D,k):
        inv=invert(rows(B))
        if inv is None:continue
        out=[]
        for rhs in product((0,1),repeat=k):
            a=[sum(x*y for x,y in zip(row,rhs)) for row in inv]
            if not any(a):continue
            flags=[sum(x*y for x,y in zip(row,a)) for row in rows(D)]
            if any(x not in (0,1) for x in flags):continue
            # normalized to a common denominator for the fast hot loop
            from math import lcm
            den=lcm(*(x.denominator for x in a));an=tuple(int(x*den) for x in a)
            out.append((den,an,sum(flag==1 and 1<<v or 0 for v,flag in zip(D,flags))))
        return tuple(out)
    return ()
def canonical(p,m,pats):
    """Return intrinsic orbit signature and number of symmetries of residual block quotient."""
    m=list(m);m[0]+=1
    D=sorted((v for v,z in enumerate(m) if z),key=lambda v:m[v]);s=tuple(m[v] for v in D);B=len(D);full=(1<<B)-1
    orig=tuple((sum(1<<i for i,v in enumerate(D) if mask>>v&1),L) for mask,L in pats)
    best=None; count=0
    perms=product(*[list(permutations(i for i,sv in enumerate(s) if sv==z)) for z in dict.fromkeys(s)])
    for ords in perms:
        perm=sum(ords,());x=tuple(sorted(min((t,L),(full^t,p-L)) for mask,L in orig for t in [sum((1<<j) for j,i in enumerate(perm) if mask>>i&1)]))
        if best is None or x<best:best=x;count=1
        elif x==best:count+=1
    return (p,s,best),count*prod(factorial(z) for z in s)*factorial(p)
def kernel(n,p,k,orbits=False):
    assert n>=2 and p>=0 and k>=0 and p+k<=n
    if k==0:return Counter({F(p,n):comb(n+1,p)}),1
    weights=set(); seen=set();cnt=Counter();num=factorial(n+1)
    for m in comps(n-p,1<<k):
        D=tuple(v for v,z in enumerate(m) if z);A=alphas(D,k)
        if not A:continue
        shapes=[(den,an,mask,sum(m[v] for v in D if mask>>v&1)) for den,an,mask in A]
        for ell in product(range(p+1),repeat=k):
            pats=[];sizes=[];y=[1-L for L in ell]
            for den,an,mask,s in shapes:
                lnum=den-sum(x*z for x,z in zip(an,y))
                if lnum%den or lnum<0 or lnum>p*den:continue
                L=lnum//den
                if s+L==1 or s+L==n:break
                pats.append((mask,L));sizes.append((s+L-1,L))
            else:
                w=(p+sum(F(comb(p,L),comb(n-1,s)) for s,L in sizes))/n
                weights.add(w)
                if orbits:
                    key,aut=canonical(p,m,pats)
                    if key in seen:continue
                    seen.add(key);assert num%aut==0;cnt[w]+=num//aut
    if orbits:return cnt,len(seen)
    return sorted(weights,reverse=True),None
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('n',type=int);ap.add_argument('p',type=int);ap.add_argument('k',type=int);ap.add_argument('--orbits',action='store_true');args=ap.parse_args()
    z,no=kernel(args.n,args.p,args.k,args.orbits);print(f'n={args.n} p={args.p} k={args.k}: {len(z)} weights');print(' '.join(map(str,sorted(z,reverse=True))))
    if args.orbits:print(f'{no} orbits; {sum(z.values())} labeled traces; multiplicities:', ' '.join(f'{w}:{a}' for w,a in sorted(z.items(),reverse=True)))

~~~~~~


<a id="item-3fd363a840e1"></a>

### astra_max_plane/subset_weight_rank.py

~~~~~~py
"""Exact Boolean weight and trace maximality from a rational normal. No Boolean rows are enumerated.
Example: python subset_weight_rank.py '[["1/2",3],["1",7],["-2",2],["0",1]]'
The coefficient multiplicities are compressed for the Gram determinant. Output size may grow with n.
"""
from math import comb,lcm
from collections import Counter
from fractions import Fraction as F
import json,sys
def divfactor(P,a):
    if not a:return {k:v//2 for k,v in P.items()}
    Q={}
    for k in sorted(P,reverse=a<0):
        v=P[k]-Q.get(k-a,0)
        assert v>=0
        if v:Q[k]=v
    return Q
def determinant(A):
    if not A:return 1
    A=[r[:] for r in A];n=len(A);den=1;sign=1
    for k in range(n-1):
        i=next((j for j in range(k,n) if A[j][k]),None)
        if i is None:return 0
        if i!=k:A[i],A[k]=A[k],A[i];sign=-sign
        for i in range(k+1,n):
            for j in range(k+1,n):
                v=A[k][k]*A[i][j]-A[i][k]*A[k][j];assert v%den==0;A[i][j]=v//den
        den=A[k][k]
        for i in range(k+1,n):A[i][k]=0
    return sign*A[-1][-1]
def exact(rows):
    c=Counter()
    for v,m in rows:
        if type(m)!=int or m<=0:raise ValueError('positive integer multiplicity required')
        c[F(v)]+=m
    n=sum(c.values())
    if not n:raise ValueError('nonempty normal required')
    D=lcm(*(v.denominator for v in c));a=sorted((int(v*D),m) for v,m in c.items());M=[m for _,m in a]
    dp=[{0:1}]+[{} for _ in range(n)];last=0
    # A labelled subset chooses each occurrence independently, even for equal entries.
    for v,m in a:
        for _ in range(m):
            for j in range(last+1,0,-1):
                b=dp[j]
                for k,r in dp[j-1].items():b[k+v]=b.get(k+v,0)+r
            last+=1
    count=[b.get(D,0) for b in dp];w=sum(F(count[j],j*comb(n,j)) for j in range(1,n+1))
    P=Counter()
    for b in dp:P.update(b)
    K=len(a);T=[[0]*K for _ in a];diff=[]
    for i,(v,m) in enumerate(a):
        Q=divfactor(P,v);diag=Q.get(D-v,0)
        pair=divfactor(Q,v).get(D-2*v,0) if m>=2 else 0
        if m>=2:diff.append(diag-pair)
        T[i][i]=m*(diag+(m-1)*pair)
        for j,u in enumerate(a[:i]):
            z=divfactor(Q,u[0]).get(D-v-u[0],0)
            T[i][j]=T[j][i]=m*u[1]*z
    det=determinant(T);assert det>=0 and all(x>=0 for x in diff)
    return {'dimension':n,'weight':str(w),'maximal':all(diff) and det!=0,'hits_by_size':count,'reduced_gram_determinant':str(det),'within_group_eigenvalues':diff}
if __name__=='__main__':print(json.dumps(exact(json.loads(sys.argv[1]) if len(sys.argv)>1 else json.load(sys.stdin)),indent=2))

~~~~~~


<a id="item-a659d3e10c8e"></a>

### astra_max_plane/true_cut_cost_fractional.py

~~~~~~py
"""Exact rational folded-layer LP for the cost 3 per sheet and 1 more per genuine cut. Numerical optimization proposes rational vectors only; all 243/5235 class inequalities are then independently checked over Q. Equality witnesses reconstructed by uniformly distributing S_{n+1} orbits; n=5 can check integer designs natively."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations,permutations
from math import comb
import numpy as np,json,sys
P=Path(__file__).parent

def hw(n):
 if n==5:
  normal={(tuple(sorted(a+[2*d-sum(a)])),d) for l in (P.parent/'astra_clifton4/real_orbits5.tsv').read_text().splitlines()for d,*a,_ in [list(map(int,l.split()))]}
 elif n==6:normal={(tuple(a),d) for l in (P.parent/'astra_cube6/small/classes.txt').read_text().splitlines()for d,_,*a in [list(map(int,l.split()))]}
 elif n==7:normal={(tuple(int(i)for i in a.split()),int(d))for l in(P/'seven_augmented_orbits.tsv').read_text().splitlines()[1:]for d,a,_,_ in [l.split('\t')]}
 else:raise ValueError(n)
 normal.add((tuple(sorted([0]*(n-3)+[0,1,1,2])),2)) # proper cut-enclosed traces have a two-cut wedge envelope? see doc; for fractional use extra conservative bound instead
 N=n+1;X=np.array([[s>>j&1 for j in range(N)]for s in range(1,1<<n)],dtype=np.int16);bins=np.array([min(s.bit_count(),N-s.bit_count())for s in range(1,1<<n)],dtype=np.int16);R={};sz=tuple(np.bincount(bins)[1:].tolist());
 for a,d in sorted(normal):
  assert sum(a)==2*d and len(a)==N,(n,a);v=tuple(np.bincount(bins[X@a==d],minlength=len(sz)+1)[1:].tolist());co=4 if sum(v)==(1<<(n-1))else 3;R[(v,co)]=(d,a)
 # A real noncut which can be maximalized only to a cut is contained in a true affine (n-2)-flat of that cut. Include EVERY trace on the ambient cut with a weighted optimum from an (n−1)D affine section in independent proof when needed.
 return R,sz

def lp(n):
 from scipy.optimize import linprog
 R,N=hw(n);V=list(R);A=np.array([v for v,c in V]);cost=np.array([c for v,c in V]);res=linprog(cost,A_ub=-A.T,b_ub=-np.array(N),options={'threads':1});assert res.success;yes=[(j,F(float(x)).limit_denominator(1<<24))for j,x in enumerate(res.x)if x>1e-9];pr=[F(float(-x)).limit_denominator(1<<24)for x in res.ineqlin.marginals];obj=sum(a*b for a,b in zip(pr,N));assert all(x>=0 for x in pr);assert all(sum(a*b for a,b in zip(pr,v))<=c for v,c in V);assert sum(w*V[j][1]for j,w in yes)==obj;assert all(sum(w*V[j][0][k]for j,w in yes)>=N[k]for k in range(len(N)));print('n',n,'at least over maximal and wedge: ',obj,' prices',pr,'  witnesses (orientation, total mass, cost):',[(R[V[j]],str(w),V[j][1])for j,w in yes],flush=True);return R,N,pr,yes
if __name__=='__main__':
 for n in map(int,sys.argv[1:]):lp(n)

~~~~~~


<a id="item-00769931a5b2"></a>

### astra_max_plane/verify_cycle_lp.py

~~~~~~py
"""Exact checks for directed cycles, full rational LP feasible pairs, age bounds."""
from fractions import Fraction as F
from itertools import combinations_with_replacement,permutations
from random import Random
from math import factorial
from scipy.optimize import linprog
import numpy as np
R=Random(18727046);cert=0;cycles=0;roots=0;agebetter=0;lpbetter=0;best=None
def check(a,d,deep):
 global cert,cycles,roots,agebetter,lpbetter,best
 n=len(a);S=[0]
 for c in a:S+=[v+c for v in S]
 H=[s for s,v in enumerate(S) if s and v%d==0 and v<=d];N=factorial(n)
 W=sum(factorial(s.bit_count()-1)*factorial(n-s.bit_count()) for s,v in enumerate(S) if v==d);nw=F(n*W,N)
 A=np.array([[bool(s>>j&1) for j in range(n)] for s in H],int).reshape((-1,n));lo=linprog(np.ones(n),A_ub=-A,b_ub=-np.ones(len(H)),method='highs')
 assert lo.success
 xx=[F(float(v)).limit_denominator(10000) for v in lo.x];yy=[F(float(-v)).limit_denominator(10000) for v in lo.ineqlin.marginals]
 assert all(v>=0 for v in xx+yy) and all(sum(v for j,v in enumerate(xx) if s>>j&1)>=1 for s in H) and all(sum(v for v,s in zip(yy,H) if s>>j&1)<=1 for j in range(n)) and sum(xx)==sum(yy) and nw<=sum(xx)
 la=min(F(sum(d-(k*c)%d for c in a if c%d or c<=d),d) for k in range(d))
 t=sum(c%d!=0 for c in a);u=sum(c%d==0 and c>d for c in a);assert sum(xx)<=la<=F(2*n-t,2)-u
 agebetter+=la<F(2*n-t,2)-u;lpbetter+=sum(xx)<la;cert+=1
 if nw>0 and la>sum(xx) and (best is None or la-sum(xx)>best[0]):best=(la-sum(xx),a,d,nw,sum(xx),la,xx)
 if not deep:return
 for s,sv in enumerate(S):
  if sv!=d:continue
  X=[i for i in range(n) if s>>i&1]
  for b in permutations(X[1:]):
   C=(X[0],)+b;L=len(C);hh=[0]
   for j in C[:-1]:hh.append(hh[-1]+a[j])
   M={}
   for j,v in enumerate(hh):
    if (v%d) not in M or hh[M[v%d]]<v:M[v%d]=j
   E={v:hh[(j+1)%L]%d for v,j in M.items()};roots+=1
   for o in E:
    vv=o;path=[]
    while vv not in path:path.append(vv);vv=E[vv]
    cyc=path[path.index(vv):];indices=[C[M[z]] for z in cyc];value=sum(a[j] for j in indices);assert value%d==0 and value<=d;assert sum(xx[j] for j in indices)>=1;cycles+=1
for n in range(1,9):
 for i in range(45):
  d=R.choice([2,3,4,5,6,7,10]);a=tuple(R.randint(-2*d,3*d) for _ in range(n));check(a,d,n<=6)
for n in range(2,10):check((1,)*n,3,n<=7)
for a,d in [((3,-2,1,2,-1,4),1),((1,-1,4,4),4),((1,2,1,2,1,2),3),((2,3,-5,6,6,-1),6)]:check(a,d,True)
print('PASS primal/dual LP exact pairs',cert,'hit cycles',roots,'class-functional cycles checked',cycles,'age stricter than baseline',agebetter,'LP stricter than age',lpbetter)
print('Strict example (gap, numerators, denominator, n*w, LP, best age bound, feasible primal):',best)

~~~~~~


<a id="item-df74b71a10f7"></a>

### astra_max_plane/verify_elliptic_extremals.py

~~~~~~py
"""Exact rank-one cube section audit. Python 3 + SymPy. No optimization solver."""
from itertools import product
import math,sys
import sympy as s
X=s.symbols('x0:4')
pts=sorted((1,*u) for u in product((-1,1),repeat=3))
blocks=[[v for v in pts if sum(t<0 for t in v)%2==k] for k in (0,1)]
def lin(v): return sum(t*x for x,t in zip(X,v))
def primitive(f):
 p=s.Poly(f,X); _,p=p.primitive()
 return p.as_expr() if p.LC()>0 else -p.as_expr()
def chart(f,bs): # f(B X), B's four columns are the point vectors
 return s.Poly(f.subs(dict(zip(X,[sum(X[j]*bs[j][i] for j in range(4)) for i in range(4)])),simultaneous=True),X)
def reciprocal(f,bs):
 p=chart(f,bs); terms=p.terms()
 high=[max(a[i] for a,c in terms) for i in range(4)]
 g=sum(c*math.prod(lin(bs[i])**(high[i]-a[i]) for i in range(4)) for a,c in terms)
 return primitive(g)
def mult(f,bs,D):
 a=chart(f,bs).monoms()
 return [D-max(z[i] for z in a) for i in range(4)]
def run(tmax,idx):
 v=pts[idx]; k=int(v in blocks[1]); f=lin(v); # hyperplane through other three vertices of the orthogonal frame.
 for t in range(1,tmax+1):
  D=s.Poly(f,X).total_degree(); assert D==t*(t+1)//2
  mm={p:m for bs in blocks for p,m in zip(bs,mult(f,bs,D))}
  for j,bs in enumerate(blocks):
   for p in bs: assert mm[p]==((t+1)//2)**2-(p==v) if j==k else mm[p]==(t//2)*(t//2+1)
  assert 4*D-sum(mm.values())==1
  print('marker',v,'t',t,'D',D,'terms',len(s.Poly(f,X).terms()),'m',*(mm[p] for p in pts),flush=True)
  if t<tmax: f=reciprocal(f,blocks[k^(t%2)])
if __name__=='__main__':
 run(int(sys.argv[1]) if len(sys.argv)>1 else 4,int(sys.argv[2]) if len(sys.argv)>2 else 7)

~~~~~~


<a id="item-4c2f1589a3e8"></a>

### astra_max_plane/verify_genus_sharp_theta.py

~~~~~~py
"""Explicit arrow symmetric matrices, integer equations C and B encoded by
linear forms; certify good reductions, reconstruct every rational point used,
then test ordinary and fat rank at the sharp threshold. No theta data are fed
into Hasse matrices. Base prime p=1009, zero-dimensional test is exact Groebner.
"""
import itertools,math,random,sys
import numpy as np,sympy as sp
from verify_guardo_first_jumps import rowrank,P
from verify_guardo_multipuncture import evalblock
p=P;x,y=sp.symbols('x y');inv=[0]+[pow(i,-1,p) for i in range(1,p)]
def nullrow(A,n):
 a=np.array(A,dtype='int64').reshape(-1,n)%p;k=0;pc=[]
 for j in range(n):
  ls=np.flatnonzero(a[k:,j])
  if not len(ls):continue
  t=k+int(ls[0]);a[[k,t]]=a[[t,k]];a[k]=a[k]*inv[a[k,j]]%p
  for i in range(len(a)):
   if i!=k:a[i]=(a[i]-a[i,j]*a[k])%p
  pc.append(j);k+=1
  if k==len(a):break
 if len(pc)!=n-1:return None
 f=next(i for i in range(n) if i not in pc);u=np.zeros(n,dtype='int64');u[f]=1
 for j,i in enumerate(pc):u[i]=-a[j,f]%p
 return u
def inter(u,v):
 q=np.cross(u,v)%p
 if not q[2]:return None
 return tuple(map(int,q[:2]*inv[q[2]]%p))
def norm(z):return z*inv[next(int(c) for c in z if c)]%p
def lin(A):return sp.Poly(int(A[0])*x+int(A[1])*y+int(A[2]),x,y,modulus=p)
def run(a):
 rng=random.Random(8317+17*a);L=[[rng.randrange(1,50) for _ in range(3)] for i in range(a)];V=[[rng.randrange(1,50) for _ in range(3)] for i in range(a-1)];L=np.array(L);V=np.array(V)
 R0=[inter(L[i],L[j]) for i,j in itertools.combinations(range(1,a),2)]+[inter(L[i],V[i-1]) for i in range(1,a)]
 assert None not in R0 and len(set(R0))==math.comb(a,2)
 ll=[lin(u) for u in L];vv=[lin(u) for u in V];C=math.prod(ll)
 for i in range(1,a):C-=vv[i-1]**2*math.prod(ll[j] for j in range(1,a) if i!=j)
 c=C.as_expr();g=sp.groebner([c,sp.diff(c,x),sp.diff(c,y)],x,y,modulus=p,order='grevlex');assert list(g)==[1],g
 un=sp.Poly(sum(int(z)*x**i for (i,j),z in C.terms() if i+j==a),x,modulus=p);assert un.degree()==a and sp.gcd(un,un.diff()).degree()==0
 print('smooth a=',a,'F1009 unit affine Groebner, simple infinity divisor; L=',L.tolist(),'spokes=',V.tolist(),flush=True)
 E=[];U=[]
 leaves=L[1:]
 for X in range(p):
  W=np.vstack((np.full(p,X),np.arange(p),np.ones(p,dtype='int64')))
  l=L@W%p;v=V@W%p;z=l[0].copy()
  for w in l[1:]:z=z*w%p
  for h in range(a-1):
   w=v[h]**2%p
   for j in range(a-1):
    if j!=h:w=w*l[j+1]%p
   z=(z-w)%p
  for Y in np.flatnonzero(z==0):
   S=np.diag(l[:,Y]);S[0,1:]=S[1:,0]=v[:,Y];u=nullrow(S,a);assert u is not None;E.append((X,int(Y)));U.append(u)
 U=np.vstack(U);Q=np.c_[np.array(E),np.ones(len(E),dtype='int64')];I0={i for i,u in enumerate(U) if u[0]==0};assert set(E[i] for i in I0)==set(R0)
 IR=set(I0);J=[]
 for it in range(100000):
  i,j=rng.sample(list(range(len(E))),2);z=norm(np.cross(Q[i],Q[j])%p);h=set(np.flatnonzero(Q@z%p==0))
  if len(h)==a and not (IR&h):
   IR|=h;J.append(z.tolist())
   if len(J)==a-1:break
 assert len(J)==a-1
 t=math.comb(a,2)
 for it in range(150000):
  inds=rng.sample([i for i in range(len(E)) if i not in IR],a-1);w=nullrow(U[inds],a)
  if w is None:continue
  IW=set(np.flatnonzero(U@w%p==0))
  if len(IW)==t and not (IR&IW):break
 else:raise RuntimeError('not split, increase attempts')
 red=[E[i] for i in sorted(IR)];T=[E[i] for i in sorted(IW)];X=red+T;b=2*a-2;h=math.comb(a-1,2);assert len(red)==a*a+h-1 and len(X)==a*b
 print('degree b=',b,'minors box: red e0, white vector',w.tolist(),'extrared lines',J,'#curvePts',len(E),'reduced',len(red),len(T),'tries',it,flush=True)
 print('red=',red,flush=True);print('white=',T,flush=True)
 E1=np.array([evalblock(2,b,1,z)[0] for z in X]);assert math.comb(b+2,2)-rowrank(E1)==math.comb(b-a+2,2)+1
 cases=[(m,(2*a-2 if m==1 else m*a+a-3)) for m in [1,2,3,4]]
 for m,tD in cases:
  for D in (tD-1,tD):
   ev=[evalblock(2,D,m,z) for z in X];v0=rowrank(np.concatenate(ev))-rowrank(np.concatenate(ev[:len(red)]))
   assert (v0>0)==(D==tD),(a,m,D,v0)
   print('sharp witness a,b,m,D,difference',a,b,m,D,v0,flush=True)
  # one less puncture, still keeping at least a^2+h red points; compare to measured ordinary support threshold.
  if m in (2,3):
   nn=len(red)+1
   def dd(D,j):
    ev=[evalblock(2,D,j,z) for z in X];return rowrank(np.concatenate(ev))-rowrank(np.concatenate(ev[:nn]))
   d1=next(i for i in range(3*a+1) if dd(i,1)>0);D=(m-1)*a+d1
   assert dd(D-1,m)==0 and dd(D,m)>0
   print('one-point transition',a,b,m,'actual d1',d1,'exact shifted',D,flush=True)
 print('PASS good reduction and all original-coordinate ranks a=',a,flush=True)
for a in list(map(int,sys.argv[1:])) or [4,5]:run(a)

~~~~~~


<a id="item-5bf10f5d5e05"></a>

### astra_max_plane/verify_k22_signatures.py

~~~~~~py
"""Verify the Walsh signatures and modular reductions in the 22-cover proof, from the 63 true rows."""
from itertools import combinations
from collections import Counter
def comp(n,k):
    if k==1:yield (n,);return
    for i in range(n+1):
        for q in comp(n-i,k-1):yield (i,)+q
def groups():
    I=range(7);P=[s for n in [1,2,3] for s in combinations(I,n)];T=[s for n in [2,4,6] for s in combinations(I,n)]
    types=Counter()
    for b in comp(5,7):
        ty=tuple(sorted((x for x in b if x),reverse=True));types[ty]+=1
        hs=[set(s) for s in P if sum(b[i] for i in s)==len(s)-1];assert sum((10,2,1)[len(s)-1] for s in hs)==60
        for t in T:
            w=sum((-1)**len(s.intersection(t)) for s in hs)
            if len(t)==6:
                i=next(x for x in I if x not in t)
                expected=({5:-6}.get(b[i],-4) if ty==(5,) else {-1:0,1:-10}.get(b[i],0) if ty==(4,1) else {3:-15,2:5}.get(b[i],-5) if ty==(3,2) else -20*int(b[i]==1) if ty==(2,2,1) else 0)
                assert w==expected
            if len(t)==2 and ty in ((4,1),(2,2,1)):
                v=b.index(1);u=b.index(4) if ty==(4,1) else None;h=1 if ty==(4,1) else 2
                r=w-2*h*int(v not in t)
                assert r%4==0 and (r//4)%2==int(u is not None and u in t and v not in t)
            if ty not in ((3,1,1),(2,1,1,1),(1,1,1,1,1)):continue
            assert w%8==0
            if len(t)==4:
                R=set(I)-set(t);e={i for i in I if b[i]==1}
                if ty==(3,1,1):v=b.index(3);answer=int(e<=R)*(1+int(v in R))
                elif ty==(2,1,1,1):answer=3*int(e==R)
                else:answer=0
                assert -(w//8)==answer
            elif len(t)==2:
                if ty==(3,1,1):v=b.index(3);answer=-int(v in t and sum(b[i]==0 for i in t)==1)
                elif ty==(2,1,1,1):v=b.index(2);q={i for i in I if b[i]!=1};answer=(1-2*int(v in t))*int(set(t)<=q)
                else:answer=4*int(all(b[i]==0 for i in t))
                assert -(w//8)==answer
    print('All 462 Walsh columns checked:',dict(types))
if __name__=='__main__':groups()

~~~~~~


<a id="item-878ff4f304d2"></a>

### astra_max_plane/verify_maximal_calibration.py

~~~~~~py
from maximal_knapsack_calibration import *
from collections import Counter
from random import Random
rng=Random(2768923);sizes=[];checks=0
for v,k in [(2,2),(3,2),(4,4),(6,6),(10,12)]:
 for z in range(3):
    cs=[[rng.choice([-1,1])*rng.randint(1,v) for j in range(rng.randint(1,3))] for s in range(k)]
    a,T,ell=fixed_knapsack(v,cs);C=calibrate(a,T,ell);n=len(C['numerators']);sizes.append(n)
    for pp in (1000003,1000033):
        dm=determinant_mod(C,pp);assert dm in {C['denominator']%pp,(-C['denominator'])%pp},(n,pp,dm,C['denominator']%pp)
        assert dm!=0;checks+=1
    if v<=6:
        # Independent exact meet-in-the-middle cardinality layer, no use of the SAT-to-clause digit proof.
        h=[C['numerators'][i] for i in C['hard_indices']]
        def sums(w):
            v=Counter({(0,0):1})
            for x in w:v.update(Counter({(j+1,s+x):ct for (j,s),ct in v.items()}))
            return v
        left=sums(h[:len(h)//2]);right=sums(h[len(h)//2:]);A=sum(ct*right[ell-i,C['denominator']-s]for(i,s),ct in left.items())
        want=sum(all(any(bool(bits[abs(j)-1])==(j>0)for j in cl)for cl in cs)for bits in product((0,1),repeat=v));assert A==want
print('15 genuine CNFs; rank square dimensions',sizes,';',checks,'independent modular determinants match absolute 4Q; first 12 checked by exact subset layer versus original truth table',flush=True)
# Full maximal plane at finite rational denominators: compute ALL coefficients by integer knapsack, and recover count from its weights only.
a=list(range(1,12));T=51;ell=9;C=calibrate(a,T,ell,128);n=len(C['numerators']);d=C['denominator']
D=[Counter()for j in range(ell+1)];D[0][0]=1
for x in C['numerators']:
 for j in range(ell-1,-1,-1):
    for s,z in D[j].items():
        if s+x<=d:D[j+1][s+x]+=z
A=[r[d]for r in D];P=n*n;values=[]
for N in range(n+P,n+P+ell):values.append((N,F(N-n,N)+sum(F(A[j],j*comb(N,j))for j in range(1,ell+1))))
res=recover_layer(values,n,ell);direct=sum(1 for m in range(1<<len(a))if m.bit_count()==ell and sum(x for i,x in enumerate(a)if m>>i&1)==T)
assert res==A[ell]==direct and determinant_mod(C) in {d,1000003-d}
print('full maximal toy:',n,'positive dimensions, all raw layer counts',A,';',len(values),'exact unit-padded weights interpolated back to',res,flush=True)

~~~~~~


<a id="item-b4ca2a994e41"></a>

### astra_max_plane/verify_regular_cycle_8.py

~~~~~~py
#!/usr/bin/env python3
from pathlib import Path
from collections import Counter
import json
def run():
 p=Path(__file__).parent/'certificate_examples'/'seven_round_j000_k0560.json';J=json.loads(p.read_text());assert J['k']==560 and J['m']==1452
 C=Counter()
 for z in J['planes']:
  a=z['normal'];a=tuple(a)+(2-sum(a),);v=z['mult'];assert len(a)==8 and max(a)<=1 and type(v)is int and v>0 and a not in C;C[a]=v
 assert sum(C.values())==1452 and all(C[a[1:]+a[:1]]==v for a,v in C.items())
 hit=[sum(v for a,v in C.items()if sum(a[j]for j in range(7)if S>>j&1)==1)for S in range(128)]
 assert hit==[0]+[560]*127
 print(f'7D regular C8: {len(C)} distinct normals, 1452 planes, 560 exactly on every nonzero native point; matched all 8-cyclic relabelings.')
if __name__=='__main__':run()

~~~~~~


<a id="item-20fb556c5c6d"></a>

### astra_max_plane/verify_sharp_cycle.py

~~~~~~py
"""Independent exact subset / rotation / equality / mixed-q checks. stdlib only."""
from fractions import Fraction as F
from itertools import combinations_with_replacement,permutations,combinations
from math import factorial
from random import Random
from collections import Counter
r=Random(4126297)
def hits(a,d):
 n=len(a);vals=[0]
 for x in a:vals += [z+x for z in vals]
 wt=sum(factorial(s.bit_count()-1)*factorial(n-s.bit_count()) for s,v in enumerate(vals) if s and v==d)
 return vals,wt
def eq(a,d):
 n=len(a);fr=[v for v in a if v%d];t=len(fr)
 if t==0:return max(a)<=d and sum(a)>=d
 if t<n:return t==2 and sum(fr)==(3-n)*d and all(v==d for v in a if not v%d)
 if n==1:return False
 if n==2:return sum(a)==d
 return all((d-2*v)%(2*d)==0 and d>=2*v for v in a) and sum((d-2*v)//(2*d) for v in a)<=n//2-1
cnt=ne=0;totalcir=perms=certs=0
def chk(a,d,deep=False):
 global cnt,ne,totalcir,perms,certs
 n=len(a);V,W=hits(a,d);t=sum(x%d!=0 for x in a);cap=(2*n-t)*factorial(n-1);assert 2*W<=cap and ((2*W==cap)==eq(a,d)),(a,d,2*W,cap,eq(a,d));cnt+=1;ne+=2*W==cap
 if not deep:return
 goods={};nobj=0
 for s,v in enumerate(V):
  if not s or v!=d:continue
  S=tuple(i for i in range(n) if s>>i&1);C=tuple(i for i in range(n) if not s>>i&1)
  for rr in permutations(S[1:]):
   circ=(S[0],)+rr;k=len(circ);H=[0]
   for i in circ[:-1]:H.append(H[-1]+a[i])
   for tail in permutations(C):
    totalcir+=1;nobj+=1;ns=0;fs=0
    for j in range(k):
     word=circ[j:]+circ[:j]+tail;z=0;out=None
     for h,i in enumerate(word):
      z+=a[i]
      if z>0 and z%d==0:out=(h+1,z);break
     good=out==(k,d)
     others=[i for i in range(k) if (H[i]-H[j])%d==0]
     expect=j==min(i for i in others if H[i]==max(H[l] for l in others))
     assert good==expect
     if good:
      assert word not in goods;goods[word]=k;ns+=1;fs+=1 if a[word[0]]%d else 2
    assert ns==len(set(x%d for x in H)) and fs>=2
 assert nobj==W
 for p in permutations(range(n)):
  perms+=1;z=0;first=None
  for j in range(n):
   z+=a[p[j]]
   if z>0 and z%d==0:first=(j+1,z);break
  assert (first is not None and first[1]==d)==(p in goods)
  if p in goods:assert goods[p]==first[0]
 rates=[1]*n
 for e in range(2,d+1):
  if d%e:continue
  out=[i for i,x in enumerate(a) if x%e]
  q=min((m.bit_count() for m in range(1,1<<len(out)) if sum(a[j] for k,j in enumerate(out) if m>>k&1)%e==0),default=n+1)
  if not out:continue
  for i in out:rates[i]=max(rates[i],q)
  certs+=1;assert W<=factorial(n-1)*(n-len(out)+F(len(out),q))
 assert W<=factorial(n-1)*sum(F(1,h) for h in rates)
for d in [2,3,4,5,6]:
 for n in range(1,7):
  A=sorted(set([-2*d,-d,0,d,2*d,-1,1,d-1,d+1,2,d//2]))
  for a in combinations_with_replacement(A,n):chk(a,d)
for a,d in [((1,1,1,1,1,1),2),((-1,1,1,1,1,1),2),((2,2,2,-1,1,2),2),((1,-1,4,4),4),((2,2,3,3),6),((1,5,-5,6,6,-7,0),6)]:chk(a,d,True)
for n in range(1,8):
 for _ in range(38):
  d=r.choice([2,3,4,5,6,10,12,15]);a=tuple(r.randint(-d,2*d) for i in range(n));chk(a,d,True)
print('PASS exact normals',cnt,'equality',ne,'disjoint cycle-tail objects',totalcir,'entire permutations',perms,'subgroup certificates',certs)

~~~~~~


<a id="item-d71b54b005ac"></a>

### astra_max_plane/verify_sharp_fractional.py

~~~~~~py
"""Independent direct finite checks for the contraction and sharp fractional formula. No numerical tolerance, and not used as a premise in the proof."""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations,product
from math import factorial
from pathlib import Path
import csv,random
D=Path(__file__).resolve().parent
@cache
def L(n,q):return Q(factorial(q-1)*factorial(n-q),factorial(n))
@cache
def weight(d):
 n=len(d)-1;assert sum(d)==2;return sum((L(n,q) for q in range(1,n+1) for I in combinations(d[:-1],q) if sum(I)==1),Q(0))
def W(p):return Q(p,p+3)+Q(3*((p+2)**2//4)-int(p%4==2),(p+1)*(p+2)*(p+3))
def BB(p,t,j,l):
 if not 0<=l<=p:return Q(0)
 return Q(factorial(l+j-1)*factorial(p-l+t-j-1)*factorial(p),factorial(l)*factorial(p-l)*factorial(p+t-2))
def main():
 rng=random.Random(7361);con_count=eval_count=0
 for n in range(3,10):
  for it in range(100):
   den=rng.randrange(1,6);v=tuple(Q(rng.randrange(-4,7),den) for _ in range(n));d=tuple(sorted(v+(Q(2)-sum(v),)));w=weight(d)
   for j in range(n+1):
    tot=Q(0)
    for i in range(n+1):
     if i!=j:tot+=weight(tuple(sorted([x for k,x in enumerate(d) if k not in (i,j)]+[d[i]+d[j]])))
    assert tot==n*w-(d[j]==1),(d,j,w,tot);con_count+=1
   if sum(x.denominator>1 for x in d)>=4:assert w<=W(n-3);eval_count+=1
 for p in range(1,18):
  for t in range(4,11):
   for j in range(2,t-1):
    for l in range(p+1):
     assert BB(p,t,j,l)==Q(l+j-1,p+t-2)*BB(p-1,t,j,l-1)+Q(p-l+t-j-1,p+t-2)*BB(p-1,t,j,l)
 for n,table in [(6,D/'orbits_n6.csv'),(7,D/'seven_augmented_orbits.tsv')]:
  counter=Counter()
  for row in csv.DictReader(table.open(),delimiter=',' if n==6 else '\t'):
   if n==6:
    dn=int(row['positive_denominator']);a=[Q(int(x),dn) for x in row['sorted_numerators'].split()];d=tuple(sorted(a+[2-sum(a)]));w=Q(int(row['weight_num']),int(row['weight_den']));sz=int(row['labeled_orbit_size'])
   else:
    dn=int(row['denominator']);d=tuple(Q(int(x),dn) for x in row['sorted_augmented_numerators'].split());w=Q(int(row['weight_times_5040']),5040);sz=int(row['labeled_size'])
   if dn==1:continue
   assert w<=W(n-3)
   if w==W(n-3):
    assert sum(z.denominator==2 for z in d)==4 and d.count(1)==n-3;counter[d]+=sz
  print('n',n,'max fractional weight',W(n-3),'augmented normal classes',len(counter),'labelled',sum(counter.values()))
 print('exact contraction equalities',con_count,'direct fractional weights',eval_count,'recurrence checks PASS')
if __name__=='__main__':main()

~~~~~~


<a id="item-80d0a1c327d6"></a>

### astra_max_plane/verify_sharp_white_order.py

~~~~~~py
"""Exact full red quotient algebra, no inverse local variables. The two systems
are equal at the single white through m-2; at degree ma+a-1 they differ by 1."""
from verify_guardo_first_jumps import graph
for m in (3,4,5,6):
 a=m;D=a*m+a-1;z0=graph(a,a,m,D);z1=graph(a,m-1,m,D)
 assert (z0,z1)==(m,m-1)
 print('m,a,D',m,a,D,'raw Hasse',z0,z1,flush=True)

~~~~~~


<a id="item-119e64c853c6"></a>

### astra_max_plane/verify_ternary_plane.py

~~~~~~py
"""Original-plane exact jets over Z[w], w^2+w+1=0; verifies all positive
algebraic blocks and the integer-envelope identity independently by dynamic programming."""
import sympy as s
from itertools import product,combinations
from math import comb
from fractions import Fraction as F
from math import ceil
x,y,z,w,t=s.symbols('x y z w t')
e1=x+y+z;e2=x*y+x*z+y*z;e3=x*y*z
Q=-e1**5+6*e1**3*e2-9*e1**2*e3-6*e1*e2**2+9*e2*e3
D1=e1**4-5*e1**2*e2+3*e2**2+6*e1*e3;D2=e1**4-3*e1**2*e2+3*e2**2
V=s.expand((3*D1**2+D2**2)/4)
R=(x-w*y)*(y-w*z)*(z-w*x)
H=s.prod(i**2+i*j+j**2 for i,j in combinations((x,y,z),2));L=e1
def con(eta):return (1+2*eta)*(x*x+y*y+z*z)+(eta-1)*e2
K=con(w)*con(w*w)
def c(eta,l):u,v,j=l;return (1+eta)*(u*u+v*v)+eta*u*v+(u+v)*j-j*j
W=[(1,0),(0,1),(-1,-1)]
def jets(expr,m=7):
 pp=s.Poly(expr.subs(z,1),x,y,w)
 ans={}
 for a,b in product(range(3),repeat=2):
  # chart z=1; compare local Hasse coefficients exactly in Z[w]
  for deg in range(m+1):
   nz=[]
   for i in range(deg+1):
    j=deg-i; h=[0,0]
    for (u,v,r),co in pp.terms():
     if u<i or v<j:continue
     value=co*comb(u,i)*comb(v,j);Z=W[((u-i)*a+(v-j)*b+r)%3]
     h[0]+=value*Z[0];h[1]+=value*Z[1]
    if any(h):nz.append(tuple(h))
   if nz:ans[a,b]=(deg,nz[0]);break
  assert (a,b) in ans
 return ans
def check(label,f,d,aa,bb):
 J=jets(f);A=sorted(v[0] for (i,j),v in J.items() if (i,j)!=(0,0) and len({i,j,0})==2);B=sorted(v[0] for (i,j),v in J.items()if len({i,j,0})==3)
 assert J[0,0][0]==0 and A[0]>=aa and B[0]>=bb and s.Poly(f,x,y,z).total_degree()==d
 print(label,'white',J[0,0][1],'A orders',A,'B orders',B)
 return J
g=s.Poly((-Q).subs({x:t,y:1,z:2}),t,modulus=5);T=s.Poly(t,t,modulus=5)
assert s.gcd(T**5-T,g).degree()==0
h=T
for i in range(5):h=(h**5)%g
assert h==T
assert s.factor(Q.subs({x:1,y:1}))==(4-z)*(z*z+z+1)**2 or s.expand(Q.subs({x:1,y:1})-(4-z)*(z*z+z+1)**2)==0
VV=s.Poly(V.subs({x:1+t,y:1-t}),t);assert s.expand(VV.nth(0)-(z*z-5*z+13)*(z*z+z+1)**3)==0
assert s.expand(VV.nth(2)-54*z*(z-1)*(z*z+z+1))==0
for label,expr,d,a,b in [('Q',Q,5,2,1),('H',H,6,2,3),('V',V,8,3,2),('K',K,4,1,2),('R',R,3,1,0),('L',L,1,0,1)]:check(label,expr,d,a,b)
C=[check('conic',c(eta,abc),2,0,0) for eta in [w,w*w] for abc in [(x,y,z),(y,z,x),(z,x,y)]]
for i,j in product(range(3),repeat=2):assert sum(cc[i,j][0] for cc in C)==(5 if len({i,j,0})==2 else 0)
gens=[(2,1,5),(2,3,6),(3,2,8),(1,2,4),(1,0,3),(0,1,1),(5,0,12),(1,1,4)]
cost={(0,0):0}
for n in range(1,101):
 for a in range(max(0,n-50),min(50,n)+1):
  b=n-a
  v=min(d+cost[(max(0,a-u),max(0,b-v))]for u,v,d in gens if min(a,u)+min(b,v)>0)
  ex=ceil(max(F(12*a+b,5),F(9*a+2*b,4),F(3*a+2*b,2)))+int(a%2 and b==3*(a//2)+1)
  assert v==ex,(a,b,v,ex)
  cost[a,b]=v
print('Frobenius irreducibility, diagonal octic jets and full integer-envelope DP 0..50:',len(cost),'PASS')

~~~~~~


<a id="item-676f630e5661"></a>

### astra_max_plane/verify_weight_hardness.py

~~~~~~py
from itertools import product
from fractions import Fraction as Q
from math import comb
from random import Random
from linear_threshold_decider import decide
def enc(v,cs):
 k=len(cs);a=[]
 for j in range(1,v+1):
  for truth in (0,1):
   a.append(10**(j-1)+sum(10**(v+k+s)*sum(1 for lit in C if abs(lit)==j and (lit>0)==truth) for s,C in enumerate(cs)))
 for s in range(k):
  for t in (1,2,3):a.append(10**(v+s)+t*10**(v+k+s))
 T=sum(10**i for i in range(v+k))+4*sum(10**i for i in range(v+k,v+2*k))
 return a,T
rs=Random(62109840);counts=checks=0
for v in (2,3,4):
 for k in (1,2,3):
  for z in range(4):
   cs=[[rs.choice([-1,1])*rs.randint(1,v) for j in range(rs.randint(1,3))] for s in range(k)]
   sat=sum(all(any(bool(bits[abs(x)-1])==(x>0) for x in C) for C in cs) for bits in product((0,1),repeat=v))
   a,T=enc(v,cs);m=len(a);p=2;n=m+p;ll=v+k;count=0
   vals=[0]*(1<<len(a))
   for i in range(1,len(vals)):
    f=i&-i;vals[i]=vals[i^f]+a[f.bit_length()-1]
    if vals[i]==T:assert i.bit_count()==ll;count+=1
   assert count==sat;counts+=1
   c=[Q(x,T) for x in a]+[Q(1)]*p
   for K in sorted({1,sat,sat+1}):
    R=Q(m)-Q(K,comb(n-1,ll-1));zz=decide(c,R)
    assert zz['near']==(sat>=K)
    if 'scaled_deficit' in zz:assert Q(zz['scaled_deficit'])==m-Q(sat,comb(n-1,ll-1))
    checks+=1
print(counts,'CNFs checked by assignment and original labelled subset masks;',checks,'exact rational threshold decisions checked')

~~~~~~


<a id="item-fcea5dc5ba6b"></a>

### astra_max_plane/verify_weight_recurrence.py

~~~~~~py
"""Direct rational validation of the unique-big-coefficient ballot recurrence and fourth-weight orbit classification."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement
from pathlib import Path
from collections import Counter
import csv,math
@lru_cache(None)
def phi(p,negative):
    t=sum(negative)-p;m=p+len(negative);assert t>=0
    if not t:return Q(1,p+1)
    z=(m+1)*phi(p+1,negative)
    for a,c in Counter(negative).items():
        if a<t:
            x=list(negative);x.remove(a)
            z-=c*phi(p+1,tuple(x))
    return z/(p+1)
def direct(p,ng):
    a=[1]*p+[-x for x in ng];m=len(a);w=Q()
    for s in range(1<<m):
        if sum(v for i,v in enumerate(a) if s>>i&1)==1:
            k=s.bit_count();w+=Q(1,k*math.comb(m,k))
    return 1-w
def main():
    cnt=0
    for p in range(1,6):
        for q in range(1,5):
            for a in combinations_with_replacement(range(1,6),q):
                if sum(a)<p:continue
                assert phi(p,a)==direct(p,a)
                cnt+=1
    orbit=0
    for row in csv.DictReader(Path(__file__).with_name('orbits_n6.csv').open()):
        b=int(row['positive_denominator']);nums=list(map(int,row['sorted_numerators'].split()));w=Q(int(row['weight_num']),int(row['weight_den']))
        if b!=1:continue
        d=nums+[2-sum(nums)];big=[x for x in d if x>1]
        if len(big)==1:
            a=tuple(sorted(-x for x in d if x<0));p=sum(x==1 for x in d)
            assert 1-w==phi(p,a);orbit+=1
        if w==Q(3,4):
            assert big==[2] and d.count(1)==3 and all(x>=-2 for x in d)
    print(f'{cnt} arbitrary integer walks and {orbit} maximal six-dimensional orbit representatives checked exactly.')
if __name__=='__main__':main()

~~~~~~


<a id="item-7a9b4c06cc17"></a>

### astra_max_plane/verify_weighted_punctured.py

~~~~~~py
#!/usr/bin/env python3
"""Exact direct rank (sympy for small parameters), actual native eleven traces plus costs."""
from itertools import combinations,product
from fractions import Fraction as F
from math import comb,ceil
from collections import deque
from sympy import Matrix, ZZ
from sympy.polys.matrices import DomainMatrix as DM
from pathlib import Path
import sys,json

def optical(a,b):
 T=max(F(4*a+b,3),F(6*a+3*b,5),F(2*a+3*b,3));H=max(F(4*a,3)+F(b,2),F(2*a+3*b,3))
 hole=(a>=1 and (a-1)%3==0 and 4*((a-1)//3)+1==b)
 return ceil(T),ceil(T)+int(hole),ceil(H)+int(hole)

def mono(deg,q):
 if q==1:yield(deg,);return
 for j in range(deg+1):
  for a in mono(deg-j,q-1):yield(j,)+a

def algebra(a,b,D):
 if D<0:return False,False
 X=[u for u in mono(D,4) if max(u)<=D-a];rows=[]
 if not X:return False,False
 signed=[(-1,1,1),(1,-1,1),(1,1,-1)]
 for pt in signed:
  for s in range(b):
   for t in mono(s,3):
    row=[]
    for u in X:
     x=1
     for j in range(3):
      if u[j]<t[j]:x=0;break
      x*=comb(u[j],t[j])*pt[j]**(u[j]-t[j])
     row.append(x)
    rows.append(row)
 o=[(-1)**sum(u[:3])for u in X]
 if not rows:return True,True
 A=DM.from_list(rows,ZZ).to_sparse();M=DM.from_list(rows+[o],ZZ).to_sparse()
 rank=A.rank();return rank<len(X),M.rank()>rank

def check_alg(mx):
 for a in range(mx+1):
  for b in range(mx+1):
   u,p,h=optical(a,b)
   for D in {u-1,u,p}:
    x,y=algebra(a,b,D);assert (x,y)==(D>=u,D>=p),(a,b,D,u,p,x,y)
 print('all non-symmetrized native four-homogeneous-coordinate Hasse matrices exact over QQ PASS through a,b=',mx,flush=True)

def forms():
 odds=[1,2,4,7]; ev=[3,5,6];rows=[]
 for s in odds+ev:
  x=tuple(s>>i&1 for i in range(3));z4=F(sum(x)-1,2);z=tuple(v-z4 for v in x)+(z4,);rows.append((x,z))
 C=[[int(z[i]==0)for x,z in rows]for i in range(4)]
 Hraw=[[int(x[i]==1)for x,z in rows]for i in range(3)]+[[int(x[i]+x[j]==1)for x,z in rows]for i,j in combinations(range(3),2)]
 for i,j in combinations(range(4),2):C.append(next(z for z in Hraw if z[i] and z[j]))
 C.append([int(sum(z[:3])==z[3]) for x,z in rows]);return C

def verify_h(N):
 C=forms()
 ex=N
 # Exact two-layer count via every distribution of H color total and odd degrees.
 # Small BFS already tests genuine nonuniform incidence near both chamber borders.
 seen={(0,)*7:0};q=deque([(0,)*7]);want={(a,b) for a in range(N+1) for b in range(N+1)}
 found={}
 while q:
  x=q.popleft();k=seen[x];a=min(x[:4]);b=min(x[4:])
  for i,j in list(want):
   if i<=a and j<=b:
    found[i,j]=k;want.remove((i,j))
  if not want:break
  for w in C:
   y=tuple(min(N,u+v) for u,v in zip(x,w))
   if y not in seen:seen[y]=k+1;q.append(y)
 assert all(c==optical(a,b)[2]for (a,b),c in found.items())
 print('native 11-plane BFS PASS 0<=a,b<=',N,'visited',len(seen),'states',flush=True)
 
def cert():
 data=json.loads((Path(__file__).parent/'certificate_examples/upper_first_n7_d2_k70.json').read_text())
 P=data['planes'];n=data['n'];d=data['d'];k=data['k']
 for v in range(1<<n):
  s=sum(p['multiplicity'] for p in P if sum(c for i,c in enumerate(p['c']) if v>>i&1)==p['b'])
  assert s==(k if v.bit_count()>=d else 0)
 assert sum(p['multiplicity']for p in P)==223;print('protected d=2 uniform n7 k70/223 separately verified all 128 vertices.')
if __name__=='__main__':cert();check_alg(int(sys.argv[1]) if len(sys.argv)>1 else 4);verify_h(int(sys.argv[2])if len(sys.argv)>2 else 4)

~~~~~~


<a id="item-7382ba5d1da5"></a>

### astra_max_plane/verify_weighted_secants.py

~~~~~~py
"""Independent plane/sheet/weighted-jet replay using the original five real signs.
No data files, rank search, numerical orientations, or root-selection assumptions.
"""
import sympy as sp
from itertools import product
x,y,z,t,c,v,h=sp.symbols('x y z t c v h')
O=sp.ones(4)-2*sp.eye(4)
same=sp.Matrix([x,y,y,z]);p,q,qq,u=O*same
assert q==qq
def coord(e):
 return [sp.expand(a) for a in e]
sg=lambda a,b: a==b or a==-b
E=[sp.Matrix([1,1,-1,-1]),sp.Matrix([1,-1,1,-1]),sp.Matrix([1,-1,-1,1])]
actual=set()
for vv in product([1,-1], repeat=4):
 if vv[0]==1 and vv.count(-1)==2:
  new=O*sp.Matrix(vv);actual.add(tuple(new/new[0]))
assert {tuple(a)for a in E}==actual
M=sp.Matrix([-1,0,0,1]);assert sp.Matrix.hstack(M,*E[:2]).rank()==2
uu=-t+c*t**2
original=O.inv()*sp.Matrix([t,1,1,uu])
assert original[1]==original[2] and sp.factor(original[1])==c*t**2/4
inv=sp.diag(1/t,1,1,1/uu)*sp.ones(4,1)*uu
assert all(sp.limit(vv,t,0)==w for vv,w in zip(inv,M))
# Direct exponent comparison on homogeneous monomials for nonuniform examples,
# including a case where the extracted u power is negative.
for d,a,b in [(5,3,2),(8,2,3),(11,6,7),(9,4,5),(10,3,3)]:
 for i,j,k in product(range(d+1),repeat=3):
  l=d-i-j-k
  if not (0<=l<=d-a and 0<=i<=d-b and max(j,k)<=d-a):continue
  # Ssharp((u/t),u,u,1) / ((u/t)^(d-b) u^(d-2a)):
  a_t=-(d-b-i)+(d-b);a_u=d-b-i+d-a-j+d-a-k-(d-b)-(d-2*a)
  assert a_t==i and a_u==l
A,B,C=x+y,x+z,y+z
for P in ((-1,1,1),(1,-1,1),(1,1,-1)):
 assert sum(bool(f.subs(dict(zip((x,y,z),P)))) for f in (A,B,C))==1
S,T,U=sp.symbols('S T U')
forms=[S+T-4*U,3*S-2*T-2*U,S+U-4*T]
Am,Bm={S:1,T:1,U:sp.Rational(1,2)},{S:1,T:sp.Rational(1,2),U:1}
for eq,pt,L in [((S+T)*U-S*T,Am,forms[0]),((S+U)*T-S*U,Bm,forms[2])]:
 assert eq.subs(pt)==0
 tangent=sum(eq.diff(i).subs(pt)*i for i in [S,T,U]);assert sp.expand(-2*tangent-L)==0
assert forms[1].subs(Am)==forms[1].subs(Bm)==0 and sp.Matrix([[l.coeff(i)for i in (S,T,U)]for l in forms]).det()!=0
pull={S:1/A,T:1/B,U:1/C}
LA,L0,LB=[l.subs(pull)for l in forms];H=LA*LB/L0**2;G=x*y*A**5*B**7*C**7*L0**4
N=lambda F:sp.diff(F,x)-2*sp.diff(F,z)
# Verify the derivative comes from the full five-variable symmetric polynomial,
# by differentiating elementary symmetric generators separately.
from itertools import combinations
e=sp.symbols('e0:5')
for j in range(1,6):
 ee=sum(sp.prod(a)for a in combinations(e,j));PP=ee.subs(dict(zip(e,[x,x,y,y,z])))
 assert sp.expand(N(PP).subs(z,x))==0
at=lambda F:sp.factor(F.subs({x:1,z:1,y:v}))
assert sp.factor(at(H)-5/v+1)==0 and sp.factor(at(G)-128*v**5*(v+1)**8)==0
at_h=lambda F:sp.factor(at(F).subs(v,5/(h+1)))
ng,nh=at_h(N(G)/G),at_h(N(H)); assert ng.subs(h,0)==-sp.Rational(2,3)
assert nh.subs(h,0)==0 and sp.limit(nh/h,h,0)==-sp.Rational(1,12)
identity=sp.apart(-ng/nh,h)
assert sp.residue(identity,h,0)==-8
print('inverse secant point, both weighted tangents, macro axes and conductor passed')
print('N log(g) =',ng,'; N h =',nh,'; required log derivative / r =',identity)
for m in range(25):
 for r in range(1,9):
  alive=[(i,m-i-l,l)for i in range(m+1)for l in range(m+1-i)if m+i-l>=4*r and m+l-i>=4*r]
  assert bool(alive)==(m>=4*r) and (m!=4*r or all(i==l for i,j,l in alive))
print('all 200 dual weighted monomial cones verified; finite uniform equality impossible')

extra=at_h(N(B*C*L0)/(B*C*L0));assert sp.factor(extra-3*h*(h+1)/(2*(h+6)))==0
print("additional mixed parity coefficient:",extra,"; at critical place:",extra.subs(h,0))

~~~~~~


<a id="item-63f97b225cc1"></a>

### astra_max_plane/verify_white_residue_weights.py

~~~~~~py
"""Direct residue sum on literal words (not just equality of ranks), including
Hasse order >= characteristic. Missing Jacobian provides a negative control.
"""
import itertools,random,numpy as np,math
import verify_guardo_first_jumps as g
import verify_guardo_multipuncture as h
import verify_white_jet_dual as w
rng=random.Random(9122)
def jac(r,fs,x):
 J=[]
 for lines in fs:
  vals=[r.lin(x,l) for l in lines]
  J.append([sum((int(l[j])*r.prod(vals[:i]+vals[i+1:]) for i,l in enumerate(lines)),r.const(0))%w.p for j in range(r.n)])
 d=r.const(0)
 for perm in itertools.permutations(range(r.n)):
  sg=(-1)**sum(perm[i]>perm[j] for i in range(r.n) for j in range(i+1,r.n));d=(d+sg*r.prod([J[i][j] for i,j in enumerate(perm)]))%w.p
 return d
def recip(r,v):
 c=pow(int(v[0]),-1,w.p);a=r.const(c)
 for i in range(r.m):a=r.mul(a,2*r.one-r.mul(v,a))%w.p
 assert np.array_equal(r.mul(v,a),r.one);return a
def verify(p,axes,m):
 g.P=h.P=w.p=p
 fs,X=w.sample(axes);r=w.Ring(len(axes),m);xs=[r.inverse(fs,P) for P in X];maxd=sum(axes)-len(axes)-1+max(axes)*(m-1)
 ts=[r.cachemon(x,maxd+1) for x in xs];J=[recip(r,jac(r,fs,x)) for x in xs];neg=0;num=0
 for D in range(maxd+2):
  A=r.rows(axes,D,ts);bases=w.basis(len(axes),D)
  for _ in range(3):
   cs=[rng.randrange(p) for ex in bases];u=[sum((c*t[e] for c,e in zip(cs,bases)),r.const(0))%p for t in ts]
   raw=A.astype('int64')@np.concatenate(u)%p;v=np.concatenate([r.mul(a,b) for a,b in zip(u,J)]);checked=A.astype('int64')@v%p
   assert not np.any(checked),(p,axes,m,D);neg+=int(np.any(raw));num+=1
 print('F',p,'axes',axes,'m',m,'raw words',num,'without J failed',neg,flush=True)
 return num,neg
if __name__=='__main__':
 vals=[verify(*a) for a in [(2,(2,2),4),(3,(2,2),4),(5,(2,3),4),(7,(2,2,2),3),(1009,(3,4),3),(1009,(2,2,3),3)]]
 print('PASS',tuple(map(sum,zip(*vals))),'actual field-dependent residue checks / negative-control failures',flush=True)

~~~~~~


<a id="item-92852b20b489"></a>

### astra_max_plane/verify_zero_return.py

~~~~~~py
from zero_return_kernel import weight
from fractions import Fraction as F
from math import factorial,comb
from random import Random
from itertools import combinations,product
def raw(c):
 n=len(c);D=len(c[0]);tup=(F(1),)+(F(0),)*(D-1);res=F(0)
 dp=[(F(0),)*D]*(1<<n)
 for s in range(1,1<<n):
  b=s&-s;dp[s]=tuple(i+j for i,j in zip(dp[s^b],c[b.bit_length()-1]))
  if dp[s]==tup:h=s.bit_count();res+=F(1,h*comb(n,h))
 return res
rng=Random(33627013);V=0
for D in [1,2,3]:
 for n in range(1,11):
  for z in range(40):
   c=[(F(rng.choice([-2,-1,0,1,1,2,3]),rng.choice([1,1,1,2,3])),)+tuple(F(0) if rng.randrange(3) else F(rng.choice([-2,-1,1,2]),rng.choice([1,2]))for j in range(D-1))for i in range(n)]
   ret=weight(c);assert F(ret['weight'])==raw(c),(c,ret);V+=1
print(V,'exact scalar, quadratic-basis and cubic-basis cube evaluations versus raw labelled subsets',flush=True)
C=0
def enc(v,cs):
 k=len(cs);a=[]
 for j in range(1,v+1):
  for truth in (0,1):
   a.append(10**(j-1)+sum(10**(v+k+s)*sum(1 for lit in cl if abs(lit)==j and (lit>0)==truth)for s,cl in enumerate(cs)))
 for s in range(k):
  for t in (1,2,3):a.append(10**(v+s)+t*10**(v+k+s))
 T=sum(10**i for i in range(v+k))+4*sum(10**i for i in range(v+k,v+2*k));return a,T
for v in (2,3):
 for k in (1,2):
  for z in range(5):
   cs=[[rng.choice([-1,1])*rng.randint(1,v) for j in range(rng.randint(1,3))]for s in range(k)]
   sat=sum(all(any(bool(bits[abs(j)-1])==(j>0)for j in cl)for cl in cs)for bits in product((0,1),repeat=v))
   a,T=enc(v,cs);m=len(a);ell=v+k;P=2;S=sum(a);K=S+1;t=K+S;a.extend([K+T,K+S-T]);D=2*P+2;B=1+D*t
   for split in (False,True):
    W=10*(1+2*B+2*P+D*sum(a))+10
    core=[B,B] if not split else [F(2*W+1,2),B-F(2*W+1,2),F(4*W+1,2),B-F(4*W+1,2)]
    aug=[F(1)]*P+[-P]+[-D*j for j in a]+core
    assert sum(aug)==2
    n=len(aug)-1;s=int(split)
    want=P+2*sat*(F(1,comb(n-1,ell+1+s))+F(1,comb(n-1,m-ell+1+s)))
    # Sparse subset loss dictionary, no numeric-size loop; cap is enormous here but test cases small.
    out=weight([[x]for x in aug[:-1]]);assert n*F(out['weight'])==want,(aug,want,out)
    if v==2 and k==1:assert n*raw([(F(x),)for x in aug[:-1]])==want
    C+=1
print(C,'equal-two-big/four-half CNF reductions checked with independent zero-return DP; smallest also direct complete cube',flush=True)

~~~~~~


<a id="item-d5644e7c4119"></a>

### astra_max_plane/zero_return_kernel.py

~~~~~~py
#!/usr/bin/env python3
"""Exact zero-return kernel for rational-coordinate vectors over a known Q-independent real basis (1,theta_1,...).
Input JSON { "coefficients": [[rational,...],...], "max_loss": integer (optional), "profile_only": bool (optional) }.
Example basis (1,sqrt(5)); real/cyclotomic independence must be known by caller. No numerical algebraic sign evaluation.
The max_loss parameter is a resource guard, never an infeasibility certificate."""
from fractions import Fraction as F
from math import comb,factorial
from collections import Counter
import json,sys

def weight(rows,profile_only=False,max_loss=None):
 c=[tuple(map(F,r)) for r in rows]
 if not c or not len(c[0]) or any(len(r)!=len(c[0]) for r in c):raise ValueError('positive dimension and common nonempty coefficient basis required')
 n=len(c);D=len(c[0]);omit=tuple(F(2*(j==0))-sum(x[j] for x in c) for j in range(D));d=c+[omit]
 def integer(v):return not any(v[1:]) and v[0].denominator==1
 e=[i for i,x in enumerate(d) if not integer(x) or x[0]>=2];k=len(e)
 if not k:return {'n':n,'exceptional':0,'weight':'1','reason':'augmented unit-weight criterion'}
 zeros=sum(not any(x) for x in d);p=sum(integer(x) and x[0]==1 for x in d);a=[-int(x[0]) for x in d if integer(x) and x[0]<0];N=n-zeros
 if N<1:return {'n':n,'weight':'0','reason':'empty trace'}
 prev=0;cur=[F(0)]*D;ret=[];H=[0]*k
 for it in range(1<<k):
  g=it^(it>>1)
  if it:
   diff=g^prev;j=diff.bit_length()-1;v=d[e[j]];sgn=1 if g&diff else -1
   for h in range(D):cur[h]+=sgn*v[h]
  prev=g
  if integer(cur):
   s=int(cur[0]);ret.append((g,g.bit_count(),s))
   if s>0:
    for j in range(k):
     if not g>>j&1:H[j]=max(H[j],s)
 z=min(range(k),key=H.__getitem__);cap=max(-1,min(sum(a),p+H[z]-1));base={'n':n,'active_chart_n':N,'exceptional':k,'omitted_augmented_index':e[z],'best_return_height':H[z],'negative_loss_cap':cap}
 if profile_only:return base
 if cap<0:return dict(base,weight='0')
 if max_loss is not None and cap>max_loss:raise ValueError(f'finite loss budget {cap} exceeds the requested resource guard {max_loss}; no mathematical decision made')
 dp=[Counter() for _ in range(len(a)+1)];dp[0][0]=1;used=0
 for v in a:
  if v>cap:continue
  for j in range(used,-1,-1):
   for s,ct in dp[j].items():
    if s+v<=cap:dp[j+1][s+v]+=ct
  used+=1
 fac=[1]
 for j in range(1,N+1):fac.append(j*fac[-1])
 W=[0]+[fac[j-1]*fac[N-j] for j in range(1,N+1)];num=0
 for mask,l,s0 in ret:
  if mask>>z&1:continue
  for j in range(used+1):
   for loss,ct in dp[j].items():
    units=1-s0+loss
    if 0<=units<=p:num+=ct*comb(p,units)*W[l+j+units]
 return dict(base,weight=str(F(num,fac[N])),returning_subsets_in_chart=sum(not(m>>z&1)for m,_,_ in ret))
if __name__=='__main__':
 a=json.loads(sys.argv[1])if len(sys.argv)>1 else json.load(sys.stdin);print(json.dumps(weight(a['coefficients'],a.get('profile_only',False),a.get('max_loss')),indent=2))

~~~~~~
