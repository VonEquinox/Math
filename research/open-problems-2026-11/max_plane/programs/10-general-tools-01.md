# 补充方法和独立实验：可复现源码

每个原文件有独立锚点与路径；可用仓库内的 <code>restore.py</code> 生成原生可执行目录。


<a id="item-3b40c4f166b6"></a>

### astra_max_plane/affine_flat_spectrum.cpp

~~~~~~cpp
// Exhaust all origin-avoiding Boolean affine traces by one-dimensional quotient directions.
// n<=6, unsigned bit m denotes original vertex of integer mask m (zero flagged and removed).
// 0/1 affine-coordinate minors of order <=7 have Hadamard bound 7^(7/2)<65521,
// so rank over this prime equals real rank on every point subset, including the origin.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;constexpr int P=65521;int inv[P],n,N;using V=array<unsigned short,7>;V pts[64];
int pop(U a){return __builtin_popcountll(a);}int ix(U a){return __builtin_ctzll(a);}
struct B{V a[7]{};void norm(V&v,int j){int z=inv[v[j]];for(int k=j;k<=n;k++)v[k]=(uint64_t(v[k])*z)%P;}
 V red(V v){for(int j=0;j<=n;j++)if(v[j]&&a[j][j]){unsigned z=v[j];for(int k=j;k<=n;k++)v[k]=(v[k]+U(P-z)*a[j][k])%P;}return v;}
 void add(V v){v=red(v);for(int j=0;j<=n;j++)if(v[j]){norm(v,j);a[j]=v;break;}}};
int main(int ac,char**av){if(ac<3)return 2;n=atoi(av[1]);if(n<2||n>6)return 2;int mx=atoi(av[2]);N=1<<n;inv[1]=1;for(int i=2;i<P;i++)inv[i]=P-int(U(P/i)*inv[P%i]%P);
 for(int m=0;m<N;m++){for(int i=0;i<n;i++)pts[m][i]=m>>i&1;pts[m][n]=1;}int fac[8]={1},wt[64]{};for(int k=1;k<=n;k++)fac[k]=fac[k-1]*k;for(int j=1;j<N;j++){int k=pop(j);wt[j]=fac[k-1]*fac[n-k];}
 unordered_set<U>S{0};for(int h=1;h<=mx;h++){
  unordered_set<U>T;for(U m:S){B b;for(U v=m;v;v&=v-1)b.add(pts[ix(v)]);map<V,U>bucket;
   for(int j=0;j<N;j++)if(!(m>>j&1)){V r=b.red(pts[j]);int p=0;while(p<=n&&!r[p])++p;assert(p<=n);b.norm(r,p);bucket[r]|=U(1)<<j;}
   for(auto&[v,k]:bucket)if((k&1)==0)T.insert(m|k);
  }S.swap(T);map<int,int> bestp;map<pair<int,int>,int> freqp;U topbit=U(1)<<(N-1);for(int i=0;i<n;i++)topbit|=U(1)<<(1<<i);map<int,long long,greater<int>>freq;map<int,U,greater<int>>sample;
  for(U m:S){int w=0;for(U x=m;x;x&=x-1)w+=wt[ix(x)];freq[w]++;if(ac>3)freqp[{pop(m&topbit),w}]++;sample.emplace(w,m);bestp[pop(m&topbit)]=max(bestp[pop(m&topbit)],w);}
  cout<<"n "<<n<<" rank "<<h<<" traces "<<S.size()<<" top (numerators over "<<fac[n]<<")";int k=0;for(auto&[w,c]:freq){cout<<" ["<<w<<":"<<c<<":"<<sample[w]<<"]";if(++k==8)break;}cout<<" ; by singleton count";for(auto [key,v]:bestp)cout<<" ["<<key<<":"<<v<<"]";cout<<endl;if(ac>3)for(auto [pw,c]:freqp)cout<<"CELL "<<n<<" "<<h<<" "<<pw.first<<" "<<pw.second<<" "<<c<<endl;
 }}

~~~~~~


<a id="item-e4acfd6645ac"></a>

### astra_max_plane/basis_crosscheck.cpp

~~~~~~cpp
// Independent finite audit: enumerate ordered binary bases up to coordinate permutation,
// not bounded normal vectors. Rational normals from exact signed maximal minors.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <fstream>
#include <map>
#include <numeric>
#include <set>
#include <vector>
using namespace std;
int n,max_abs_det=0,F[8],minorv[7][128];long long num_basis=0;vector<int> subsets[8];set<array<int,7>> normals;
void add_row(const int depth,const int min_weight,const array<int,6>& colprefix){
 const int next=depth+1;
 for(int x=1;x<(1<<n);++x){
  int wt=__builtin_popcount(x);if(wt<min_weight)continue;
  // Identical prefixes form a contiguous block; in that block sort the new bits 0<=1.
  bool canonical=true;for(int j=1;j<n;++j)if(colprefix[j-1]==colprefix[j]&&((x>>(j-1))&1)>((x>>j)&1))canonical=false;
  if(!canonical)continue;
  int extended=x|(1<<n);bool independent=false;
  for(int sm:subsets[next]){
   int val=0,sgn=(next%2?1:-1);
   for(int s=sm;s;s&=s-1){int b=s&-s;if(extended&b)val+=sgn*minorv[depth][sm^b];sgn=-sgn;}
   minorv[next][sm]=val;if(!(sm&(1<<n))&&val)independent=true;
  }
  // If the first d original (not augmented) rows are dependent they cannot extend to a basis.
  if(!independent)continue;
  if(next<n){array<int,6> cp{};for(int j=0;j<n;++j)cp[j]=2*colprefix[j]+((x>>j)&1);add_row(next,wt,cp);}
  else{
   ++num_basis;max_abs_det=max(max_abs_det,abs(minorv[n][(1<<n)-1]));array<int,7> key{};int g=0;
   for(int j=0;j<=n;++j){key[j]=(j%2?-1:1)*minorv[n][((1<<(n+1))-1)^(1<<j)];g=gcd(g,key[j]);}
   key[n]=-key[n];if(key[n]<0)g=-g;
   for(int j=0;j<=n;++j)key[j]/=g;
   assert(key[n]>0);for(int i=1;i<n;++i)for(int j=i;j>0&&key[j]<key[j-1];--j)swap(key[j],key[j-1]);normals.insert(key);
  }
 }
}
int main(int argc,char**argv){
 if(argc!=2&&argc!=3)return 1;
 n=stoi(argv[1]);if(n<2||n>6)return 1;
 ofstream out;if(argc==3)out.open(argv[2]);
 F[0]=1;for(int i=1;i<=7;++i)F[i]=F[i-1]*i;
 for(int z=0;z<(1<<(n+1));++z)subsets[__builtin_popcount(z)].push_back(z);
 minorv[0][0]=1;array<int,6> none{};add_row(0,1,none);
 map<int,long long> hist;long long total=0;for(auto a:normals){
  if(out.is_open()){out<<a[n];for(int j=0;j<n;++j)out<<" "<<a[j];out<<"\n";}
  int orbit=F[n];for(int j=0,i=0;i<n;i=j){for(j=i+1;j<n&&a[i]==a[j];++j){}orbit/=F[j-i];}
  int w=0;for(int x=1;x<(1<<n);++x){int val=0;for(int j=0;j<n;++j)if(x&(1<<j))val+=a[j];if(val==a[n]){int s=__builtin_popcount(x);w+=F[s-1]*F[n-s];}}
  hist[w]+=orbit;total+=orbit;
 }
 cout<<"n="<<n<<" max_det="<<max_abs_det<<" weight-sorted basis-orbits="<<num_basis<<" hyperplane orbits="<<normals.size()<<" labeled="<<total<<" unit="<<hist[F[n]]<<" target="<<hist[F[n]-F[n]/(n-1)]<<"\n  histogram:";for(auto [v,k]:hist)if(k)cout<<' '<<v<<':'<<k;cout<<'\n';
}

~~~~~~


<a id="item-062767dfb92d"></a>

### astra_max_plane/capped_seven_certificate.py

~~~~~~py
"""Construct and verify the primitive, fully exact degree 13, coordinate degree 7, sevenfold cube certificate.
No mod-prime or numerical inference. The final check expands ordinary polynomials and Taylor coefficients.
"""
from collections import defaultdict
from itertools import product, permutations
from math import comb, lcm, gcd, prod
from functools import reduce
from pathlib import Path
import sys,json
import sympy as sp
from toric_capped_three import capA

def build(k=7):
 A=capA(k);m=8;ex=[(i,j,h) for h in range(m//3+1) for j in range((m-3*h)//2+1) for i in range(m-3*h-2*j) if 0<=i<m-3*h-2*j];V=[]
 for v in A:
  w=(sum(v),sum(v[i]*v[j] for i in range(3) for j in range(i)),prod(v));V.append([w[0]**i*w[1]**j*w[2]**h for i,j,h in ex]);
 K=sp.Matrix(V).T.nullspace();assert len(A)==31 and len(K)==1 and K[0][0]
 Lam=[e/len(set(permutations(v))) for v,e in zip(A,K[0])];D=lcm(*(int(q.q) for q in Lam));vals=[int(D*q)*(-1)**sum(v) for q,v in zip(Lam,A)];g=reduce(gcd,vals);vals=[q//g for q in vals]
 if vals[0]<0:vals=[-v for v in vals]
 return [[sorted([(v[(j+1)%3]+v[(j+2)%3])//2 for j in range(3)]),c] for v,c in zip(A,vals) if c]

def check(L,k=7):
 raw=defaultdict(int);ds=[0,0,0]
 for b,c in L:
  for a in set(permutations(b)):
   for w in product(*(range(k-x+1) for x in a)):
    t=tuple(x+y for x,y in zip(a,w));raw[t]+=c*(-1)**sum(w)*prod(comb(k-x,y) for x,y in zip(a,w))
 raw={v:c for v,c in raw.items() if c};D=max(map(sum,raw));ds=[max(t[i] for t in raw) for i in range(3)];assert (D,ds)==(13,[7]*3);assert raw[(0,0,0)]!=0
 for b in product(range(2),repeat=3):
  if not any(b):continue
  vals={}
  for a in product(range(k+1),repeat=3):
   if sum(a)>k:continue
   v=sum(c*prod(comb(x,h) if u or x==h else 0 for x,h,u in zip(t,a,b)) for t,c in raw.items() if all(x>=h for x,h in zip(t,a)))
   if v:vals[a]=v
  assert vals and min(map(sum,vals))==k
 print('integer sevenfold: Bernstein orbits',len(L),'raw ordinary monomials',len(raw),'degrees',D,ds,'white',raw[0,0,0],'all 7 exact order 7')
 return raw
if __name__=='__main__':
 path=Path(__file__).parent/'certificate_examples'/'toric_capped_three_k7.json'
 if '--build' in sys.argv:
  L=build();raw=check(L);path.write_text(json.dumps({'k':7,'axis_cap':7,'terms_bernstein_orbits':L},separators=(',',':'))+'\n');print(L)
 else:raw=check(json.loads(path.read_text())['terms_bernstein_orbits'])
 if '--factor' in sys.argv:
  x=sp.symbols('x:3');f=sp.Poly.from_dict(raw,x).as_expr();print('factors',sp.factor(f),flush=True)

~~~~~~


<a id="item-8cce8e21933d"></a>

### astra_max_plane/center_lattice.py

~~~~~~py
from math import comb,prod,lcm
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form
from itertools import combinations
import sys

def mat(n,U):
 D=(1<<n)-1;A=[[t.bit_count() if t==s else 0 for s in range(1,D+1)]for t in range(1,D+1)]
 for a in range(1,D+1):
  for j in range(U,n):
   if not(a>>j&1):continue
   for h in range(2,a.bit_count()):
    for t,row in enumerate(A,1):
     s=t.bit_count();row.append(((-1)**(s-1))*((-1)**h*(comb(s-1,h) if s-1>=h else 0)-1)if t>>j&1 and t&a==t else 0)
 return Matrix(A)
if __name__=='__main__':
 for n in map(int,sys.argv[1:]):
  base=prod(i.bit_count() for i in range(1,1<<n));print('n',n,flush=True)
  for u in range(min(4,n)+1):
   A=mat(n,u);H=hermite_normal_form(A,D=base);idx=prod(H[i,i]for i in range(H.rows));print('good',u,'index',idx,'ratio to full',idx//lcm(*range(1,n+1)),flush=True)

~~~~~~


<a id="item-4319ade182b7"></a>

### astra_max_plane/centered_mod_nullity.py

~~~~~~py
"""Exact finite-field rank even if a few late columns are dependent. If a panel fails
no in-panel elimination has been committed to A, only row swaps. Complete its tail."""
import sys,time,numpy as np
from five_centered_even_blocks import make
from four_catalan_third import compact_full
def rank(A,p):
 m,n=A.shape;ok,j=compact_full(A,p)
 if ok:return n
 o=(j//96)*96;a=A[o:,o:].astype(np.int32);z=0
 for t in range(a.shape[1]):
  nz=np.flatnonzero(a[z:,t])
  if not len(nz):continue
  target=z+int(nz[0])
  if z!=target:a[[z,target]]=a[[target,z]]
  a[z,t:]=a[z,t:]*pow(int(a[z,t]),-1,p)%p
  a[z+1:,t:] = (a[z+1:,t:]-a[z+1:,t,None]*a[z,t:])%p;z+=1
  if z==len(a):break
 return o+z
def run(k,D,p,ds,per):
 t=time.monotonic();A=make(k,D,p,ds,per);n=A.shape[1];r=rank(A,p);print('full mod rank',r,'of',n,'kernel UPPER BOUND in Q',n-r,'sec',round(time.monotonic()-t,2),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))

~~~~~~


<a id="item-304f71d3207f"></a>

### astra_max_plane/centered_pencil_bound.py

~~~~~~py
"""If adding q arbitrary rows gives full rank at one prime, the true characteristic-zero
solution space has dimension at most q. Known rational pencil powers give a lower bound."""
import time,sys,numpy as np
from five_centered_even_blocks import make
from four_catalan_third import compact_full
def run(r,p,ns,per,q):
 k,D=20*r,39*r;t=time.monotonic();total=sum(count*max(0,k-1-((D-j)//2 if D%2==0 else (D-5+j)//2)) for j,count in ((2,10),(4,5)));a=make(k,D,p,ns,min(total,per))
 m,n=a.shape
 z=np.random.default_rng(371247).integers(0,p,(q,n),dtype=np.uint8)
 aa=np.empty((m+q,n),dtype=np.uint8);aa[:q]=z;aa[q:]=a;del a
 ok,j=compact_full(aa,p);print('pencil exponent',r,'q upper certificate',q,'succeeds',ok,'pivots',j,'columns',n,'seconds',round(time.monotonic()-t,2),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))

~~~~~~


<a id="item-1a037bd57333"></a>

### astra_max_plane/centered_split_exact.py

~~~~~~py
"""No direction evaluations. Exact coefficients in the 2+3 or 4+1 split symmetric ring.
For the first degree saving (k, 2k-1) only the 2+3 split and the one top layer remain.
"""
from math import gcd
from functools import reduce
from collections import defaultdict
import itertools,sys,time,json
from pathlib import Path
zero=(0,0,0,0)
def add(p,q,b=1):
 a=p.copy()
 for v,n in q.items():a[v]=a.get(v,0)+b*n
 return {v:n for v,n in a.items() if n}
def mul(p,q):
 a=defaultdict(int)
 for i,n in p.items():
  for j,m in q.items():a[tuple(v+w for v,w in zip(i,j))]+=n*m
 return {i:n for i,n in a.items()if n}
def mon(t):return {tuple(t):1}
def shift_int(p,a):return {t:v*a for t,v in p.items()}
def wtsh(weights,cap):
 if not weights:yield ();return
 for j in range(1+cap//weights[0]):
  for w in wtsh(weights[1:],cap-j*weights[0]):yield (j,)+w
def split(typ,k,theta):
 one=mon(zero);x,b,c,d=[mon(zero[:i]+(1,)+zero[i+1:])for i in range(4)]
 if typ==2:
  weights=(1,2,2,3);es=(add(add(b,c),mul(x,x),-1),add(add(d,mul(x,c)),mul(x,b),-1),add(mul(x,d),mul(b,c)),mul(b,d))
  rad=[one,shift_int(x,-4),shift_int(b,16)]
 else:
  weights=(1,2,3,4);es=(add(b,mul(x,x),-1),add(c,mul(x,b)),add(d,mul(x,c)),mul(x,d))
  rad=[one,shift_int(x,4),shift_int(b,16),shift_int(c,-64),shift_int(d,256)]
 # G=R^theta, R*G'=theta R'*G gives jG_j=Σ((theta+1)i-j)R_iG_{j-i}.
 h=[one]
 for j in range(1,k):
  v={}
  for i in range(1,min(j+1,len(rad))):v=add(v,mul(rad[i],h[j-i]),((theta+2)*i-2*j))
  assert all(t%(2*j)==0 for t in v.values())
  h.append({t:n//(2*j)for t,n in v.items()})
 return weights,es,h
def matrix(k,D):
 import sympy as sy
 even=D%2==0;cap=min(k-1,D//2 if even else (D-5)//2)
 sh=sorted(wtsh((2,3,4,5),cap),key=lambda a:(sum((i+2)*v for i,v in enumerate(a)),a))
 rows=[];model={}
 for typ in (2,4):
  cutoff=(D-typ)//2 if even else (D-5+typ)//2
  if cutoff>=k-1:continue
  weights,es,H=split(typ,k,-1 if even else 1)
  idx={}
  for deg in range(cutoff+1,k):
   for b in wtsh(weights,deg):
    if sum(i*j for i,j in zip(weights,b))==deg:idx[(deg,b)]=len(rows);rows.append((typ,deg,b))
  model[typ]=(es,H,idx,list(range(cutoff+1,k)))
 cols=[]
 for typ,(es,H,idx,levels) in model.items():
  E={zero:mon(zero)}
  if not cols:cols=[{} for a in sh]
  for j,a in enumerate(sh):
   if a!=zero:
    i=next(i for i in range(4)if a[i]);b=list(a);b[i]-=1;E[a]=mul(E[tuple(b)],es[i])
   w=sum((i+2)*v for i,v in enumerate(a))
   for l in levels:
    if l<w:continue
    for b,x in mul(E[a],H[l-w]).items():cols[j][idx[(l,b)]]=x
 A=sy.MutableSparseMatrix(len(rows),len(sh),{(i,j):v for j,c in enumerate(cols)for i,v in c.items()})
 return rows,sh,A
def solve(k,D,save=None):
 import sympy as sy
 from sympy.polys.matrices import DomainMatrix
 t=time.monotonic();rows,sh,A=matrix(k,D)
 print('faithful split-ring integer matrix',k,D,A.shape,'nonzeros',len(A.todok()),flush=True)
 dom=DomainMatrix.from_Matrix(A); ker=dom.nullspace().to_Matrix()
 print('complete rational rank',len(sh)-ker.rows,'nullity',ker.rows,'sec',round(time.monotonic()-t,2),flush=True)
 if not ker.rows:return None
 candidates=[]
 for j in range(ker.rows):
  x=[int(a) for a in ker.row(j)];g=reduce(gcd,x);x=[v//g for v in x]
  if not x[0]:continue
  if x[0]<0:x=[-v for v in x]
  candidates.append(x)
 if not candidates:return None
 x=min(candidates,key=lambda x:(max(map(abs,x)),sum(bool(v)for v in x)))
 assert A*sy.Matrix(x)==sy.zeros(len(rows),1)
 print('white scalar,nonzero coeffs,bits',x[0],sum(bool(v)for v in x),max(abs(v).bit_length() for v in x),flush=True)
 if save:Path(save).write_text(json.dumps({'k':k,'D':D,'centered_squared_jet':[[a,u]for a,u in zip(sh,x)if u],'normalization':x[0]},separators=(',',':'))+'\n')
if __name__=='__main__':solve(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3]if len(sys.argv)>3 else None)

~~~~~~


<a id="item-143adcd92ba7"></a>

### astra_max_plane/centered_symbol_jets.py

~~~~~~py
#!/usr/bin/env python3
"""S_{n+1}-centered homogeneous jets. A nonzero evaluated minor proves impossibility; sampled consistency is NOT a proof."""
from itertools import combinations
from math import comb
import sys,random,time
from pathlib import Path
import numpy as np
def sh(degs,L):
 if not degs:yield ();return
 for a in range(1+L//degs[0]):
  for b in sh(degs[1:],L-a*degs[0]):yield (a,)+b
def mel(k,D,n=4,p=100003,over=32,seed=732921,ret=False):
 N=n+1;L=k-1;degs=list(range(2,N+1)); shapes=sorted(sh(degs,L),key=lambda a:(sum(x*y for x,y in zip(a,degs)),a))
 ncol=len(shapes);w=np.array([sum(x*y for x,y in zip(a,degs))for a in shapes],dtype=np.int64);aa=np.array(shapes); nr=0;rows=[];rng=random.Random(seed)
 sets=[(s,l) for z in range(D%2,N+1,2)for s in combinations(range(N),z)for l in range(max(0,(D-z)//2+1),L+1)]
 c=np.array([(-1)**i*comb(2*i,i)%p for i in range(k)],dtype=np.int64)
 if not sets:return 'no-constraints'
 while nr<ncol+over:
  y=[rng.randrange(p) for i in range(n)]; y.append((-sum(y))%p)
  e=[1]
  for z in y:e=[(a+b*z)%p for a,b in zip(e+[0],[0]+e)]
  ev=np.ones(ncol,dtype=np.int64)
  for j,(d,v) in enumerate(zip(degs,e[2:])):
   pw=np.array([pow(v,t,p)for t in range(L//d+1)],dtype=np.int64)
   ev=ev*pw[aa[:,j]]%p
  one=[c*np.array([pow(a,j,p)for j in range(k)],dtype=np.int64)%p for a in y];arr={():np.array([1]+[0]*L,dtype=np.int64)}
  def hh(s):
   if s not in arr:arr[s]=np.convolve(hh(s[:-1]),one[s[-1]])[:k]%p
   return arr[s]
  for s,l in sets:rows.append(np.where(w<=l,hh(s)[(l-w)%k]*ev%p,0))
  nr+=len(sets)
 a=np.array(rows,dtype=np.int64);R,C=a.shape
 if ret:return shapes,a
 st=time.monotonic();i=0;ps=[]
 for j in list(range(1,C))+[0]:
  r=np.flatnonzero(a[i:,j])
  if not r.size:continue
  z=i+int(r[0])
  if z!=i:a[[i,z]]=a[[z,i]]
  a[i]=a[i]*pow(int(a[i,j]),-1,p)%p
  # Standard block reduction: no hidden BLAS rounding.
  if i+1<R:a[i+1:] = (a[i+1:]-a[i+1:,j,None]*a[i])%p
  i+=1;ps.append(j)
  if i==R:break
 result='NO-exact-minor' if i==C else ('possible-not-certified' if 0 not in ps else 'NO-only-mod')
 print('centered',n,k,D,'sample rows',R,'cols',C,'rank',i,'result',result,'p',p,'seconds',round(time.monotonic()-st,1),flush=True)
 return result
if __name__=='__main__':
 n,d,k1,k2=map(int,sys.argv[1:5]);ov=int(sys.argv[5]) if len(sys.argv)>5 else 32
 for k in range(k1,k2+1):mel(k,2*k-d,n=n,over=ov)

~~~~~~


<a id="item-22fa1db3a230"></a>

### astra_max_plane/compact_symmetric_repair.py

~~~~~~py
"""Trade a square positive orbit basis's huge rational denominators for a finite decimal core and literal one-axis repair.
The result is verified exactly by row profiles, not by optimizer or floating point."""
from pathlib import Path
from fractions import Fraction as F
from math import comb
from collections import Counter
from sympy import Matrix
import json,sys
P=Path(__file__).parent/'certificate_examples'
def shape_counts(N,q):
 q=[i for i in q if i>=2];p=2+sum(q)-len(q);z=N-2-sum(q);d={(0,0):1};m=N//2
 for a in q:
  old=d;d=old.copy()
  for (h,j),v in old.items():
   if a+h<m:d[h+a,j+1]=d.get((h+a,j+1),0)+v
 return [sum(s*comb(p,1+h-j)*comb(z,t-1-h)for(h,j),s in d.items()if 0<=1+h-j<=p and 0<=t-1-h<=z)for t in range(1,m+1)]
def compact(src):
 J=json.loads(Path(src).read_text());N=J['N'];m=N//2;q=[tuple(b)for b,v in J['weights']];x=[F(v)for b,v in J['weights']];A=[shape_counts(N,b)for b in q];D=[comb(N,t)for t in range(1,m+1)];a1=Matrix([N]+[0]*(m-1));V=Matrix(A).T;v=V.inv()*a1;v=[F(int(a.p),int(a.q))for a in v];lo=min([x0/di for x0,di in zip(x,v)if di>0]+[1]);delta=lo/2
 z=[a-delta*b for a,b in zip(x,v)];assert min(z)>0
 for pow10 in range(2,2000):
  L=10**pow10;c=[(a*L).__floor__()for a in z];e=[1-F(sum(s*a[j]for s,a in zip(c,A)),L*D[j])for j in range(m)];assert min(e)>=0
  G={q0:F(ci,L)for q0,ci in zip(q,c)if ci};badj=lambda t: (N-3,1) if t==2 else tuple(sorted((t-1,N-t-1),reverse=True))
  u=e[0]
  for t in range(2,m+1):
   b=badj(t);vv=shape_counts(N,b);assert all(not n for i,n in enumerate(vv[1:],2)if i!=t)and vv[t-1]>0
   mass=e[t-1]*D[t-1]/vv[t-1];G[b]=G.get(b,F())+mass;u-=mass*F(vv[0],N)
  if u<0:continue
  b=(N-2,);G[b]=G.get(b,F())+u*N/(N-1);G={b:w for b,w in G.items()if w};break
 else:raise AssertionError('decimal budget')
 assert sum(G.values())==sum(F(1,j)for j in range(1,N))
 rows=[shape_counts(N,b)for b in G]
 assert all(sum(v*a[j]for v,a in zip(G.values(),rows))==D[j]for j in range(m))
 C=dict(N=N,smin=min(N-b.count(1)for b in G),mode='yes',weights=[(list(b),str(w))for b,w in G.items()]);f=P/f'sparseShort_N{N}_s{C["smin"]}.json';f.write_text(json.dumps(C,separators=(',',':'))+'\n');print('compact',N,'delta',float(delta),'decimals',pow10,'types',len(G),'file bytes',f.stat().st_size,'support',C['smin'],flush=True)
if __name__=='__main__':compact(sys.argv[1])

~~~~~~


<a id="item-67be13e2f9e9"></a>

### astra_max_plane/cyclic_half_period.py

~~~~~~py
"""Positive witness search for a true first regular cyclic period; every accepted orbit is expanded at the real cube."""
import sys,itertools,warnings,math,json
from pathlib import Path
import numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
warnings.filterwarnings('ignore',message='Unrecognized options')
def go(N,mode,limit):
 from fractions import Fraction as F
 n=N-1;full=(1<<N)-1;h=sum(F(1,i)for i in range(1,N));K=(N//2)*h.denominator;L=math.lcm(*range(1,N));a=list(range(1,(1<<n)));ps=set(a);reps=[]
 def ro(s):return {(s<<d|s>>(N-d))&full for d in range(N)}
 while ps:
  s=min(ps);O={min(v,full^v)for v in ro(s)};ps-=O;reps.append(s)
 S0=(1<<(N//2))|1;mc=sorted(ro(S0));cols=[];data=[];fr=[]
 for s in range(1,1<<N):
  w=s.bit_count()
  if w==2:
   O=ro(s)
   if s!=min(O):continue
   cols.append([sum((S&t).bit_count()==1 for t in O)for S in reps]);data.append(('P',s));fr.append(F(3*K,N*n));continue
  if s&1 or w<3 or w>=N:continue
  # every connected orbit with one unique negative contains precisely one representative with centre at anchor0
  O=[((s<<d|s>>(N-d))&full,1<<d)for d in range(N)]
  cols.append([sum((S&t).bit_count()+(2-w)*bool(S&c)==1 for t,c in O)for S in reps]);data.append(('S',s));fr.append(F(K,N*n*math.comb(n-1,w-1)))
 A=np.array(cols,dtype='int32').T;f=np.array([int(t)for t in fr],dtype='int64');y=np.ones(len(reps),dtype='int64')*K;Y=y-A@f;assert all(t.denominator in(1,2)for t in fr)
 half=[i for i,t in enumerate(fr)if t.denominator==2];rng=np.random.default_rng(711)
 if mode==5:
  from star_cover_witness import solve_mod
  for p in [2,3,5,7,11]:
   try:solve_mod(A,Y,p,p**2);print("native local tori",p,True,flush=True)
   except AssertionError:print("native local tori",p,False,flush=True)
  np.savez_compressed("/tmp/maxplane_c12half.npz",A=A,Y=Y,f=f,fr=np.array([float(t)for t in fr]),pure=np.array([d=='P'for d,z in data]),mask=np.array([z for d,z in data]),ps=reps)
  return
 if mode==0:ids=half+list(range(N//2));lo=np.zeros(len(ids));up=np.ones(len(ids))
 elif mode==1:ids=[i for i,tag in enumerate(data)if tag[0]=='P' or i in half or (tag[1].bit_count()in(3,4,7,8))];lo=np.maximum(-f[ids],-2);up=np.ones(len(ids))*2
 elif mode==2:ids=list(range(len(f)));lo=np.maximum(-f[ids],-1);up=np.ones(len(ids))*2
 elif mode==3:ids=list(range(len(f)));lo=np.maximum(-f[ids],-3);up=np.ones(len(ids))*4
 print('start',N,mode,len(reps),len(ids),'k',K,'q',N//2,'rows range',min(Y),max(Y),flush=True)
 res=milp(np.arange(len(ids))*0.0 if mode%2==0 else rng.uniform(.2,1,len(ids)),integrality=np.ones(len(ids)),bounds=Bounds(lo,up),constraints=LinearConstraint(A[:,ids],Y,Y),options={'time_limit':limit,'presolve':True,'threads':1,'mip_rel_gap':1})
 print('finish',mode,res.status,res.x is not None,flush=True)
 if res.x is None:return
 f[ids]+=np.rint(res.x).astype('int64');assert np.all(A@f==y)and min(f)>=0
 R=Path(__file__).parent/'certificate_examples';J=dict(N=N,k=K,orbits=[[tag,s,int(x)]for (tag,s),x in zip(data,f)if x]);(R/('regular_cycle_first_N%02d.json'%N)).write_text(json.dumps(J,separators=(',',':'))+'\n')
if __name__=='__main__':go(*map(int,sys.argv[1:]))

~~~~~~


<a id="item-4246d10ca813"></a>

### astra_max_plane/descend_78_prolongation.py

~~~~~~py
"""Intersect the computed full modular nullspace upstairs with the image of
a PROJECTIVELY S5-symmetric prolongation. No row matrices constructed.
The prolongation is lower triangular by weight, diagonal k-w, so only its
last shell remains after exact back substitution."""
import numpy as np,sys,json
from pathlib import Path
from descend_79_kernel import null
from verify_79_split_witness import shapes
def run(k,p,M,out=None):
 SH=shapes(k+1,2*(k+1)-4);cap=k-2;ix={tuple(u):i for i,u in enumerate(SH)};R=M.astype(np.int64).copy()%p;wt=SH@(np.arange(4)+2);P=R.copy()*0;iv5=pow(5,-1,p);C=-32*iv5%p
 for i,u in enumerate(SH):
  w=int(wt[i])
  if w>cap:break
  N=R[i]*pow(k-w,-1,p)%p;P[i]=N
  if not np.any(N):continue
  def sub(z,c):
   j=ix[tuple(z)];R[j]=(R[j]-(int(c)%p)*N)%p
  for q,d in enumerate(u):
   if not d:continue
   z=u.copy();z[q]-=1;r=q+2
   if r<5:
    v=z.copy();v[q+1]+=1;sub(v,-4*(r+1)*int(d))
   if r>2:
    v=z.copy();v[q-1]+=1;v[0]+=1;sub(v,8*iv5*(6-r)*int(d))
  if w!=cap:
   v=u.copy();v[0]+=1;sub(v,C*(w-cap))
 top=wt>cap;K=null(R[top]);low=P[~top]@K%p;active=np.flatnonzero(low[0]) if K.shape[1] else []
 print('k,D,up dim,shell constraints,preimage dim,white allowed',k,2*k-4,M.shape[1],R[top].shape,K.shape[1],bool(len(active)),flush=True)
 if out and len(active):
  u=low[:,active[0]];u=u*pow(int(u[0]),-1,p)%p
  json.dump(dict(k=k,D=2*k-4,prime=p,ordering='(weighted degree,lex)',coefficients=u.tolist()),open(out,'w'),separators=(',',':'))
 return low.astype(np.int32)
if __name__=='__main__':
 M=np.load(sys.argv[1]);r=run(78,173,M,sys.argv[2] if len(sys.argv)>2 else None)
 if len(sys.argv)>3:np.save(sys.argv[3],r.astype(np.uint8))

~~~~~~


<a id="item-e5a53d7b101f"></a>

### astra_max_plane/descend_79_kernel.py

~~~~~~py
"""Exact homogeneous-monomial divisibility descent in the invariant ring.
For even degree 2k-4 the top forbidden layers translate together with k.
Any solution downstairs times a weighted homogeneous monomial belongs to the
upstairs kernel. Intersect with its principal ideal by only 42 columns."""
import numpy as np,sys,json
from pathlib import Path
from verify_79_split_witness import shapes
p=173
def null(A):
 A=np.array(A,dtype=np.int32)%p;m,n=A.shape;i=0;pv=[];free=[]
 for j in range(n):
  nz=np.flatnonzero(A[i:,j])
  if not len(nz):free.append(j);continue
  q=i+int(nz[0]);A[[q,i]]=A[[i,q]];A[i]=A[i]*pow(int(A[i,j]),-1,p)%p
  v=A[:,j].copy();v[i]=0;A=(A-v[:,None]*A[i])%p;pv.append(j);i+=1
 B=np.zeros((n,len(free)),np.int32);B[free]=np.eye(len(free),dtype=np.int32);B[pv]=-A[:i,free]%p;return B
def main(src,dst=None):
 M=np.load(src).astype(np.int32);k0=79;sh=shapes(79,154);ix={tuple(t):i for i,t in enumerate(sh)};weights=[2,3,4,5]
 for q in range(2,16):
  bet=np.array([(q//2 if not q%2 else (q-3)//2),q%2,0,0]);assert bet@weights==q
  good=np.all(sh>=bet,axis=1);V=null(M[~good]);C=M@V%p if V.shape[1] else np.empty((len(M),0),np.int32)
  small=shapes(k0-q,2*(k0-q)-4);J=np.array([ix[tuple(t+bet)] for t in small]);C=C[J];active=np.flatnonzero(C[0]) if V.shape[1] else []
  print('k,D,upper dimension,white mod',k0-q,2*(k0-q)-4,V.shape[1],bool(len(active)),flush=True)
  if dst and len(active):
   v=C[:,active[0]]*pow(int(C[0,active[0]]),-1,p)%p
   json.dump(dict(k=k0-q,D=2*(k0-q)-4,prime=p,ordering='(weighted degree,lex)',coefficients=v.tolist()),open(Path(dst)/f'four_{k0-q}_mod173.json','w'),separators=(',',':'))
if __name__=='__main__':main(*sys.argv[1:])

~~~~~~


<a id="item-f5ddd96e453e"></a>

### astra_max_plane/eleven_mixed_min.py

~~~~~~py
'''Finite optimization of the mixed-sign orbit requirement. All N=11 partitions and original cut hits are integral.'''
from math import factorial,comb,prod
from collections import Counter
from functools import cache
import itertools
N=11;K=2520;Y=tuple(K//(t*(N-t))for t in range(1,6))
def parts(n,m=99):
 if n==0:yield ();return
 for i in range(min(n,m),0,-1):
  for f in parts(n-i,i):yield(i,)+f
def profile(b):
 a=tuple(1-i for i in b)+(1,)*(N-len(b));num=factorial(N)//prod(factorial(n)for n in Counter(a).values())
 D=[0]*5
 for t in range(1,6):
  h=sum(sum(a[i]for i in s)==1 for s in itertools.combinations(range(N),t));den=t*(N-t)*comb(N,t)
  assert not (num*h)%den;D[t-1]=num*h//den
 return num,tuple(D)
def classify():
 A=[];J={}
 for b in parts(9):
  cost,p=profile(b);kind=sum(i>=2 for i in b)
  if kind<=1:
   j=0 if kind==0 else 10-len(b);J[j]=p
  else:A.append((cost,p,b))
 A.sort();print('mixed orbits upto 220',[(z,b)for z,v,b in A if z<=220])
 for s in range(2,10):assert J[s]==tuple((comb(t,s)if t>=s else 0)+(comb(9-t,s)if 9-t>=s else 0)for t in range(5))
 def decomps(y):
  P=[J[s] for s in range(2,10)];D=[tuple(p[i]-p[i+1]for i in range(4))for p in P];u=tuple(y[i]-y[i+1]for i in range(4))
  def f(j,remaining,rows,sol):
   if j==len(D):
    if remaining==(0,0,0,0) and rows>=0:yield (rows,)+tuple(sol)
    return
   lim=min(([rows//P[j][4]] if P[j][4]>0 else [])+[z//h for z,h in zip(remaining,D[j])if h])
   for x in range(lim+1):
    yield from f(j+1,tuple(v-x*h for v,h in zip(remaining,D[j])),rows-x*P[j][4],sol+[x])
  yield from f(0,u,y[4],[])
 for mult in [1,2,3]:
  sol=next(decomps(tuple(h*mult for h in Y)),None);print("only binary/one-negative multiple",mult,sol)
 for j in range(1,3):
  for H in itertools.combinations_with_replacement([(z,p,b)for z,p,b in A if z<=220],j):
   z=sum(s for s,p,b in H)
   if z>220:continue
   y=tuple(a-sum(h[i]for s,h,b in H)for i,a in enumerate(Y));sol=list(decomps(y)); print('consider',z,[b for s,p,b in H],len(sol),sol[:1])
if __name__=='__main__':classify()

~~~~~~


<a id="item-44821ab4dcff"></a>

### astra_max_plane/equivariant_unit_lifts.py

~~~~~~py
#!/usr/bin/env python3
"""Produce small, exact modular certificates that a symmetric optimal one-defect cover exists eventually."""
from math import lcm,gcd,comb
import sys,itertools,json
from pathlib import Path
import numpy as np
from one_excess_symmetry import norm
from star_cover_witness import solve_mod
def lift(n,cycles,r,d,M0,mod0):
 # E is the first four labels; g=0 stays a permitted binary label in the entire family.
 N=1<<n;full=2*N-1;E=15;G=[]
 for powers in itertools.product(*(range(len(S))for S in cycles)):
  g=list(range(n+1))
  for c,h in zip(cycles,powers):
   for i,v in enumerate(c):g[v]=c[(i+h)%len(c)]
  G.append(g)
 M=len(G);assert all(g[0]==0 for g in G)
 def pm(z,g):
  y=sum(1<<g[i]for i in range(n+1)if z>>i&1);return y if y<N else full^y
 points=set(range(1,N));roworbs=[]
 while points:r0=min(points);O={pm(r0,g)for g in G};points-=O;roworbs.append((r0,M//len(O)))
 rows=[p for p,h in roworbs if h>1];mods=[h for p,h in roworbs if h>1]+[M];q=np.array([M//h for h in mods],dtype='int64')
 normal=set(norm(n,0));nonfree=[]
 while normal:
  c=min(normal);O={tuple(c[i]for i in g)for g in G};normal-=O
  if len(O)<M:nonfree.append(sorted(O))
 D=np.array([[sum(sum(c[i]for i in range(n)if s>>i&1)==1 for c in O)for O in nonfree]for s in rows]+[[len(O)for O in nonfree]],dtype='int64')
 A=(q[:,None]*D)%M;pk=[]
 for p in range(2,M+1):
  if M%p or any(p%z==0 for z in range(2,int(p**.5)+1)):continue
  m=p
  while M%(p*m)==0:m*=p
  pk.append((p,m))
 res=[]
 for t in range(M):
  k=r+t*d;m=M0+t*mod0;b=np.array([k+int(z==E)for z in rows]+[m]);B=q*b%M;crt=np.zeros(len(nonfree),dtype='int64');l=1
  try:
   for p,v in pk:
    x=solve_mod(A%v,B%v,p,v);crt+=l*((x-crt)*pow(l,-1,v)%v);l*=v
  except AssertionError:
   print('no',n,cycles,k%M,m%M,flush=True);continue
  assert not np.any((A@crt-B)%M);C=[{'normal':O[0],'x':int(c)}for O,c in zip(nonfree,crt)if c]
  res.append(dict(k=k,count=m,nonfree=C));print('yes',n,cycles,k%M,m%M,len(C),flush=True)
 return dict(n=n,cycles=cycles,base=r,period=d,first_m=M0,m_step=mod0,cases=res)
if __name__=='__main__':
 for n,cs,r,d,m,ms in [(7,[[1,2,3],[4,5,6]],113,140,293,363),(7,[[1,2,3]],113,140,293,363),(8,[[1,2,3],[4,5,6,7,8]],39,280,106,761),(8,[[4,5,6,7,8]],39,280,106,761)]:
  z=lift(n,cs,r,d,m,ms);M=len(cs[0])*(len(cs[1])if len(cs)>1 else 1)
  (Path(__file__).parent/'certificate_examples'/('equivariant_%d_%d.json'%(n,M))).write_text(json.dumps(z,separators=(',',':'))+'\n')

~~~~~~


<a id="item-748c0c1d1e19"></a>

### astra_max_plane/fast_exact_modblock.py

~~~~~~py
#!/usr/bin/env python3
"""Modular rank: exact IEEE integer block GEMM only when proven <2^53. Small prime and no probabilistic claims."""
import numpy as np
def rank_full(a,p,blk=32):
 rows,cols=a.shape;used=0
 assert blk*(p-1)**2+p<2**53
 while min(a.shape)>0:
  m,n=a.shape;b=min(blk,n)
  if b>m:break
  panel=a[:,:b].astype(np.int64);idx=np.arange(m);z=0
  for j in range(b):
   xx=np.flatnonzero(panel[z:,j])
   if not len(xx):continue
   i=z+int(xx[0]);v=pow(int(panel[i,j]),-1,p)
   panel[[z,i]]=panel[[i,z]];idx[[z,i]]=idx[[i,z]]
   panel[z]=panel[z]*v%p
   panel[z+1:] = (panel[z+1:]-panel[z+1:,j,None]*panel[z])%p
   z+=1
  if z!=b:
   # Full rank of all columns is impossible, but this output alone is not a positive rational certificate.
   return False,used+z
  pt=a[idx[:b],:];low=a[idx[b:],:];iv=np.eye(b,dtype=np.int64);x=pt[:,:b].astype(np.int64)
  for j in range(b):
   i=j+int(np.flatnonzero(x[j:,j])[0]);x[[j,i]]=x[[i,j]];iv[[j,i]]=iv[[i,j]]
   t=pow(int(x[j,j]),-1,p);x[j]=x[j]*t%p;iv[j]=iv[j]*t%p
   v=x[:,j].copy();v[j]=0;x=(x-v[:,None]*x[j])%p;iv=(iv-v[:,None]*iv[j])%p
  assert np.array_equal(x,np.eye(b,dtype=np.int64))
  if b==n:return True,used+b
  L=(low[:,:b].astype(np.float64)@iv.astype(np.float64))%p
  # FMA vs multiply/add does not change an exact integer in this small range.
  a=((low[:,b:]-L@pt[:,b:].astype(np.float64))%p).astype(np.int64);used+=b
 return used==cols,used
if __name__=='__main__':
 import sys,time
 from four_catalan_double import matrix
 from sympy import isprime
 k=int(sys.argv[1]);p=int(sys.argv[2]);assert isprime(p)
 t=time.monotonic();sh,A=matrix(k,p)
 print('generated',k,A.shape,round(time.monotonic()-t,2),flush=True)
 ok,r=rank_full(A,p);print('checked',k,2*k-2,p,A.shape,ok,r,round(time.monotonic()-t,2),flush=True)

~~~~~~


<a id="item-40099dd913c9"></a>

### astra_max_plane/fib_sym_balance.py

~~~~~~py
"""Exact higher differences of the centered odd basis, plus rational nearest coefficients and native layer verification."""
from math import comb
from fractions import Fraction as F
import itertools,sys,json,random
from pathlib import Path
from fib_sym_construct import lift
from fib_sym_safety import audit
R=Path(__file__).parent/'certificate_examples'
def init(N):
 K,v,C,co=lift(N);m=N-2
 # coefficients in physical variables (merging formal constant, S0, S1 into the pure edge orbit)
 cc=[[2*x[0]+(m*x[1]if len(x)>1 else 0)]+x[2:]+[0]*(m+1-len(x)) for x in C]
 H=[F(K,N*(m+1)*comb(m,i)) for i in range(m+1)];h=[2*H[0]+m*H[1]]+H[2:] if m else [2*H[0]]
 # Restore ideal coefficients in the centered odd basis relative to returned integer representative; independent leading degrees after r0/r1 merged except d=1, whose output is zero.
 A=[j for j,B in enumerate(cc)if any(B)];C=[cc[j] for j in A];q=[t-y for t,y in zip(h,v)];la=[]
 for B in C:
  j=max(i for i,b in enumerate(B)if b);z=q[j]/B[j];la.append(z)
  for i,b in enumerate(B):q[i]-=z*b
 assert not any(q)
 return K,v,C,la,h
def out(N,K,v,tag):
 m=N-2;tgt=[K//((t+1)*(m+1-t))for t in range(m+1)]
 assert min(v)>=0 and all(v[0]+sum(w*((comb(t,j)if j<=t else 0)+(comb(m-t,j)if j<=m-t else 0))for j,w in enumerate(v[1:],2))==y for t,y in enumerate(tgt))
 path=R/('fib_sym_first_N%03d.json'%N);path.write_text(json.dumps(dict(N=N,K=K,source=tag,pair_and_star=v),separators=(',',':'))+'\n');return True
def sig(N,seed=123):
 K,v,C,l,h=init(N)
 if min(v)>=0:return out(N,K,v,'nearest')
 n=len(C);H=len(v);rng=random.Random(seed)
 orders=[list(range(n)),list(reversed(range(n))),*[[*range(j,n,2),*range(1-j,n,2)]for j in [0,1]]]
 for D in range(1,9):
  for order in orders:
   scaled=[l[j]for j in order]
   for _ in range(D):
    for j in range(1,n):scaled[j]+=scaled[j-1]
   for j0 in [F(1,2),F(1,4),F(3,4),F(0),F(1,8),F(7,8)]:
    Z=[(x+j0).__floor__() for x in scaled]
    for _ in range(D):
     for j in range(n-1,0,-1):Z[j]-=Z[j-1]
    w=[a+sum(e*C[t][i]for e,t in zip(Z,order))for i,a in enumerate(v)]
    if min(w)>=0:return out(N,K,w,'centered_differences_%s'%D)
 return False
if __name__=='__main__':
 bad=audit(620)
 for N in (map(int,sys.argv[1:]) if len(sys.argv)>1 else bad):
  if N<4:continue
  worked=sig(N);print('balance',N,worked,flush=True)

~~~~~~


<a id="item-0ca8559ee5ea"></a>

### astra_max_plane/fib_sym_construct.py

~~~~~~py
"""Nearest plane in integer-valued centered binomial coordinates. No floating point, optimizer, or rank oracle."""
from math import comb,lcm
from fractions import Fraction as F
from pathlib import Path
import json,sys
def lift(N):
 m=N-2;K=lcm(*(t*(N-t)for t in range(1,N)));D=[K//((x+1)*(m+1-x)) for x in range(m+1)]
 c=D[m//2]%2 if m%2==0 else 0
 vals=[0]*(m+1)
 for x in range((m+1)//2):
  z=F(K,N*(m+1-x))-F(c,2); vals[x]=round(z);vals[m-x]=D[x]-c-vals[x]
 if m%2==0:vals[m//2]=(D[m//2]-c)//2
 b=[]
 while vals:b.append(vals[0]);vals=[u-v for v,u in zip(vals,vals[1:])]
 h=[F(K,N*(m+1)*comb(m,r))-F(c if r==0 else 0,2) for r in range(m+1)];q=[t-y for t,y in zip(h,b)]
 def cn(a,j):return int(j==0)if a==0 else (-1)**j*comb(a+j-1,j)
 cols=[];co=[]
 for d in reversed(range(1,m+1,2)):
  a=(m-d+1)//2 if m%2==0 else (m-d)//2
  v=[cn(a,d-j)+(cn(a+1,d-j)if m%2 else 0) for j in range(d+1)]
  z=q[d]/v[d];l=round(z)
  for j,u in enumerate(v):q[j]-=z*u;b[j]+=l*u
  cols.append(v);co.append(l)
 assert not any(q)
 mul=[c+2*b[0]+(m*b[1]if m else 0)]+b[2:]
 def audit(x):
  return [x[0]+sum(w*((comb(s,j)if s>=j else 0)+(comb(m-s,j)if m-s>=j else 0)) for j,w in enumerate(x[1:],2))for s in range(m+1)]==D
 assert audit(mul)
 return K,mul,cols,co
if __name__=='__main__':
 from fib_sym_safety import audit
 bad=audit(65538)
 for N in bad:
  K,v,C,l=lift(N);print(N,K.bit_length(),min(v),flush=True)

~~~~~~


<a id="item-2410f5b2ee1a"></a>

### astra_max_plane/fib_sym_reduced.py

~~~~~~py
"""Heuristic Gauss reduction for only undetermined finite witnesses; arithmetic acceptance via the integer layer equations."""
from fib_sym_balance import init,out,R
from math import comb,sqrt
import sys,random
import numpy as np
def solve(N):
 K,v,C,l,h=init(N);n=len(C);m=N-2; rng=random.Random(713*N)
 W=[1]+[3*comb(m,s)for s in range(2,m+1)];cw=[[b*w for b,w in zip(B,W)]for B in C];W=np.array(W,dtype=float)
 # integer basis vectors remain in the reflection kernel under each operation
 state=list(zip(C,cw));rel=lambda x:[a*w for a,w in zip(x,W)]
 def eu(B):
  return sum(x*x for x in B)
 E=[(eu(b),a,b)for a,b in state]
 for passes in range(40):
  E.sort(key=lambda r:r[0]);nb=0
  for i in range(n):
   ni,a,b=E[i]
   for (nj,c,d) in reversed(E[:i]):
    p=sum(s*t for s,t in zip(b,d))
    if 2*abs(p)<=nj:continue
    q=(p+nj//2)//nj; a=[s-q*t for s,t in zip(a,c)];b=[s-q*t for s,t in zip(b,d)];ni=eu(b);nb+=1
   E[i]=ni,a,b
  if not nb:break
 A=np.array([e[1]for e in E],dtype=float);F=np.array([e[2]for e in E],dtype=float);mx=np.max(np.abs(F));QQ,RR=np.linalg.qr((F/mx).T,mode='reduced')
 rr=np.array([float(hs-y)*w/mx for hs,y,w in zip(h,v,W)]); g=QQ.T@rr
 def produce(z):
  Z=list(v)
  for q,e in zip(z,E):
   if q:
    for ii,b in enumerate(e[1]):Z[ii]+=q*b
  return Z
 best=1e100;bestz=None
 for trial in range(1+min(50000,200000//n)):
  y=list(g);z=[0]*n
  for j in reversed(range(n)):
   x=y[j]/RR[j,j]; r=round(x)
   if trial and rng.random()<min(.5,1.5*abs(r-x)) and rng.random()<.40:r+=1 if x>r else -1
   z[j]=r
   for i in range(j):y[i]-=RR[i,j]*r
  Z=produce(z);neg=max(float(-a/b)for a,b in zip(Z,h))
  if neg<best:best=neg;bestz=z
  if min(Z)>=0:print('hit',N,'trial',trial,'pass',passes,flush=True);return out(N,K,Z,'weighted_gauss_nearest')
 print('miss',N,'min ratio',-best,'pass',passes,flush=True);return False
if __name__=='__main__':
 for N in map(int,sys.argv[1:]):
  if not(R/('fib_sym_first_N%03d.json'%N)).exists():solve(N)

~~~~~~


<a id="item-b14c229074b3"></a>

### astra_max_plane/fib_sym_safety.py

~~~~~~py
"""Integer-only uniform sufficient margin; sieve and F_{2m+1}, no floating point."""
from math import isqrt
def audit(B):
 prime=bytearray([1])*(B+1);prime[:2]=bytes([0,0])
 for i in range(2,isqrt(B)+1):
  if prime[i]:prime[i*i::i]=bytes((B-i*i)//i+1)
 pp=[0]*(B+1)
 for i in range(2,B+1):
  if prime[i]:
   z=i
   while z<=B:pp[z]=i;z*=i
 L=1;u,v=1,1;bad=[]
 for N in range(2,B+1):
  # before testing N, u=F_{2(N-2)+1}, L=lcm through N-1
  if pp[N-1]:L*=pp[N-1]
  if pp[N] and L<pp[N]*(N-1)*(u+1):bad.append(N)
  u,v=u+v,u+2*v
 print('tested to',B,'failing prime powers',len(bad),bad)
 return bad
if __name__=='__main__':
 import sys
 audit(int(sys.argv[1])if len(sys.argv)>1 else 65538)

~~~~~~


<a id="item-c327518d44e0"></a>

### astra_max_plane/group_lattice_probe.py

~~~~~~py
"""Exact modular probe for the lattice generated by all invariant star-orbit totals for a product of Young blocks; conjecture until proven."""
from itertools import product,combinations
from math import gcd,lcm,comb
from functools import reduce
from collections import defaultdict,Counter
import numpy as np
def coldata(blocks):
 n=sum(blocks);N=1<<n;pts=np.array([[s>>j&1 for j in range(n)]for s in range(N)],dtype=int);edges=np.cumsum((0,)+tuple(blocks));groups=defaultdict(set)
 def shape(z):return tuple(tuple(sorted(z[i:j]))for i,j in zip(edges,edges[1:]))
 for a in range(1,N):
  ids=[j for j in range(n)if a>>j&1]
  for j in ids:
   for t in range(len(ids)):
    c=tuple((a>>i&1)-t*(i==j)for i in range(n));groups[shape(c)].add(c)
 C=np.column_stack([np.count_nonzero(pts@np.array(v).T==1,axis=1)for v in map(list,groups.values())])
 for i in range(n):
  j=1<<i;V=C.reshape(-1,2*j,C.shape[1]);V[:,j:]-=V[:,:j]
 T=[];W=[];v=[];n0=[]
 for t in product(*(range(x+1)for x in blocks)):
  if not any(t):continue
  r=sum((1<<j)-1<<int(l)for j,l in zip(t,edges))
  h=reduce(gcd,t);assert np.all(C[r]%h==0);T.append(C[r]//h);W.append(t);v.append(sum(t)//h);n0.append(h*int(np.prod([comb(nn,tt)for nn,tt in zip(blocks,t)])))
 return np.array(T,dtype=np.int64),W,v,n0
def rank(A,p):
 A=A.copy()%p;r=0
 for j in range(A.shape[1]):
  u=np.flatnonzero(A[r:,j])
  if not len(u):continue
  i=r+int(u[0]);A[[r,i]]=A[[i,r]];A[r]=A[r]*pow(int(A[r,j]),-1,p)%p
  if r+1<len(A):A[r+1:]=(A[r+1:]-A[r+1:,j,None]*A[r])%p
  r+=1
  if r==len(A):break
 return r
def parts(n,h=1):
 if not n:yield()
 for i in range(h,n+1):
  for t in parts(n-i,i):yield(i,)+t
if __name__=='__main__':
 import sys
 for n in range(2,int(sys.argv[1])+1):
  for b in parts(n):
   A,ts,vs,ns=coldata(b);pred=lcm(*(sum(t)//gcd(sum(t),q) for t,q in zip(ts,ns)));r=[(p,len(A)-rank(A,p),int(pred%p==0))for p in (2,3,5,7,11)if p<=n];errors=[v for v in r if v[1]!=v[2]]
   if errors:print(n,b,'rank exceptions',errors,flush=True)
  print('examined n',n,flush=True)

~~~~~~


<a id="item-301e3ed3089f"></a>

### astra_max_plane/hermite_four_test.py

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
def run(k,D,p=127):
 v=s.symbols('c2:6');t=s.symbols('t');H=t**5-t**4+sum(a*t**(3-i)for i,a in enumerate(v));alpha=s.Rational(1,3)
 A=[s.expand(H.diff(t,4-i).subs(t,alpha)/s.factorial(4-i))for i in range(1,5)]
 B=[H.subs(t,1),H.diff(t).subs(t,1),H.diff(t,2).subs(t,1)/2,H.subs(t,-1)]
 y=s.symbols('b:4'); sol=s.solve([b-z for b,z in zip(B,y)],v,dict=True)[0]
 def mod(x):
  x=s.Rational(x);return int(x.p)*pow(int(x.q),-1,p)%p
 cc=[[mod(s.expand(a.subs(sol)).coeff(b))for b in y]+[mod(a.subs(sol).subs(dict.fromkeys(y,0)))]for a in A]
 whiteproj={v[i]:(-1)**(i+2)*comb(5,i+2)*s.Rational(1,5)**(i+2) for i in range(4)}
 wa=[mod(a.subs(whiteproj)) for a in A]
 beta=list(weighted([3,2,1,2],k-1)); bi={b:i for i,b in enumerate(beta)}; r=len(beta)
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
 cols=[];w=[];start=np.zeros(r,dtype=np.int64);start[bi[(0,0,0,0)]]=1
 def dfs(j,fac,ordA,cost,av):
  if j==4:
   if ordA>=k:cols.append(fac);w.append(av)
   return
  while cost<=D:
   dfs(j+1,fac,ordA,cost,av);cost+=2+j;ordA+=1+j;av=av*wa[j]%p;fac=mult(fac,j)
 dfs(0,start,0,0,1);M=np.stack(cols,axis=1)
 ra=gauss(M,p); rb=gauss(np.vstack([M,np.array(w)]),p)
 print('k,D',k,D,'dual-flag rows/columns',M.shape,'rank and augmented rank mod',p,ra,rb,'positive modular iff differ',rb>ra,flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))

~~~~~~


<a id="item-a8b2c0099814"></a>

### astra_max_plane/hermite_mixed_exact.py

~~~~~~py
"""Complete native 4+1/3+2 confluent flags in exact integer arithmetic."""
import sympy as s,itertools,sys,time,json
from math import lcm,gcd,comb
from pathlib import Path
from functools import reduce
from collections import defaultdict
from sympy.polys.matrices import DomainMatrix
def weights(w,cap):
 if not w:yield ();return
 for i in range(cap//w[0]+1):
  for a in weights(w[1:],cap-i*w[0]):yield(i,)+a
def build(a,b,D):
 v=s.symbols('c2:6');t=s.symbols('t');F=t**5-3*t**4+sum(a*t**(3-i)for i,a in enumerate(v))
 A=[s.expand(F.diff(t,4-i).subs(t,1)/s.factorial(4-i))for i in range(1,5)]
 B=[F.subs(t,3),F.diff(t).subs(t,3),F.diff(t,2).subs(t,3)/2,F.subs(t,-3)];y=s.symbols('y:4')
 ev=s.solve([j-k for j,k in zip(B,y)],v,dict=True)[0];zero=(0,0,0,0)
 white={v[j]:s.binomial(5,j+2)*(-s.Rational(3,5))**(j+2)for j in range(4)}
 norm=[];cs=[];white_i=[]
 for p in A:
  q=s.expand(p.subs(ev));st=[q.subs(dict.fromkeys(y,0))]+[q.coeff(yy)for yy in y];d=lcm(*(z.q for z in st));z=[int(vv*d)for vv in st];g=reduce(gcd,z);z=[v//g for v in z];cs.append(z);norm.append(s.Rational(d,g));white_i.append(s.factor(p.subs(white)*d/g))
 sh=[t for t in weights([2,3,4,5],D)if sum((j+1)*v for j,v in enumerate(t))>=a]
 rows=list(weights([3,2,1,2],b-1));rid={r:i for i,r in enumerate(rows)};ent={};wt=(3,2,1,2)
 def mult(poly,j):
  res=defaultdict(int);C=cs[j]
  for u,z in poly.items():
   res[u]+=C[0]*z
   for i in range(4):
    if not C[i+1]:continue
    nv=list(u);nv[i]+=1;nv=tuple(nv)
    if nv in rid:res[nv]+=C[i+1]*z
  return {x:v for x,v in res.items()if v}
 col=0
 def dfs(j,fac,va,deg):
  nonlocal col
  if j==4:
   if va>=a:
    for x,vv in fac.items():ent[(rid[x],col)]=vv
    col+=1
   return
  while deg<=D:
   dfs(j+1,fac,va,deg);va+=1+j;deg+=2+j;fac=mult(fac,j)
 dfs(0,{zero:1},0,0);assert col==len(sh)
 M=s.MutableSparseMatrix(len(rows),len(sh),ent);return M,sh,white_i,norm
def run(a,b,D,path=None):
 tm=time.monotonic();M,sh,white,norm=build(a,b,D)
 print('A,B,D integer confluent matrix',a,b,D,M.shape,'nnz',len(M.todok()),flush=True)
 dm=DomainMatrix.from_Matrix(M);K=dm.nullspace().to_Matrix();print('complete exact rational rank',len(sh)-K.rows,'nullity',K.rows,'time',round(time.monotonic()-tm,2),flush=True)
 forms=[]
 for j in range(K.rows):
  st=list(map(int,K.row(j)));g=reduce(gcd,st);st=[v//g for v in st]
  assert M*s.Matrix(st)==s.zeros(M.rows,1)
  W=sum(z*s.prod(e**i for e,i in zip(white,u))for z,u in zip(st,sh));print('white nonzero?',bool(W),'bits',max(abs(v).bit_length()for v in st),flush=True)
  forms.append({'terms':[(u,z)for u,z in zip(sh,st)if z],'white':str(W)})
 if path:Path(path).write_text(json.dumps({'A':a,'B':b,'D':D,'normalization':[str(z)for z in norm],'forms':forms},separators=(',',':'))+'\n')
if __name__=='__main__':run(*[int(v)for v in sys.argv[1:4]],*sys.argv[4:])

~~~~~~


<a id="item-cfe737d9a083"></a>

### astra_max_plane/k10/fixed_capacity.cpp

~~~~~~cpp
// Fixed one or two maximal nonunit traces: all remaining traces are among the 462 unit atoms.
// Has no cutoff. Uses labelled 6-Walsh quotas and modular degree generation of excess, not exhaustive subsets first.
#define main prior_single_fixed_main
#include "../one_nonunit_high.cpp"
#undef main
void init_family(const vector<pair<int,Bv>>& fixed){
 fixedG.clear();for(int g=0;g<(int)pm.size();g++){bool ok=true;for(auto& s:fixed)for(int i=0;i<7;i++)if(s.second[i]!=s.second[permutations7[g][i]])ok=false;if(ok)fixedG.push_back(g);}
 fixedW={};for(auto &s:fixed)for(int m:split){int a=0;for(int i=0;i<7;i++)if(m>>i&1)a+=s.second[i];if(a!=s.first)continue;for(int h=0;h<64;h++)fixedW[h]+=pop(m&walsh[h])%2?-1:1;}
}
using Entry=pair<R,Bv>;
R imR(const R&v,int g){R im;for(int x:v)im.push_back(sr[pm[g][split[x]]]);sort(im.begin(),im.end());return im;}
bool lead(const R&v,const vector<int>&gr){for(int g:gr)if(imR(v,g)<v)return false;return true;}
Bv imB(Bv t,int g){Bv u{};for(int k=0;k<7;k++)u[permutations7[g][k]]=t[k];return u;}
template<class F>void sparse(const F&fn){
 // singleton rows cost 10 and are included for budgets up to 29; all types have budget<=18 in this 10-cover problem.
 for(int ns=0;10*ns<=budget;ns++)for(int d=0;2*d<=budget-10*ns;d++){
   int q=budget-10*ns-2*d;
   set<R>pats{{}};for(int ix=0;ix<ns+d;ix++){set<R>nex;for(const R&v:pats)for(int rv=0;rv<63;rv++)if(pop(split[rv])==(ix<ns?1:2)){
    R p=v;p.push_back(rv);sort(p.begin(),p.end());R can=p;for(int g:fixedG)can=min(can,imR(p,g));nex.insert(can);
   }pats.swap(nex);}
   for(const R&ep:pats){
    vector<int> sg;for(int g:fixedG)if(imR(ep,g)==ep)sg.push_back(g);
    Bv bas{};int cap=-6*q;for(int i=0;i<7;i++){int chi=127^(1<<i);int h=-targetK-fixedW[wid[chi]]-q;for(int r:ep)h+=(pop(split[r]&chi)%2?-1:1);bas[i]=h;cap-=h;}
    set<Bv>D;Bv a{},t{};
    for(int A=0;30*A<=cap;A++)for(int B=0;30*A+35*B<=cap;B++){
     if((cap-30*A-35*B)%10)continue;
     auto addA=[&](auto&&self,int i,int r)->void{if(i==6)a[6]=r;else {for(int z=0;z<=r;z++){a[i]=z;self(self,i+1,r-z);}return;}
      auto addt=[&](auto&&rec,int v,int sum,int shortfall)->void{
       if(v==7){if(sum==3*q)D.insert(t);return;}int rem=-4*A-5*B-2*a[v]-bas[v];if(rem%2)return;
       for(int x=(rem%10+10)%10/2;x<=q&&x+sum<=3*q;x+=5){int need=(rem-2*x)/10;if(shortfall+max(0,-need)>B)continue;t[v]=x;rec(rec,v+1,sum+x,shortfall+max(0,-need));}
      };addt(addt,0,0,0);
     };addA(addA,0,A);
    }
    for(auto tv:D){
     vector<int>st;bool ok=true;for(int g:sg){auto u=imB(tv,g);if(u<tv){ok=false;break;}if(u==tv)st.push_back(g);}if(!ok)continue;
     R r=ep;auto gen=[&](auto&&rec,Bv demand)->void{
      int left=accumulate(demand.begin(),demand.end(),0)/3;
      if(!left){R p=r;sort(p.begin(),p.end());if(lead(p,st))fn(p);return;}
      if(*max_element(demand.begin(),demand.end())>left)return;int v=-1;for(int i=0;i<7;i++)if(demand[i]>0&&(v<0||demand[i]<demand[v]))v=i;
      vector<int>op;for(int h:tr)if(h>>v&1){bool ok=true;for(int i=0;i<7;i++)if(h>>i&1&&!demand[i])ok=0;if(ok)op.push_back(h);}
      auto star=[&](auto&&s,int start,Bv a)->void{if(a[v]==0){rec(rec,a);return;}for(int j=start;j<(int)op.size();j++){auto b=a;bool ok=true;for(int i=0;i<7;i++)if(op[j]>>i&1){if(--b[i]<0)ok=false;}if(!ok)continue;r.push_back(sr[op[j]]);s(s,j,b);r.pop_back();}};star(star,0,demand);
     };gen(gen,tv);
    }
   }
 }
}
int main(int ac,char**av){
 if(ac!=3)return 2;init();targetK=10;ifstream in(av[1]);string pre=av[2];ofstream low(pre+"-lower"),hi(pre+"-high");int id=0,nf,fid=0;while(in>>budget>>nf){vector<pair<int,Bv>>fx(nf);for(auto&s:fx){in>>s.first;for(int&v:s.second)in>>v;}init_family(fx);
 int st=id;ll nraw=0,nsw=0,nh=0;sparse([&](const R&p){Cases c(id,p,low,hi);c.run();nraw+=c.raw;nsw+=c.seenSwitch;nh+=c.finalset.size();id++;});
 cout<<"family="<<fid++<<" budget="<<budget<<" extras="<<id-st<<" raw="<<nraw<<" switch="<<nsw<<" high="<<nh<<endl;low.flush();hi.flush();
 }
}

~~~~~~


<a id="item-314fc856d226"></a>

### astra_max_plane/k10/fixed_lists.py

~~~~~~py
"""Enumerate ordered nonunit families modulo S7; equal-type order duplicates harmless."""
from collections import Counter
from fractions import Fraction
from itertools import permutations,combinations_with_replacement
from pathlib import Path
import csv,sys
I=tuple(range(7));ps=list(permutations(I))
types=set()
for x in csv.DictReader((Path(__file__).resolve().parent.parent/'orbits_n6.csv').open()):
    D=int(x['positive_denominator']);a=list(map(int,x['sorted_numerators'].split()));w=Fraction(x['weight_num'])/int(x['weight_den'])
    c=60*(1-w);assert c.denominator==1
    if 1<=c<=30:types.add((int(c),D,tuple(sorted(a+[2*D-sum(a)]))))
T=sorted(types);n=int(sys.argv[1]);budmin=int(sys.argv[2]);budmax=int(sys.argv[3])
if n==1:
 for c,d,a in T:
    if budmin<=30-c<=budmax:print(30-c,1,d,*a)
else:
 for (c,d,a),(c2,d2,a2) in combinations_with_replacement(T,2):
    if not budmin<=30-c-c2<=budmax:continue
    sg=[p for p in ps if all(a[i]==a[j] for i,j in enumerate(p))]
    orb=set(permutations(a2))
    while orb:
      u=min(orb);orb.difference_update({tuple(u[j] for j in p) for p in sg})
      print(30-c-c2,2,d,*a,d2,*u)

~~~~~~


<a id="item-3266c0834ac3"></a>

### astra_max_plane/k10/fixed_parity.cpp

~~~~~~cpp
// Fixed one or two maximal nonunit traces: all remaining traces are among the 462 unit atoms.
// Has no cutoff. Uses labelled 6-Walsh quotas and modular degree generation of excess, not exhaustive subsets first.
#define main prior_single_fixed_main
#include "../one_nonunit_high.cpp"
#undef main
void init_family(const vector<pair<int,Bv>>& fixed){
 fixedG.clear();for(int g=0;g<(int)pm.size();g++){bool ok=true;for(auto& s:fixed)for(int i=0;i<7;i++)if(s.second[i]!=s.second[permutations7[g][i]])ok=false;if(ok)fixedG.push_back(g);}
 fixedW={};for(auto &s:fixed)for(int m:split){int a=0;for(int i=0;i<7;i++)if(m>>i&1)a+=s.second[i];if(a!=s.first)continue;for(int h=0;h<64;h++)fixedW[h]+=pop(m&walsh[h])%2?-1:1;}
}

using U32=unsigned;int sh[21]{}, ts[128]{}, preD=0,mxcode=(1<<15)-1;array<unsigned char,1<<15> emin;
void initpar(){
 int z=0;for(int j=0;j<21;j++)if(!(edge[j]&64))sh[j]=1<<z++;
 for(int x:tr)for(int j=0;j<21;j++)if((edge[j]&x)==edge[j])ts[x]^=sh[j];
 emin.fill(99);for(unsigned x=0;x<(1u<<21);x++){int y=0,deg=0;for(auto v=x;v;v&=v-1){int j=__builtin_ctz(v);y^=sh[j];deg^=edge[j];}for(int j=0;j<21;j++)if(pop(edge[j]&deg)&1)y^=sh[j];emin[y]=min<int>(emin[y],pop(x));}
}
map<array<int,3>,vector<unsigned char>>reachable;
const vector<unsigned char>& get(int ev,int od,int mask){
 array<int,3>key{ev,od,mask};auto it=reachable.find(key);if(it!=reachable.end())return it->second;
 vector<unsigned char> v(1<<15);for(int i=0;i<(1<<15);i++)v[i]=((emin[i]&1)==0&&emin[i]<=ev)||((emin[i^mxcode]&1)==1&&emin[i^mxcode]<=od);
 int bs[15]{};for(int t:tr)if((t&mask)==t){int h=ts[t],k=h;while(k){int r=__builtin_ctz(k);if(!bs[r]){bs[r]=k;for(int y=0;y<(1<<15);y++){unsigned char u=v[y]|v[y^h];v[y]=v[y^h]=u;}break;}k^=bs[r];}}
 return reachable.emplace(key,move(v)).first->second;
}
void canonFix(const vector<pair<int,Bv>>&fixed){
 preD=0;for(auto&s:fixed)for(int m:split){int d=0;for(int i=0;i<7;i++)if(m>>i&1)d+=s.second[i];if(d!=s.first)continue;
 for(int j=0;j<21;j++){int pos=pop(edge[j]&m);if((pos==0&&pop(m)==2)||(pos==2&&pop(m)==3))preD^=sh[j];}}
}

R imR(const R&v,int g){R im;for(int x:v)im.push_back(sr[pm[g][split[x]]]);sort(im.begin(),im.end());return im;}
bool lead(const R&v,const vector<int>&gr){for(int g:gr)if(imR(v,g)<v)return false;return true;}
Bv imB(Bv t,int g){Bv u{};for(int k=0;k<7;k++)u[permutations7[g][k]]=t[k];return u;}
template<class F>void sparse(const F&fn){
 // singleton rows cost 10 and are included for budgets up to 29; all types have budget<=18 in this 10-cover problem.
 for(int ns=0;10*ns<=budget;ns++)for(int d=0;2*d<=budget-10*ns;d++){
   int q=budget-10*ns-2*d;
   set<R>pats{{}};for(int ix=0;ix<ns+d;ix++){set<R>nex;for(const R&v:pats)for(int rv=0;rv<63;rv++)if(pop(split[rv])==(ix<ns?1:2)){
    R p=v;p.push_back(rv);sort(p.begin(),p.end());R can=p;for(int g:fixedG)can=min(can,imR(p,g));nex.insert(can);
   }pats.swap(nex);}
   for(const R&ep:pats){
    vector<int> sg;for(int g:fixedG)if(imR(ep,g)==ep)sg.push_back(g);
    Bv bas{};int cap=-6*q;for(int i=0;i<7;i++){int chi=127^(1<<i);int h=-targetK-fixedW[wid[chi]]-q;for(int r:ep)h+=(pop(split[r]&chi)%2?-1:1);bas[i]=h;cap-=h;}
    map<Bv,array<int,2>>D;Bv a{},t{};
    for(int A=0;30*A<=cap;A++)for(int B=0;30*A+35*B<=cap;B++){
     if((cap-30*A-35*B)%10)continue;
     auto addA=[&](auto&&self,int i,int r)->void{if(i==6)a[6]=r;else {for(int z=0;z<=r;z++){a[i]=z;self(self,i+1,r-z);}return;}
      auto addt=[&](auto&&rec,int v,int sum,int shortfall)->void{
       if(v==7){if(sum==3*q){auto it=D.emplace(t,array<int,2>{-1,-1}).first;int L=B+(cap-30*A-35*B)/10;it->second[L&1]=max(it->second[L&1],L);}return;}int rem=-4*A-5*B-2*a[v]-bas[v];if(rem%2)return;
       for(int x=(rem%10+10)%10/2;x<=q&&x+sum<=3*q;x+=5){int need=(rem-2*x)/10;if(shortfall+max(0,-need)>B)continue;t[v]=x;rec(rec,v+1,sum+x,shortfall+max(0,-need));}
      };addt(addt,0,0,0);
     };addA(addA,0,A);
    }
    int mask0=preD^(((targetK+d)&1)?mxcode:0),de=0;
    for(int erow:ep){int x=split[erow];if(pop(x)==2){mask0^=sh[er[x]];de^=x;}}
    for(int j=0;j<21;j++)if(pop(edge[j]&de)&1)mask0^=sh[j];
    for(auto&dd:D){auto tv=dd.first;int Le=dd.second[0],Lo=dd.second[1];
     vector<int>st;bool ok=true;for(int g:sg){auto u=imB(tv,g);if(u<tv){ok=false;break;}if(u==tv)st.push_back(g);}if(!ok)continue;
     R r=ep;int parity=mask0;auto gen=[&](auto&&rec,Bv demand)->void{
      int available=0;for(int i=0;i<7;i++)if(demand[i])available|=1<<i;
      if(!get(Le,Lo,available)[parity])return;int left=accumulate(demand.begin(),demand.end(),0)/3;
      if(!left){R p=r;sort(p.begin(),p.end());if(lead(p,st))fn(p);return;}
      if(*max_element(demand.begin(),demand.end())>left)return;int v=-1;for(int i=0;i<7;i++)if(demand[i]>0&&(v<0||demand[i]<demand[v]))v=i;
      vector<int>op;for(int h:tr)if(h>>v&1){bool ok=true;for(int i=0;i<7;i++)if(h>>i&1&&!demand[i])ok=0;if(ok)op.push_back(h);}
      auto star=[&](auto&&s,int start,Bv a)->void{if(a[v]==0){rec(rec,a);return;}for(int j=start;j<(int)op.size();j++){auto b=a;bool ok=true;for(int i=0;i<7;i++)if(op[j]>>i&1){if(--b[i]<0)ok=false;}if(!ok)continue;r.push_back(sr[op[j]]);parity^=ts[op[j]];s(s,j,b);parity^=ts[op[j]];r.pop_back();}};star(star,0,demand);
     };gen(gen,tv);
    }
   }
 }
}
int main(int ac,char**av){
 if(ac!=3)return 2;init();initpar();targetK=10;ifstream in(av[1]);string pre=av[2];ofstream low(pre+"-lower"),hi(pre+"-high");int id=0,nf,fid=0;while(in>>budget>>nf){vector<pair<int,Bv>>fx(nf);for(auto&s:fx){in>>s.first;for(int&v:s.second)in>>v;}init_family(fx);canonFix(fx);
 int st=id;ll nraw=0,nsw=0,nh=0;sparse([&](const R&p){Cases c(id,p,low,hi);cout.setstate(ios::failbit);c.run();cout.clear();nraw+=c.raw;nsw+=c.seenSwitch;nh+=c.finalset.size();id++;});
 cout<<"family="<<fid++<<" budget="<<budget<<" extras="<<id-st<<" raw="<<nraw<<" switch="<<nsw<<" high="<<nh<<endl;low.flush();hi.flush();
 }
}

~~~~~~


<a id="item-0d9bf64b200e"></a>

### astra_max_plane/k10/free_primal.cpp

~~~~~~cpp
// Research heuristic only. It never certifies a lower bound. Check emitted solutions on original 63 rows.
// Modes fix one representative nonunit using all simultaneous S7 symmetries; all other slots free.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using A=array<int,25>;uint64_t rng=712983125476897ull;U rr(){rng^=rng<<7;rng^=rng>>9;return rng;}int pc(U x){return __builtin_popcountll(x);}int fr(int n){return rr()%n;}
int main(int ac,char**av){if(ac<5)return 2;int runs=atoi(av[3]),it=atoi(av[4]);if(ac>5)rng^=strtoull(av[5],0,0);
 vector<int>points;for(int i=1;i<128;i++)if(pc(i)<=3)points.push_back(i);vector<U>h;map<U,int>ix;vector<int>id;vector<pair<string,U>>bad{{"pure",0}};
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){U m=0;for(int t=0;t<63;t++)if(pc(points[t]&((1<<i)|(1<<j)))==1)m|=1ull<<t;ix[m]=h.size();id.push_back(-1-(int)h.size());h.push_back(m);}
 ifstream bin(string(av[1])+"/nonedge.bin",ios::binary);U mask;int ci=0;vector<U>HM;
 while(bin.read((char*)&mask,8)){HM.push_back(mask);int W=0;for(int a=0;a<63;a++)if(mask>>a&1)W+=pc(points[a])==1?10:pc(points[a])==2?2:1;if(W==60)ix[mask]=h.size(),id.push_back(ci),h.push_back(mask);ci++;}assert(h.size()==462);
 ifstream all(string(av[1])+"/classes.txt");int d,w;array<int,7>v;while(all>>d>>w){for(int&x:v)all>>x;if(w!=48&&w!=46&&w!=45)continue;U m=0;for(int k=0;k<63;k++){int z=0;for(int j=0;j<7;j++)if(points[k]>>j&1)z+=v[j];if(z==d)m|=1ull<<k;}string nm=to_string(w)+"/";for(int x:v)nm+=to_string(x)+",";bad.push_back({nm,m});}
 int relax=-1;if(const char* v=getenv("RELAX_MASK")){int mask=atoi(v);relax=find(points.begin(),points.end(),mask)-points.begin();if(relax>=63)return 2;}
 vector<vector<int>>row(63);for(int j=0;j<(int)h.size();j++)for(U x=h[j];x;x&=x-1)row[__builtin_ctzll(x)].push_back(j);
 vector<A>seeds;ifstream nf(av[2]);string l;while(getline(nf,l)){stringstream s(l);int g,o,e,z;s>>g>>o>>e;A a;int k=0;for(int j=0;j<21;j++)if(e>>j&1)a[k++]=j;while(s>>z)a[k++]=ix.at(HM.at(z));if(k==25)seeds.push_back(a);}
 std::ofstream near1,near2;if(const char* p=getenv("SAVE_NEAR")){near1.open(string(p)+"1");near2.open(string(p)+"2");}set<vector<int>>saved;vector<int>fixedid;for(auto &x:bad){int k=find(HM.begin(),HM.end(),x.second)-HM.begin();fixedid.push_back(k);}vector<vector<pair<int,A>>>pool(bad.size());vector<int>glob(bad.size(),100),hist(65);int total=0;long long steps=0;
 auto permutation=[&](A a){array<int,7>p{0,1,2,3,4,5,6};for(int i=6;i>0;i--)swap(p[i],p[fr(i+1)]);array<int,63>dest;
  for(int j=0;j<63;j++){int m=0;for(int i=0;i<7;i++)if(points[j]>>i&1)m|=1<<p[i];dest[j]=lower_bound(points.begin(),points.end(),m)-points.begin();}
  for(int &q:a){U b=0;for(U z=h[q];z;z&=z-1)b|=1ull<<dest[__builtin_ctzll(z)];q=ix.at(b);}return a;};
 for(int run=0;run<runs;run++){int mode=run%bad.size(),N=25-(mode!=0),maxcuts=getenv("MAX_CUTS")?atoi(getenv("MAX_CUTS")):(relax<0?(mode?16:15):19);A a{};array<int,63>cov{},wt{};wt.fill(1);array<int,462>mul{},tab{};
  auto upd=[&](int j,int k){mul[j]+=k;for(U z=h[j];z;z&=z-1)cov[__builtin_ctzll(z)]+=k;};
  if(!pool[mode].empty()&&fr(5))a=pool[mode][fr(pool[mode].size())].second;
  else if(!seeds.empty()&&fr(5)){a=permutation(seeds[fr(seeds.size())]);for(int i=24;i>0;i--)swap(a[i],a[fr(i+1)]);}
  else for(int i=0;i<N;i++)a[i]=fr(h.size());
  int ne=0;for(int i=0;i<N;i++){if(fr(25)==0)a[i]=fr(h.size());if(a[i]<21&&(mul[a[i]]||ne>=maxcuts))a[i]=21+fr(441);upd(a[i],1);ne+=a[i]<21;}
  for(U z=bad[mode].second;z;z&=z-1)cov[__builtin_ctzll(z)]++;
  int best=10000,nidle=0;A ab=a;
  for(int at=0;at<it;at++,steps++){U b=0,equ=0,bs[5]{};int ob=0;for(int i=0;i<63;i++){U b0=1ull<<i;int need=10-(i==relax);if(cov[i]<need)b|=b0,ob+=need-cov[i];else if(cov[i]==need)equ|=b0;for(int g=0;g<5;g++)if(wt[i]>>g&1)bs[g]|=b0;}
   if(!ob){array<int,63>original{};for(int q=0;q<N;q++)for(int i=0;i<63;i++)original[i]+=h[a[q]]>>i&1;for(int i=0;i<63;i++)original[i]+=bad[mode].second>>i&1;for(int i=0;i<63;i++)assert(original[i]>=10-(i==relax));cout<<"WITNESS relaxed_mask "<<(relax<0?-1:points[relax])<<" mode "<<bad[mode].first<<" fixedmask "<<bad[mode].second<<" columns";for(int j=0;j<N;j++)cout<<' '<<id[a[j]];cout<<"\nCOUNTS";for(int x:original)cout<<' '<<x;cout<<endl;return 0;}
   if(ob<=2 && near1.is_open()){
       vector<int>vv;int cm=0;for(int j=0;j<N;j++)if(a[j]<21)cm|=1<<a[j];else vv.push_back(id[a[j]]);
       if(mode)vv.push_back(fixedid[mode]);sort(vv.begin(),vv.end());vv.insert(vv.begin(),cm);if(saved.insert(vv).second){auto &out=ob==1?near1:near2;out<<-1<<' '<<mode;for(int x:vv)out<<' '<<x;out<<endl;}
   }
   if(ob<best){best=ob;ab=a;nidle=0;if(ob<glob[mode]){glob[mode]=ob;cout<<"closest "<<ob<<" mode "<<bad[mode].first<<" cuts "<<ne<<" run "<<run<<" steps "<<steps<<endl;}}else nidle++;
   if(nidle>110+fr(110)){if(fr(4))a=ab;ne=0;cov.fill(0);mul.fill(0);for(U z=bad[mode].second;z;z&=z-1)cov[__builtin_ctzll(z)]++;for(int j=0;j<N;j++){if(!fr(7))a[j]=fr(462);if(a[j]<21&&(mul[a[j]]||ne>=maxcuts))a[j]=21+fr(441);upd(a[j],1);ne+=a[j]<21;}wt.fill(1);nidle=0;continue;}
   if(at%12==8){for(U z=b;z;z&=z-1){int i=__builtin_ctzll(z);wt[i]=min(30,wt[i]+1);}if(!fr(30))for(int&x:wt)x=max(1,x/2);}
   U z=b;int st=fr(pc(z));while(st--)z&=z-1;int r=__builtin_ctzll(z);auto wg=[&](U m){return pc(m&bs[0])+2*pc(m&bs[1])+4*pc(m&bs[2])+8*pc(m&bs[3])+16*pc(m&bs[4]);};
   int bj=-1,bv=-1,bscore=-1000,ties=0;bool full=!fr(8);int digs=full?N:4+fr(5);for(int k=0;k<digs;k++){int j=full?k:fr(N),old=a[j],base=wg((b|equ)&h[old]);U targets=b|(equ&h[old]);
    for(int q:row[r]){if(q==old||q<21&&(mul[q]||ne>=maxcuts&&old>=21))continue;int g=wg(h[q]&targets)-base;if(tab[q]>at&&g<=0)continue;if(g>bscore){bj=j;bv=q;bscore=g;ties=1;}else if(g==bscore&&fr(++ties)==0){bj=j;bv=q;}}
   }
   if(bj<0||!fr(90)){bj=fr(N);do bv=row[r][fr(row[r].size())];while(bv<21&&(mul[bv]||ne>=maxcuts&&a[bj]>=21));}
   int old=a[bj];tab[old]=at+3+fr(9);ne+=(bv<21)-(old<21);upd(old,-1);upd(bv,1);a[bj]=bv;
  }
  auto &p=pool[mode];if(p.size()<60||best<=p.back().first){p.emplace_back(best,ab);stable_sort(p.begin(),p.end(),[](auto&x,auto&y){return x.first<y.first;});if(p.size()>60)p.erase(p.begin()+45+fr(16));}
  hist[best]++;if((run+1)%2500==0){cout<<"runs "<<run+1<<" global";for(int g:glob)cout<<' '<<g;cout<<endl;}
 }cout<<"NO witness in this finite heuristic run, not a lower bound; steps="<<steps<<" minima";for(auto v:glob)cout<<' '<<v;cout<<endl;}

~~~~~~


<a id="item-bd9201b37731"></a>

### astra_max_plane/k10/graph_hotdual.cpp

~~~~~~cpp
// Hot-started LP as a search for integer duals only. Exact per-group maxima verify every deletion and exclusion.
#include <bits/stdc++.h>
#include "interfaces/highs_c_api.h"
using namespace std;using M=uint64_t;int pc(M x){return __builtin_popcountll(x);}struct Gr{int g,E;vector<int>d;};struct Pt{int e,cap,b;M s;};
struct Dual{vector<vector<int>>rows;vector<int>d;vector<vector<int>>col,tcol;vector<int>ids,typ;vector<int>keys;void*H=nullptr;int R,N,G;bool no=false;
 Dual(const vector<int>&cid,const vector<int>&ct,int T,const vector<M>&C,const Gr&gr,const vector<Pt>&P,int use){
  for(int z:cid)if(ct[z]>=0&&ct[z]<use){ids.push_back(z);typ.push_back(ct[z]);}N=ids.size();if(N==0){no=true;return;}G=use;tcol.resize(G);for(int j=0;j<N;j++)tcol[typ[j]].push_back(j);d=gr.d;
  rows.resize(63);for(int j=0;j<N;j++)for(M z=C[ids[j]];z;z&=z-1)rows[__builtin_ctzll(z)].push_back(j);
  // A nonzero restricted plane must be present in quantity sufficient to cover the recorded flat.
  const int h=25-gr.E;set<vector<int>> seen;
  for(auto& p:P){int room=p.cap-pc(gr.g&p.e);if(room<0){no=true;return;}if(room>4||room>=h)continue;
   vector<int>hit;for(int j=0;j<N;j++)if(C[ids[j]]&p.s)hit.push_back(j);
   if((int)hit.size()==N)continue;if(!seen.insert(hit).second)continue; // duplicate thresholds if any are harmless (a relaxation).
   rows.push_back(hit);d.push_back(h-room);
  }
  R=d.size();col.resize(N);for(int i=0;i<R;i++)for(auto j:rows[i])col[j].push_back(i);
  vector<double>co(R+G),lb(R+G,0),ub(R+G,1),rlo(N,-1e30),rup(N,0);for(int i=0;i<R;i++)co[i]=-d[i]-.0001*(1+i%4);
  for(int t=0;t<G;t++){ub[R+t]=R;co[R+t]=1.;keys.push_back(R+t);}
  vector<int>start,idx;vector<double>v;
  for(int i=0;i<R;i++){start.push_back(idx.size());for(int j:rows[i])idx.push_back(j),v.push_back(1);}
  for(int t=0;t<G;t++){start.push_back(idx.size());for(int j:tcol[t])idx.push_back(j),v.push_back(-1);}
  H=Highs_create();Highs_setBoolOptionValue(H,"output_flag",0);Highs_setStringOptionValue(H,"presolve","off");Highs_setIntOptionValue(H,"threads",1);Highs_setStringOptionValue(H,"solver","simplex");Highs_setIntOptionValue(H,"simplex_strategy",4);
  int rc=Highs_passLp(H,R+G,N,idx.size(),kHighsMatrixFormatColwise,kHighsObjSenseMinimize,0,co.data(),lb.data(),ub.data(),rlo.data(),rup.data(),start.data(),idx.data(),v.data());assert(rc==0);
 }
 ~Dual(){if(H)Highs_destroy(H);}
 bool solve(const vector<int>&counts,vector<vector<int>>&out){
  if(no)return false;
  vector<double>co(G),y(R+G);for(int j=0;j<G;j++){co[j]=counts[j]+1.e-7;if(counts[j]&&!tcol[j].size())return false;}
  Highs_changeColsCostBySet(H,G,keys.data(),co.data());Highs_run(H);Highs_getSolution(H,y.data(),nullptr,nullptr,nullptr);
  vector<long long>u(R);for(int r=0;r<R;r++)u[r]=isfinite(y[r])?max<long long>(0,min<long long>(10000000,llround(y[r]*1.e6))):0;
  long long need=inner_product(u.begin(),u.end(),d.begin(),0ll);vector<long long>score(N),mx(G,0);for(int j=0;j<N;j++)if(counts[typ[j]]){for(int i:col[j])score[j]+=u[i];mx[typ[j]]=max(mx[typ[j]],score[j]);}
  long long gap=-need;for(int t=0;t<G;t++)gap+=mx[t]*counts[t];if(gap<0)return false;out.resize(G);for(int j=0;j<N;j++)if(counts[typ[j]]&&mx[typ[j]]-score[j]<=gap)out[typ[j]].push_back(ids[j]);return true;
 }
};
int main(int ac,char**av){if(ac<7)return 2;string dir=av[1],pre=av[4];int mode=atoi(av[5]),shard=atoi(av[6]),mod=ac>7?atoi(av[7]):1;
 M lay[4]={};int v=0;for(int s=1;s<128;s++)if(pc(s)<=3)lay[pc(s)]|=1ull<<v++;vector<M>C;M m;ifstream ff(dir+"/nonedge.bin",ios::binary);while(ff.read((char*)&m,8))C.push_back(m);ifstream tf(av[2]);int T,q;tf>>T;
 map<array<int,3>,int>mp;for(int t=0;t<T;t++){array<int,3>a;for(int&i:a)tf>>i;mp[a]=t;}vector<int>ct(C.size(),-1);for(int j=0;j<(int)C.size();j++){array<int,3>a;for(int i=0;i<3;i++)a[i]=pc(C[j]&lay[i+1]);if(!mp.count(a))continue;int cost=60-10*a[0]-2*a[1]-a[2];if(cost>(mode==3?30:18)||mode==0&&cost)continue;ct[j]=mp[a];}
 vector<vector<vector<int>>>opt(22);tf>>q;for(int i=0;i<q;i++){int e,o,g;tf>>e>>o>>g;vector<int>x(T);for(int j=0;j<g;j++){int k;tf>>k;tf>>x[k];}assert((int)opt[e].size()==o);opt[e].push_back(x);}
 vector<Pt>P;{ifstream ff(dir+"/six10.parts");Pt p;while(ff>>p.e>>p.s>>p.cap>>p.b)P.push_back(p);}vector<Gr>GS;{ifstream ff(dir+"/six10.graphs");int i,o,n;Gr g;while(ff>>i>>g.g>>g.E>>o>>n){g.d.resize(63);for(int&v:g.d)ff>>v;GS.push_back(g);}}
 ifstream pp(av[3]);map<int,vector<int>>ops;int i,o;while(pp>>i>>o)ops[i].push_back(o);const int use=mode==0?6:T;
 ifstream cf(dir+"/coarse.in");ofstream fo(pre+".in"),log(pre+".log");int nall=0,remaining=0;while(cf>>i>>q){vector<int>ids(q);for(int&v:ids)cf>>v;if(i%mod!=shard||!ops.count(i))continue;Dual d(ids,ct,T,C,GS[i],P,use);int keep=0;for(int o:ops[i]){nall++;auto&cnt=opt[GS[i].E][o];vector<vector<int>>gg;if(!d.solve(cnt,gg))continue;int ng=count_if(cnt.begin(),cnt.end(),[](int x){return x!=0;});fo<<i<<' '<<o<<' '<<ng;for(int t=0;t<use;t++)if(cnt[t])fo<<' '<<t<<' '<<cnt[t]<<' '<<gg[t].size();for(auto&v:gg)for(auto s:v)fo<<' '<<s;fo<<'\n';keep++;remaining++;}log<<i<<" from "<<ops[i].size()<<" keep "<<keep<<endl;fo.flush();}
 cout<<"mode "<<mode<<" shard "<<shard<<" total "<<nall<<" remaining "<<remaining<<endl;
}

~~~~~~


<a id="item-c2e2b2902b45"></a>

### astra_max_plane/k10/graph_spectra.cpp

~~~~~~cpp
// Exact graph-conditioned layer, flat and signed-character capacities for the residual K=10 cover.
// Input raw list of graph-permitted columns and type frequencies (can be supersets). No float or random search.
#include <bits/stdc++.h>
using namespace std;using M=uint64_t;int pop(M x){return __builtin_popcountll(x);}
using PF=vector<pair<M,int>>;struct Feat{PF weighted;array<int,63> y{};array<int,4>lo,hi;};
M layer[4]={};int pts[63],lay[63];vector<Feat>F;set<array<int,63>>old;
void add(PF b){
 Feat a;a.weighted=b;a.lo.fill(INT_MAX);a.hi={};for(int j=0;j<63;j++){int s=0;for(auto [m,w]:b)if(m>>j&1)s+=w;a.y[j]=s;a.lo[lay[j]]=min(a.lo[lay[j]],s);a.hi[lay[j]]=max(a.hi[lay[j]],s);}
 if(old.insert(a.y).second)F.push_back(a);}
int dimw(int d,int k){int W[7][7]={{},{60},{30,30},{20,10,20},{15,5,5,15},{12,3,2,3,12},{10,2,1,1,2,10}};return W[d][k-1];}
void initF(){
 int j=0;for(int s=1;s<128;s++)if(pop(s)<=3){pts[j]=s;lay[j]=pop(s);layer[lay[j]]|=1ull<<j;j++;}
 for(int j=0;j<63;j++)add({{1ull<<j,1}});
 for(int h=1;h<128;h++)if(!(pop(h)%2)){M om=0;for(int j=0;j<63;j++)if(pop(h&pts[j])%2)om|=1ull<<j;
  for(int e=1;e<8;e++){M q=0;for(int z=1;z<=3;z++)if(e>>(z-1)&1)q|=om&layer[z];add({{q,1}});}
 }
 array<int,7> a{};auto part=[&](auto&&self,int i,int n)->void{if(i<7){for(int v=0;v<=n;v++){a[i]=v;self(self,i+1,max(n,v+1));}return;}if(n<2||n>=7)return;
 M laws[4]={};for(int j=0;j<63;j++){int s=pts[j],v=0,u=0;for(int k=0;k<7;k++){if(s>>k&1)v|=1<<a[k];else u|=1<<a[k];}if(v&u)continue;int l=min(pop(v),pop(u));laws[l]|=1ull<<j;}
 PF p,l;for(int i=1;i<=n/2;i++){p.push_back({laws[i],dimw(n-1,i)});l.push_back({laws[i],1});add({{laws[i],1}});}add(p);add(l);
 };part(part,1,1);
}
int main(int ac,char**av){if(ac<5)return 2;initF();string dir=av[1];int mode=atoi(av[4]);vector<M>col;M v;ifstream bin(dir+"/nonedge.bin",ios::binary);while(bin.read((char*)&v,8))col.push_back(v);assert(col.size()==223538);
 ifstream tf(av[2]);int T,ng;tf>>T;vector<array<int,3>>typ(T);map<array<int,3>,int>tid;for(int j=0;j<T;j++){for(int&k:typ[j])tf>>k;tid[typ[j]]=j;}
 vector<int>cs(col.size(),-1);vector<vector<unsigned char>>w(col.size());int F0=F.size();
 for(int ix=0;ix<(int)col.size();ix++){M x=col[ix];array<int,3>t;for(int l=1;l<=3;l++)t[l-1]=pop(x&layer[l]);auto it=tid.find(t);if(it==tid.end())continue;int tt=it->second;cs[ix]=tt;int cost=60-10*t[0]-2*t[1]-t[2];if((mode==0&&cost)||(mode>=1&&cost>(mode==3?30:18)))continue;
  auto&f=w[ix];f.reserve(F0);for(auto&A:F){int v=0;for(auto [m,y]:A.weighted)v+=y*pop(x&m);assert(v<=255);f.push_back(v);}}
 tf>>ng;using Entry=pair<int,vector<pair<int,int>>>;vector<vector<Entry>> opt(22);for(int v=0;v<ng;v++){
  int en,op,K;tf>>en>>op>>K;vector<pair<int,int>>z;int non=0,co=0;for(int i=0;i<K;i++){int t,x;tf>>t>>x;z.emplace_back(t,x);int c=60-10*typ[t][0]-2*typ[t][1]-typ[t][2];if(c)non+=x,co+=c*x;}
  if(mode==0&&non||mode==1&&(non!=1||co>18)||mode==2&&(non>1||co>18))continue;opt[en].push_back({op,z});
 }
 ifstream gf(dir+"/six10.graphs"),cf(dir+"/coarse.in");int id,g,E,m,n;struct Gr{int E;array<int,63>d;};vector<Gr>gg;
 while(gf>>id>>g>>E>>m>>n){Gr x;x.E=E;for(int&t:x.d)gf>>t;gg.push_back(x);}
 ofstream out(av[3]);long long nraw=0,npass=0;int ngpass=0;while(cf>>id>>n){auto gr=gg[id];vector<vector<int>>C(T);for(int i=0;i<n;i++){int j;cf>>j;if(!w[j].empty())C[cs[j]].push_back(j);}
 vector<array<short,2>> MM;MM.resize(T*F0,{256,-1});for(int t=0;t<T;t++)for(int j:C[t])for(int f=0;f<F0;f++){auto&y=MM[t*F0+f];y[0]=min(y[0],short(w[j][f]));y[1]=max(y[1],short(w[j][f]));}
 vector<int>dy(F0);array<int,4>D{};for(int i=0;i<63;i++)D[lay[i]]+=gr.d[i];for(int f=0;f<F0;f++)dy[f]=inner_product(gr.d.begin(),gr.d.end(),F[f].y.begin(),0);
 int gp=0;for(auto&[o,types]:opt[gr.E]){nraw++;bool ok=true;array<int,4>ex{};for(int l=1;l<=3;l++)ex[l]=-D[l];for(auto [t,c]:types){if(C[t].empty()){ok=false;break;}for(int l=1;l<=3;l++)ex[l]+=c*typ[t][l-1];}if(!ok||min({ex[1],ex[2],ex[3]})<0)continue;
 for(int f=0;f<F0;f++){int l=0,r=0,lo=dy[f],hi=dy[f];for(int i=1;i<=3;i++)lo+=ex[i]*F[f].lo[i],hi+=ex[i]*F[f].hi[i];for(auto [t,c]:types){auto& a=MM[t*F0+f];l+=c*a[0];r+=c*a[1];}if(r<lo||hi<l){ok=false;break;}}
 if(ok){out<<id<<" "<<o<<"\n";npass++;gp++;}}
 ngpass+=bool(gp);
 }cout<<"mode="<<mode<<" features="<<F0<<" all_graph_type_pairs="<<nraw<<" interval_survivors="<<npass<<" graphs="<<ngpass<<endl;}

~~~~~~


<a id="item-32976e73c023"></a>

### astra_max_plane/k10/k16_mixed_stage.py

~~~~~~py
#!/usr/bin/env python3
"""Postprocess completed graph_hotdual rows, using the already-proved single nonunit rule
to narrow 16-cut types, then apply exact independent aggregate split moments + integer DFS.
Usage: python k16_mixed_stage.py /path/to/aug16 /path/to/bin output-directory nodes"""
from pathlib import Path
import os,subprocess,sys,collections,json
A,B,O=map(lambda s:Path(s).resolve(),sys.argv[1:4]);O.mkdir(parents=True,exist_ok=True);nodes=int(sys.argv[4])
def run(args,name): 
 p=subprocess.run(list(map(str,args)),cwd=O,text=True,capture_output=True,check=True);(O/(name+'.log')).write_text(p.stdout+'\n'+p.stderr);return p.stdout
for fn in ('nonedge.bin','six10.graphs','six10.parts','six10.cols'):
 if not (O/fn).exists():(O/fn).symlink_to(A/fn)
gdone={int(l.split()[0]) for l in (A/'hot.log').read_text().splitlines()}
T=iter((A/'typeops').read_text().splitlines());n=int(next(T));C=[60-sum(a*b for a,b in zip(map(int,next(T).split()),(10,2,1))) for i in range(n)]
GL={int(s[0]):int(s[2]) for l in (A/'six10.graphs').read_text().splitlines() if (s:=l.split())}
stats=collections.Counter();o=open(O/'raw.in','w')
for l in (A/'hot.in').read_text().splitlines():
 row=list(map(int,l.split()));i,j,r=row[:3]
 if i not in gdone or GL[i]!=16:continue
 typ=row[3:3+3*r:3];cnt=row[4:3+3*r:3];bad=[C[t] for t,m in zip(typ,cnt) if C[t] for _ in range(m)]
 if len(bad)!=1 or bad[0] not in (12,14,15):continue
 print(l,file=o);stats[i]+=1
o.close();print('complete graph-hotdual rows',sorted(gdone),'mixed-survivors',dict(stats),flush=True)
print(run([B/'sig_moments','six10','raw.in','mom.in',1],'moment').strip(),flush=True)
print(run([B/'sig_mcut_cross','six10','mom.in','mom.rows',48],'rows').strip(),flush=True)
s=run([B/'sig_search_cut',10,25,'six10','mom.in',nodes,'mom.rows'],'dfs')
print(s.splitlines()[-1],flush=True);unknown=[l for l in s.splitlines() if ' closed 0 ' in l];print('open records:',len(unknown),flush=True);(O/'open.log').write_text('\n'.join(unknown)+'\n')

~~~~~~


<a id="item-ecbc8a0d48ea"></a>

### astra_max_plane/k10/k16_restricted.py

~~~~~~py
#!/usr/bin/env python3
"""Filter all exact degree/profile input *before* HiGHS, using single allowed deficit 12,14,15.
No reliability of float LP is assumed. All candidate records use exact per-column-rechecked weights."""
from pathlib import Path
import os,sys,struct,collections,subprocess
A,B,O=map(lambda s:Path(s).resolve(),sys.argv[1:4]);O.mkdir(parents=True,exist_ok=True)
for fn in ('nonedge.bin','six10.graphs','six10.parts','six10.cols','typeops'):
 if not (O/fn).exists():(O/fn).symlink_to(A/fn)
c=open(A/'nonedge.bin','rb').read();cols=struct.unpack('<'+'Q'*(len(c)//8),c);S=[s for s in range(1,128) if s.bit_count()<=3];layers=[sum(1<<i for i,x in enumerate(S) if x.bit_count()==k) for k in (1,2,3)]
unit=lambda v: 60-sum(a*(v&l).bit_count() for a,l in zip((10,2,1),layers))
ok={j for j,c in enumerate(cols) if unit(c) in (0,12,14,15)};print('non-cut columns allowed',len(ok),flush=True)
with (O/'coarse.in').open('w') as f:
 for l in (A/'coarse.in').read_text().splitlines():
  v=list(map(int,l.split()));C=[j for j in v[2:] if j in ok];assert v[1]==len(v)-2;print(v[0],len(C),*C,file=f)
T=iter((A/'typeops').read_text().splitlines());nt=int(next(T));dif=[60-sum(a*b for a,b in zip(map(int,next(T).split()),(10,2,1))) for i in range(nt)];n=int(next(T));opts={}
for _ in range(n):
 a=list(map(int,next(T).split()));e,i,g=a[:3];bad=[dif[t] for t,k in zip(a[3::2],a[4::2]) if dif[t] for _ in range(k)];opts[e,i]=bad in ([12],[14],[15])
G={int(a[0]):int(a[2]) for l in (A/'six10.graphs').read_text().splitlines() if (a:=l.split())}
P=[]
for l in (A/'all-pair').read_text().splitlines():
 i,j=map(int,l.split())
 if opts[G[i],j]:P.append((i,j))
(O/'all-pair').write_text(''.join(f'{i} {j}\n' for i,j in P));print('eligible graph-profile keys',len(P),'in',len(set(i for i,j in P)),'graphs',flush=True)
pr=subprocess.run([B/'graph_hotdual','.',O/'typeops',O/'all-pair',O/'hot', '3','0','1'],cwd=O,text=True,capture_output=True,check=True);print(pr.stdout,flush=True)
out=subprocess.run([sys.executable,Path(__file__).with_name('k16_mixed_stage.py').resolve(),O,B,O/'verify',sys.argv[4] if len(sys.argv)>4 else '12000'],check=True);print('MIXED STAGE COMPLETED; inspect open records and WITNESS before conclusion',flush=True)

~~~~~~


<a id="item-28256a1da9d2"></a>

### astra_max_plane/k10/live_primal.cpp

~~~~~~cpp
// Research heuristic only. It never certifies a lower bound. Check emitted solutions on original 63 rows.
// Modes fix one representative nonunit using all simultaneous S7 symmetries; all other slots free.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using A=array<int,25>;uint64_t rng=712983125476897ull;U rr(){rng^=rng<<7;rng^=rng>>9;return rng;}int pc(U x){return __builtin_popcountll(x);}int fr(int n){return rr()%n;}
int main(int ac,char**av){if(ac<5)return 2;int runs=atoi(av[3]),it=atoi(av[4]);if(ac>5)rng^=strtoull(av[5],0,0);
 vector<int>points;for(int i=1;i<128;i++)if(pc(i)<=3)points.push_back(i);vector<U>h;map<U,int>ix;vector<int>id;vector<pair<string,U>>bad{{"pure",0}};
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){U m=0;for(int t=0;t<63;t++)if(pc(points[t]&((1<<i)|(1<<j)))==1)m|=1ull<<t;ix[m]=h.size();id.push_back(-1-(int)h.size());h.push_back(m);}
 ifstream bin(string(av[1])+"/nonedge.bin",ios::binary);U mask;int ci=0;vector<U>HM;
 while(bin.read((char*)&mask,8)){HM.push_back(mask);int W=0;for(int a=0;a<63;a++)if(mask>>a&1)W+=pc(points[a])==1?10:pc(points[a])==2?2:1;if(W==60)ix[mask]=h.size(),id.push_back(ci),h.push_back(mask);ci++;}assert(h.size()==462);
 ifstream all(string(av[1])+"/classes.txt");int d,w;array<int,7>v;while(all>>d>>w){for(int&x:v)all>>x;if(w!=48&&w!=46&&w!=45)continue;U m=0;for(int k=0;k<63;k++){int z=0;for(int j=0;j<7;j++)if(points[k]>>j&1)z+=v[j];if(z==d)m|=1ull<<k;}string nm=to_string(w)+"/";for(int x:v)nm+=to_string(x)+",";bad.push_back({nm,m});}
 int relax=-1;if(const char* v=getenv("RELAX_MASK")){int mask=atoi(v);relax=find(points.begin(),points.end(),mask)-points.begin();if(relax>=63)return 2;}
 auto getg=[&](U m){
  if(!m)return 0;int g0=0;for(int g=1;g<128;g++)if(pc(g)==4||pc(g)==6){
   bool ok=true;for(U x=m;x;x&=x-1)if(!(pc(points[__builtin_ctzll(x)]&g)&1)){ok=false;break;}
   if(ok){if(g0)return 0;g0=g;}
  }return g0;};
 vector<int>ga(462),gb(bad.size());for(int j=21;j<462;j++){ga[j]=getg(h[j]);assert(ga[j]);}for(int j=1;j<(int)bad.size();j++){gb[j]=getg(bad[j].second);assert(gb[j]);}
 vector<unsigned char>forbid(1<<21);set<int>badgraph{311,307,612,920,914,808};if(const char *z=getenv("EXCLUDE_GRAPHS")){stringstream g(z);int a;while(g>>a)badgraph.insert(a);}
 vector<pair<int,int>>ee;int ei[7][7];for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)ei[i][j]=ei[j][i]=ee.size(),ee.emplace_back(i,j);
 ifstream gf(string(av[1])+"/six10.graphs");string gl;while(getline(gf,gl)){stringstream g(gl);int k,m;g>>k>>m;if(!badgraph.count(k))continue;array<int,7>pr{0,1,2,3,4,5,6};do{int mm=0;for(int j=0;j<21;j++)if(m>>j&1)mm|=1<<ei[pr[ee[j].first]][pr[ee[j].second]];forbid[mm]=1;}while(next_permutation(pr.begin(),pr.end()));}
 vector<vector<int>>row(63);for(int j=0;j<(int)h.size();j++)for(U x=h[j];x;x&=x-1)row[__builtin_ctzll(x)].push_back(j);
 vector<A>seeds;ifstream nf(av[2]);string l;while(getline(nf,l)){stringstream s(l);int g,o,e,z;s>>g>>o>>e;A a;int k=0;for(int j=0;j<21;j++)if(e>>j&1)a[k++]=j;while(s>>z)a[k++]=ix.at(HM.at(z));if(k==25)seeds.push_back(a);}
 std::ofstream near1,near2;if(const char* p=getenv("SAVE_NEAR")){near1.open(string(p)+"1");near2.open(string(p)+"2");}set<vector<int>>saved;vector<int>fixedid;for(auto &x:bad){int k=find(HM.begin(),HM.end(),x.second)-HM.begin();fixedid.push_back(k);}vector<vector<pair<int,A>>>pool(bad.size());vector<int>glob(bad.size(),100),hist(65);int total=0;long long steps=0;
 auto permutation=[&](A a){array<int,7>p{0,1,2,3,4,5,6};for(int i=6;i>0;i--)swap(p[i],p[fr(i+1)]);array<int,63>dest;
  for(int j=0;j<63;j++){int m=0;for(int i=0;i<7;i++)if(points[j]>>i&1)m|=1<<p[i];dest[j]=lower_bound(points.begin(),points.end(),m)-points.begin();}
  for(int &q:a){U b=0;for(U z=h[q];z;z&=z-1)b|=1ull<<dest[__builtin_ctzll(z)];q=ix.at(b);}return a;};
 for(int run=0;run<runs;run++){int mode=run%bad.size(),N=25-(mode!=0),maxcuts=getenv("MAX_CUTS")?atoi(getenv("MAX_CUTS")):(relax<0?(mode?16:15):19);A a{};array<int,63>cov{},wt{};wt.fill(1);array<int,462>mul{},tab{};array<int,128>gm{};if(mode)gm[gb[mode]]++;
  int Cm=0;auto upd=[&](int j,int k){if(j<21)Cm^=1<<j;mul[j]+=k;gm[ga[j]]+=k;for(U z=h[j];z;z&=z-1)cov[__builtin_ctzll(z)]+=k;};
  if(!pool[mode].empty()&&fr(5))a=pool[mode][fr(pool[mode].size())].second;
  else if(!seeds.empty()&&fr(5)){a=permutation(seeds[fr(seeds.size())]);for(int i=24;i>0;i--)swap(a[i],a[fr(i+1)]);}
  else for(int i=0;i<N;i++)a[i]=fr(h.size());
  int ne=0;for(int i=0;i<N;i++){if(fr(25)==0)a[i]=fr(h.size());while((a[i]<21&&(mul[a[i]]||ne>=maxcuts))||(ga[a[i]]&&gm[ga[a[i]]]>=2))a[i]=21+fr(441);upd(a[i],1);ne+=a[i]<21;}
  for(U z=bad[mode].second;z;z&=z-1)cov[__builtin_ctzll(z)]++;
  int best=10000,nidle=0;A ab=a;
  for(int at=0;at<it;at++,steps++){U b=0,equ=0,bs[5]{};int ob=0;for(int i=0;i<63;i++){U b0=1ull<<i;int need=10-(i==relax);if(cov[i]<need)b|=b0,ob+=need-cov[i];else if(cov[i]==need)equ|=b0;for(int g=0;g<5;g++)if(wt[i]>>g&1)bs[g]|=b0;}
   if(!ob){array<int,63>original{};for(int q=0;q<N;q++)for(int i=0;i<63;i++)original[i]+=h[a[q]]>>i&1;for(int i=0;i<63;i++)original[i]+=bad[mode].second>>i&1;for(int i=0;i<63;i++)assert(original[i]>=10-(i==relax));cout<<"WITNESS relaxed_mask "<<(relax<0?-1:points[relax])<<" mode "<<bad[mode].first<<" fixedmask "<<bad[mode].second<<" columns";for(int j=0;j<N;j++)cout<<' '<<id[a[j]];cout<<"\nCOUNTS";for(int x:original)cout<<' '<<x;cout<<endl;return 0;}
   if(forbid[Cm])ob+=5;
   if(ob<=2 && near1.is_open()){
       vector<int>vv;int cm=0;for(int j=0;j<N;j++)if(a[j]<21)cm|=1<<a[j];else vv.push_back(id[a[j]]);
       if(mode)vv.push_back(fixedid[mode]);sort(vv.begin(),vv.end());vv.insert(vv.begin(),cm);if(saved.insert(vv).second){auto &out=ob==1?near1:near2;out<<-1<<' '<<mode;for(int x:vv)out<<' '<<x;out<<endl;}
   }
   if(ob<best){best=ob;ab=a;nidle=0;if(ob<glob[mode]){glob[mode]=ob;cout<<"closest "<<ob<<" mode "<<bad[mode].first<<" cuts "<<ne<<" run "<<run<<" steps "<<steps<<endl;}}else nidle++;
   if(nidle>110+fr(110)){if(fr(4))a=ab;ne=0;Cm=0;cov.fill(0);mul.fill(0);gm.fill(0);if(mode)gm[gb[mode]]++;for(U z=bad[mode].second;z;z&=z-1)cov[__builtin_ctzll(z)]++;for(int j=0;j<N;j++){if(!fr(7))a[j]=fr(462);while((a[j]<21&&(mul[a[j]]||ne>=maxcuts))||(ga[a[j]]&&gm[ga[a[j]]]>=2))a[j]=21+fr(441);upd(a[j],1);ne+=a[j]<21;}wt.fill(1);nidle=0;continue;}
   if(at%12==8){for(U z=b;z;z&=z-1){int i=__builtin_ctzll(z);wt[i]=min(30,wt[i]+1);}if(!fr(30))for(int&x:wt)x=max(1,x/2);}
   U z=b;int st=fr(pc(z));while(st--)z&=z-1;int r=__builtin_ctzll(z);auto wg=[&](U m){return pc(m&bs[0])+2*pc(m&bs[1])+4*pc(m&bs[2])+8*pc(m&bs[3])+16*pc(m&bs[4]);};
   int bj=-1,bv=-1,bscore=-1000,ties=0;bool full=!fr(8);int digs=full?N:4+fr(5);for(int k=0;k<digs;k++){int j=full?k:fr(N),old=a[j],base=wg((b|equ)&h[old]);U targets=b|(equ&h[old]);
    for(int q:row[r]){if(q==old||(ga[q]&&ga[q]!=ga[old]&&gm[ga[q]]>=2)||q<21&&(mul[q]||ne>=maxcuts&&old>=21))continue;int mc=Cm^(old<21?1<<old:0)^(q<21?1<<q:0);if(forbid[mc]&&!forbid[Cm])continue;int g=wg(h[q]&targets)-base+4*(int(forbid[Cm])-int(forbid[mc]));if(tab[q]>at&&g<=0)continue;if(g>bscore){bj=j;bv=q;bscore=g;ties=1;}else if(g==bscore&&fr(++ties)==0){bj=j;bv=q;}}
   }
   if(bj<0||!fr(90)){bj=fr(N);do bv=row[r][fr(row[r].size())];while((bv<21&&(mul[bv]||ne>=maxcuts&&a[bj]>=21))||(ga[bv]&&ga[bv]!=ga[a[bj]]&&gm[ga[bv]]>=2)||(!forbid[Cm]&&forbid[Cm^(a[bj]<21?1<<a[bj]:0)^(bv<21?1<<bv:0)]));}
   int old=a[bj];tab[old]=at+3+fr(9);ne+=(bv<21)-(old<21);upd(old,-1);upd(bv,1);a[bj]=bv;
  }
  auto &p=pool[mode];if(p.size()<60||best<=p.back().first){p.emplace_back(best,ab);stable_sort(p.begin(),p.end(),[](auto&x,auto&y){return x.first<y.first;});if(p.size()>60)p.erase(p.begin()+45+fr(16));}
  hist[best]++;if((run+1)%2500==0){cout<<"runs "<<run+1<<" global";for(int g:glob)cout<<' '<<g;cout<<endl;}
 }cout<<"NO witness in this finite heuristic run, not a lower bound; steps="<<steps<<" minima";for(auto v:glob)cout<<' '<<v;cout<<endl;}

~~~~~~


<a id="item-8139f4b7a21b"></a>

### astra_max_plane/k10/local7.cpp

~~~~~~cpp
// Exact seven-row local-cover support filter. It only deletes proven-infeasible patterns;
// a bounded local search returns "possible" when unfinished. No full cover concluded from local checks.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;int pc(U x){return __builtin_popcountll(x);}using D=array<int,7>;
struct Orb{int E;array<int,7>ind;U reach;};struct G{int graph;D dummy;vector<int>d;};
struct Group{int n,typ;vector<int>ids;};
int CAP=1300;long long nn=0;vector<U>A;vector<Orb>flat;vector<G>graphs;vector<vector<unsigned char>>projTab;int Nall=0;
struct Local{vector<vector<int>> pat;vector<int>ct;array<array<int,128>,12>mx;vector<vector<signed char>> wl;unordered_set<string>no;int nodes=0,maskall;D orig;
 int check(vector<int>n,D d){
  if(++nodes>CAP)return 1;int mask=0;for(int i=0;i<7;i++)if(d[i]>0)mask|=1<<i;if(!mask)return 1;
  string key;for(int v:n)key.push_back(char(v));for(int v:d)key.push_back(char(max(0,v)));if(no.count(key))return 0;
  int best=INT_MAX,B=mask;for(int u=mask;u;u=(u-1)&mask){int h=0;for(int i=0;i<7;i++)if(u>>i&1)h+=d[i];for(int g=0;g<(int)n.size();g++)h-=n[g]*mx[g][u];if(h>0){no.insert(key);return 0;}int tight=-h;if(tight<best){best=tight;B=u;}}
  int pos=-1,bestpat=1000;vector<int>choices;
  for(int g=0;g<(int)n.size();g++)if(n[g]){
   vector<int>opts;for(int p:pat[g])if(mx[g][B]-pc(p&B)<=best){int v=p&mask;bool keep=true;for(int r:opts)if((r&v)==v){keep=false;break;}if(keep){opts.erase(remove_if(opts.begin(),opts.end(),[&](int r){return (r&v)==r;}),opts.end());opts.push_back(v);}}
   if(opts.empty()){no.insert(key);return 0;}if((int)opts.size()<bestpat){bestpat=opts.size();choices=opts;pos=g;}
  }
  if(pos<0){no.insert(key);return 0;}n[pos]--;sort(choices.begin(),choices.end(),[&](int a,int b){int delta=0;for(int i=0;i<7;i++)delta+=d[i]*((a>>i&1)-(b>>i&1));return delta>0;});
  for(int p:choices){D e=d;for(int i=0;i<7;i++)if(p>>i&1)e[i]=max(0,e[i]-1);if(check(n,e))return 1;}no.insert(key);return 0;
 }
 Local(const vector<Group>&gr,const Orb&f,int F,D d){
  orig=d;for(auto&g:gr){array<bool,128>ok{};for(int x:g.ids)ok[projTab[x][F]]=true;vector<int>opts;for(int i=0;i<128;i++)if(ok[i]){bool keep=true;for(int j=i+1;j<128;j++)if(ok[j]&&(j&i)==i){keep=false;break;}if(keep)opts.push_back(i);}int h=pat.size();pat.push_back(opts);ct.push_back(g.n);wl.push_back(vector<signed char>(128,-1));mx[h]={};for(int u=0;u<128;u++)for(int x:opts)mx[h][u]=max(mx[h][u],pc(u&x));}
 }
 bool base(){nodes=0;return check(ct,orig);}
 bool can(int g,int p){int&unused=nodes;(void)unused;auto&v=wl[g][p];if(v>=0)return v;auto c=ct;c[g]--;auto d=orig;for(int i=0;i<7;i++)if(p>>i&1)d[i]=max(0,d[i]-1);nodes=0;return v=check(c,d);}
};
int main(int ac,char**av){if(ac<6)return 2;string dir=av[1];int top=atoi(av[4]);CAP=atoi(av[5]);U m;{ifstream s(dir+"/nonedge.bin",ios::binary);while(s.read((char*)&m,8))A.push_back(m);}
 {ifstream ff(dir+"/six10.parts");int e,c,b;while(ff>>e>>m>>c>>b){if(b!=4||pc(m)!=7)continue;Orb f{};f.E=e;f.reach=m;int j=0;for(auto v=m;v;v&=v-1)f.ind[j++]=__builtin_ctzll(v);flat.push_back(f);}}
 {ifstream ff(dir+"/six10.graphs");int i,g,E,o,n;while(ff>>i>>g>>E>>o>>n){G a;a.graph=g;a.d.resize(63);for(auto&v:a.d)ff>>v;graphs.push_back(a);}}
 string l;ifstream ii(av[2]);ofstream oo(av[3]);int all=0,kept=0,removed=0,before=0;projTab.resize(A.size());
 while(getline(ii,l)){stringstream si(l);int id,op,n;si>>id>>op>>n;vector<Group>gr(n);for(auto&g:gr){int k;si>>g.typ>>g.n>>k;g.ids.resize(k);}for(auto&g:gr)for(int&x:g.ids){si>>x;if(projTab[x].empty()){auto &P=projTab[x];P.resize(flat.size());for(int f=0;f<(int)P.size();f++){int t=0;for(int j=0;j<7;j++)if(A[x]>>flat[f].ind[j]&1)t|=1<<j;P[f]=t;}}}assert(si);int gmask=graphs[id].graph;auto &d=graphs[id].d;int nb=0;for(auto&g:gr)nb+=g.ids.size();
  vector<pair<int,int>>rank;for(int h=0;h<(int)flat.size();h++){auto &f=flat[h];int score=pc(gmask&f.E)*60;for(int j:f.ind)score+=d[j]*d[j];rank.push_back({-score,h});}sort(rank.begin(),rank.end());bool ok=true;
  for(int k=0;k<min(top,(int)rank.size());k++){int h=rank[k].second;D a;for(int j=0;j<7;j++)a[j]=d[flat[h].ind[j]];Local y(gr,flat[h],h,a);if(!y.base()){ok=false;break;}
   for(int t=0;t<n;t++){auto &v=gr[t].ids;v.erase(remove_if(v.begin(),v.end(),[&](int j){return !y.can(t,projTab[j][h]);}),v.end());if(v.empty()){ok=false;break;}}if(!ok)break;}
  if(ok){oo<<id<<' '<<op<<' '<<n;int na=0;for(auto&g:gr){oo<<' '<<g.typ<<' '<<g.n<<' '<<g.ids.size();na+=g.ids.size();}for(auto&g:gr)for(int j:g.ids)oo<<' '<<j;oo<<'\n';removed+=nb-na;kept++;}before+=nb;all++;}cout<<all<<" profiles; "<<kept<<" local survivors; columns removed in survivors "<<removed<<" of original total "<<before<<endl;}

~~~~~~


<a id="item-820ce17d9e0a"></a>

### astra_max_plane/k10/packed_primal.cpp

~~~~~~cpp
// Research heuristic only. It never certifies a lower bound. Check emitted solutions on original 63 rows.
// Modes fix one representative nonunit using all simultaneous S7 symmetries; all other slots free.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using A=array<int,25>;uint64_t rng=712983125476897ull;U rr(){rng^=rng<<7;rng^=rng>>9;return rng;}int pc(U x){return __builtin_popcountll(x);}int fr(int n){return rr()%n;}
int main(int ac,char**av){if(ac<5)return 2;int runs=atoi(av[3]),it=atoi(av[4]);if(ac>5)rng^=strtoull(av[5],0,0);
 vector<int>points;for(int i=1;i<128;i++)if(pc(i)<=3)points.push_back(i);vector<U>h;map<U,int>ix;vector<int>id;vector<pair<string,U>>bad{{"pure",0}};
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){U m=0;for(int t=0;t<63;t++)if(pc(points[t]&((1<<i)|(1<<j)))==1)m|=1ull<<t;ix[m]=h.size();id.push_back(-1-(int)h.size());h.push_back(m);}
 ifstream bin(string(av[1])+"/nonedge.bin",ios::binary);U mask;int ci=0;vector<U>HM;
 while(bin.read((char*)&mask,8)){HM.push_back(mask);int W=0;for(int a=0;a<63;a++)if(mask>>a&1)W+=pc(points[a])==1?10:pc(points[a])==2?2:1;if(W==60)ix[mask]=h.size(),id.push_back(ci),h.push_back(mask);ci++;}assert(h.size()==462);
 ifstream all(string(av[1])+"/classes.txt");int d,w;array<int,7>v;while(all>>d>>w){for(int&x:v)all>>x;if(w!=48&&w!=46&&w!=45)continue;U m=0;for(int k=0;k<63;k++){int z=0;for(int j=0;j<7;j++)if(points[k]>>j&1)z+=v[j];if(z==d)m|=1ull<<k;}string nm=to_string(w)+"/";for(int x:v)nm+=to_string(x)+",";bad.push_back({nm,m});}
 int relax=-1;if(const char* v=getenv("RELAX_MASK")){int mask=atoi(v);relax=find(points.begin(),points.end(),mask)-points.begin();if(relax>=63)return 2;}
 auto getg=[&](U m){
  if(!m)return 0;int g0=0;for(int g=1;g<128;g++)if(pc(g)==4||pc(g)==6){
   bool ok=true;for(U x=m;x;x&=x-1)if(!(pc(points[__builtin_ctzll(x)]&g)&1)){ok=false;break;}
   if(ok){if(g0)return 0;g0=g;}
  }return g0;};
 vector<int>ga(462),gb(bad.size());for(int j=21;j<462;j++){ga[j]=getg(h[j]);assert(ga[j]);}for(int j=1;j<(int)bad.size();j++){gb[j]=getg(bad[j].second);assert(gb[j]);}
 vector<vector<int>>row(63);for(int j=0;j<(int)h.size();j++)for(U x=h[j];x;x&=x-1)row[__builtin_ctzll(x)].push_back(j);
 vector<A>seeds;ifstream nf(av[2]);string l;while(getline(nf,l)){stringstream s(l);int g,o,e,z;s>>g>>o>>e;A a;int k=0;for(int j=0;j<21;j++)if(e>>j&1)a[k++]=j;while(s>>z)a[k++]=ix.at(HM.at(z));if(k==25)seeds.push_back(a);}
 std::ofstream near1,near2;if(const char* p=getenv("SAVE_NEAR")){near1.open(string(p)+"1");near2.open(string(p)+"2");}set<vector<int>>saved;vector<int>fixedid;for(auto &x:bad){int k=find(HM.begin(),HM.end(),x.second)-HM.begin();fixedid.push_back(k);}vector<vector<pair<int,A>>>pool(bad.size());vector<int>glob(bad.size(),100),hist(65);int total=0;long long steps=0;
 auto permutation=[&](A a){array<int,7>p{0,1,2,3,4,5,6};for(int i=6;i>0;i--)swap(p[i],p[fr(i+1)]);array<int,63>dest;
  for(int j=0;j<63;j++){int m=0;for(int i=0;i<7;i++)if(points[j]>>i&1)m|=1<<p[i];dest[j]=lower_bound(points.begin(),points.end(),m)-points.begin();}
  for(int &q:a){U b=0;for(U z=h[q];z;z&=z-1)b|=1ull<<dest[__builtin_ctzll(z)];q=ix.at(b);}return a;};
 for(int run=0;run<runs;run++){int mode=run%bad.size(),N=25-(mode!=0),maxcuts=getenv("MAX_CUTS")?atoi(getenv("MAX_CUTS")):(relax<0?(mode?16:15):19);A a{};array<int,63>cov{},wt{};wt.fill(1);array<int,462>mul{},tab{};array<int,128>gm{};if(mode)gm[gb[mode]]++;
  auto upd=[&](int j,int k){mul[j]+=k;gm[ga[j]]+=k;for(U z=h[j];z;z&=z-1)cov[__builtin_ctzll(z)]+=k;};
  if(!pool[mode].empty()&&fr(5))a=pool[mode][fr(pool[mode].size())].second;
  else if(!seeds.empty()&&fr(5)){a=permutation(seeds[fr(seeds.size())]);for(int i=24;i>0;i--)swap(a[i],a[fr(i+1)]);}
  else for(int i=0;i<N;i++)a[i]=fr(h.size());
  int ne=0;for(int i=0;i<N;i++){if(fr(25)==0)a[i]=fr(h.size());while((a[i]<21&&(mul[a[i]]||ne>=maxcuts))||(ga[a[i]]&&gm[ga[a[i]]]>=2))a[i]=21+fr(441);upd(a[i],1);ne+=a[i]<21;}
  for(U z=bad[mode].second;z;z&=z-1)cov[__builtin_ctzll(z)]++;
  int best=10000,nidle=0;A ab=a;
  for(int at=0;at<it;at++,steps++){U b=0,equ=0,bs[5]{};int ob=0;for(int i=0;i<63;i++){U b0=1ull<<i;int need=10-(i==relax);if(cov[i]<need)b|=b0,ob+=need-cov[i];else if(cov[i]==need)equ|=b0;for(int g=0;g<5;g++)if(wt[i]>>g&1)bs[g]|=b0;}
   if(!ob){array<int,63>original{};for(int q=0;q<N;q++)for(int i=0;i<63;i++)original[i]+=h[a[q]]>>i&1;for(int i=0;i<63;i++)original[i]+=bad[mode].second>>i&1;for(int i=0;i<63;i++)assert(original[i]>=10-(i==relax));cout<<"WITNESS relaxed_mask "<<(relax<0?-1:points[relax])<<" mode "<<bad[mode].first<<" fixedmask "<<bad[mode].second<<" columns";for(int j=0;j<N;j++)cout<<' '<<id[a[j]];cout<<"\nCOUNTS";for(int x:original)cout<<' '<<x;cout<<endl;return 0;}
   if(ob<=2 && near1.is_open()){
       vector<int>vv;int cm=0;for(int j=0;j<N;j++)if(a[j]<21)cm|=1<<a[j];else vv.push_back(id[a[j]]);
       if(mode)vv.push_back(fixedid[mode]);sort(vv.begin(),vv.end());vv.insert(vv.begin(),cm);if(saved.insert(vv).second){auto &out=ob==1?near1:near2;out<<-1<<' '<<mode;for(int x:vv)out<<' '<<x;out<<endl;}
   }
   if(ob<best){best=ob;ab=a;nidle=0;if(ob<glob[mode]){glob[mode]=ob;cout<<"closest "<<ob<<" mode "<<bad[mode].first<<" cuts "<<ne<<" run "<<run<<" steps "<<steps<<endl;}}else nidle++;
   if(nidle>110+fr(110)){if(fr(4))a=ab;ne=0;cov.fill(0);mul.fill(0);gm.fill(0);if(mode)gm[gb[mode]]++;for(U z=bad[mode].second;z;z&=z-1)cov[__builtin_ctzll(z)]++;for(int j=0;j<N;j++){if(!fr(7))a[j]=fr(462);while((a[j]<21&&(mul[a[j]]||ne>=maxcuts))||(ga[a[j]]&&gm[ga[a[j]]]>=2))a[j]=21+fr(441);upd(a[j],1);ne+=a[j]<21;}wt.fill(1);nidle=0;continue;}
   if(at%12==8){for(U z=b;z;z&=z-1){int i=__builtin_ctzll(z);wt[i]=min(30,wt[i]+1);}if(!fr(30))for(int&x:wt)x=max(1,x/2);}
   U z=b;int st=fr(pc(z));while(st--)z&=z-1;int r=__builtin_ctzll(z);auto wg=[&](U m){return pc(m&bs[0])+2*pc(m&bs[1])+4*pc(m&bs[2])+8*pc(m&bs[3])+16*pc(m&bs[4]);};
   int bj=-1,bv=-1,bscore=-1000,ties=0;bool full=!fr(8);int digs=full?N:4+fr(5);for(int k=0;k<digs;k++){int j=full?k:fr(N),old=a[j],base=wg((b|equ)&h[old]);U targets=b|(equ&h[old]);
    for(int q:row[r]){if(q==old||(ga[q]&&ga[q]!=ga[old]&&gm[ga[q]]>=2)||q<21&&(mul[q]||ne>=maxcuts&&old>=21))continue;int g=wg(h[q]&targets)-base;if(tab[q]>at&&g<=0)continue;if(g>bscore){bj=j;bv=q;bscore=g;ties=1;}else if(g==bscore&&fr(++ties)==0){bj=j;bv=q;}}
   }
   if(bj<0||!fr(90)){bj=fr(N);do bv=row[r][fr(row[r].size())];while((bv<21&&(mul[bv]||ne>=maxcuts&&a[bj]>=21))||(ga[bv]&&ga[bv]!=ga[a[bj]]&&gm[ga[bv]]>=2));}
   int old=a[bj];tab[old]=at+3+fr(9);ne+=(bv<21)-(old<21);upd(old,-1);upd(bv,1);a[bj]=bv;
  }
  auto &p=pool[mode];if(p.size()<60||best<=p.back().first){p.emplace_back(best,ab);stable_sort(p.begin(),p.end(),[](auto&x,auto&y){return x.first<y.first;});if(p.size()>60)p.erase(p.begin()+45+fr(16));}
  hist[best]++;if((run+1)%2500==0){cout<<"runs "<<run+1<<" global";for(int g:glob)cout<<' '<<g;cout<<endl;}
 }cout<<"NO witness in this finite heuristic run, not a lower bound; steps="<<steps<<" minima";for(auto v:glob)cout<<' '<<v;cout<<endl;}

~~~~~~


<a id="item-49fa4f9ec188"></a>

### astra_max_plane/k10/profile_primal.cpp

~~~~~~cpp
// Primal exploration only; unsuccessful attempts are not lower-bound evidence.
// Every reported witness is tested on the original 63 lower bounds.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;int pc(U x){return __builtin_popcountll(x);}uint64_t rng=98372135425633ULL;uint64_t rr(){rng^=rng<<7;rng^=rng>>9;return rng;}
vector<U>A;struct Gr{int mask;array<int,63>d;};vector<Gr>GG;struct Slot{vector<int>dom;int v;};
std::ofstream* nearout=nullptr; long long tries=0,steps=0;int closest=64;
bool improve(vector<Slot>s,int g,int o,int scale){auto&d=GG[g].d;int h=s.size();array<int,63>c{},weight;weight.fill(1);vector<int>bestSol;int best=99,noimp=0;int iters=scale;
 auto upd=[&](U m,int delta){while(m){int i=__builtin_ctzll(m);m&=m-1;c[i]+=delta;}};
 for(auto&x:s){x.v=x.dom[rr()%x.dom.size()];upd(A[x.v],1);}
 vector<unordered_map<int,int>>tab(h);
 for(int at=0;at<iters;at++){steps++;U bad=0,eq=0,bs[4]={};int E=0;for(int i=0;i<63;i++){if(c[i]<d[i])bad|=U(1)<<i,E+=d[i]-c[i];else if(c[i]==d[i])eq|=U(1)<<i;for(int b=0;b<4;b++)if(weight[i]>>b&1)bs[b]|=U(1)<<i;}
  if(!E){for(int i=0;i<63;i++){int z=0;for(auto&x:s)z+=A[x.v]>>i&1;assert(z>=d[i]);}cout<<"WITNESS "<<g<<" "<<o<<" cutgraph "<<GG[g].mask<<" noncuts";for(auto&x:s)cout<<' '<<x.v;cout<<endl;return true;}
  if(E<best){best=E;noimp=0;bestSol.clear();for(auto&x:s)bestSol.push_back(x.v);if(E<=1&&nearout){*nearout<<g<<" "<<o<<" "<<GG[g].mask;for(auto&y:s)*nearout<<" "<<y.v;*nearout<<std::endl;}if(E<closest){closest=E;cout<<"best remaining unweighted cover deficit "<<E<<" graph "<<g<<" profile "<<o<<" tries "<<tries<<" search_steps "<<steps<<endl;}if(E<=2)iters=max(iters,2*scale);}else noimp++;
  if(noimp>70){noimp=0;weight.fill(1);if(rr()%2)for(int j=0;j<h;j++){int n=rr()%5?bestSol[j]:s[j].dom[rr()%s[j].dom.size()];upd(A[s[j].v],-1);s[j].v=n;upd(A[n],1);}continue;}
  if(at%13==7)for(int i=0;i<63;i++)if((bad>>i&1)&&weight[i]<14)weight[i]++;
  int bestd=-INT_MAX,which=-1,tone=-1,nt=0;int f=rr()%pc(bad);U ub=bad;while(f--)ub&=ub-1;U flag=ub&-ub;
  auto wgt=[&](U a){return pc(a&bs[0])+2*pc(a&bs[1])+4*pc(a&bs[2])+8*pc(a&bs[3]);};
  for(int j=0;j<h;j++){U old=A[s[j].v];U mask=bad|(eq&old);int base=wgt((bad|eq)&old);for(int u:s[j].dom){if(u==s[j].v||!(flag&A[u]))continue;int gain=wgt(mask&A[u])-base;if(tab[j].count(u)&&tab[j][u]>at&&gain<=0)continue;
   if(gain>bestd){bestd=gain;which=j;tone=u;nt=1;}else if(gain==bestd&&++nt&&rr()%nt==0){which=j;tone=u;}}}
  if(which<0||rr()%70==0){which=rr()%h;tone=s[which].dom[rr()%s[which].dom.size()];}auto&x=s[which];tab[which][x.v]=at+2+rr()%7;upd(A[x.v],-1);x.v=tone;upd(A[tone],1);
 }
 return false;
}
int main(int ac,char**av){if(ac<5)return 2;std::ofstream ns;if(const char*nm=getenv("NEARFILE")){ns.open(nm);nearout=&ns;}string dir=av[1];int repeat=atoi(av[3]),scale=atoi(av[4]);uint64_t seed=ac>5?stoull(av[5]):91230945;rng^=seed;ifstream f(dir+"/nonedge.bin",ios::binary);U m;while(f.read((char*)&m,8))A.push_back(m);
 ifstream fg(dir+"/six10.graphs");int gid,o,ng,E,sz;Gr g;while(fg>>gid>>g.mask>>E>>o>>sz){for(int&x:g.d)fg>>x;GG.push_back(g);}
 ifstream ff(av[2]);string s;vector<string>ls;while(getline(ff,s))ls.push_back(s);mt19937_64 random(seed);shuffle(ls.begin(),ls.end(),random);
 for(int k=0;k<repeat;k++)for(auto&l:ls){stringstream is(l);is>>gid>>o>>ng;vector<int>ct(ng),lens(ng);for(int a=0;a<ng;a++){int t;is>>t>>ct[a]>>lens[a];}vector<Slot>ss;for(int a=0;a<ng;a++){Slot v;v.dom.resize(lens[a]);for(int&u:v.dom)is>>u;for(int j=0;j<ct[a];j++)ss.push_back(v);}if(!is)continue;tries++;if(improve(ss,gid,o,scale))return 0;
  if(tries%5000==0)cout<<"visited "<<tries<<" lowest single run "<<closest<<endl;}
 cout<<"No witness in finite heuristic run; not an impossibility certificate. visits "<<tries<<" steps "<<steps<<" closest "<<closest<<endl;
}

~~~~~~


<a id="item-0b1e79f99a48"></a>

### astra_max_plane/k10/remaining_graph_primal.cpp

~~~~~~cpp
// Purely constructive. No lower bound is claimed for a failed run.
// Load only live 10--11 cut graph representatives; do not impose their symmetries on noncut slots.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;int pc(U u){return __builtin_popcountll(u);}U R=19287417723ull;int rnd(int m){R^=R<<7;R^=R>>9;return R%m;}
int main(int ac,char**av){
 if(ac<6)return 2;string dir=av[1];int runs=atoi(av[3]),iterations=atoi(av[4]);R^=stoull(av[5]);set<int>dead{173,177,400,532,729,311,307,612,920,914,808};
 ifstream dd(av[2]);string s;getline(dd,s);while(getline(dd,s)){istringstream ss(s);int g;if(ss>>g)dead.insert(g);}
 vector<pair<int,int>>graphs;ifstream gg(dir+"/six10.graphs");while(getline(gg,s)){istringstream ss(s);int g,m,e;ss>>g>>m>>e;if(e>=10&&e<=11&&!dead.count(g))graphs.emplace_back(g,m);}
 if(graphs.empty()){cout<<"no live graphs listed\n";return 0;}
 vector<int>pt;U sing=0;for(int j=1;j<128;j++)if(pc(j)<=3){if(pc(j)==1)sing|=1ull<<pt.size();pt.push_back(j);}
 vector<pair<int,int>>E;int ij[7][7];vector<U>cut;
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){ij[i][j]=ij[j][i]=E.size();E.emplace_back(i,j);U z=0;for(int l=0;l<63;l++)if(pc(pt[l]&((1<<i)|(1<<j)))==1)z|=1ull<<l;cut.push_back(z);}
 vector<U>h;vector<int>ids,ga;array<vector<int>,63>row;ifstream ff(dir+"/nonedge.bin",ios::binary);int id=0;U z;
 auto gamma=[&](U v){int got=0;for(int b=1;b<128;b++)if(pc(b)==4||pc(b)==6){bool ok=true;for(U t=v;t;t&=t-1)if(!(pc(pt[__builtin_ctzll(t)]&b)&1)){ok=false;break;}if(ok){assert(!got);got=b;}}assert(got);return got;};
 while(ff.read((char*)&z,8)){int w=0;for(U t=z;t;t&=t-1){int k=pc(pt[__builtin_ctzll(t)]);w+=k==1?10:k==2?2:1;}if(w==60){for(U t=z;t;t&=t-1)row[__builtin_ctzll(t)].push_back(h.size());h.push_back(z);ids.push_back(id);ga.push_back(gamma(z));}id++;}assert(h.size()==441);
 vector<U>special{0};vector<int>gs{0};ifstream cc(dir+"/classes.txt");int d,w;array<int,7>v;while(cc>>d>>w){for(auto&x:v)cc>>x;if(w!=45&&w!=46&&w!=48)continue;U z=0;for(int j=0;j<63;j++){int a=0;for(int b=0;b<7;b++)if(pt[j]>>b&1)a+=v[b];if(a==d)z|=1ull<<j;}special.push_back(z);gs.push_back(gamma(z));}
 map<pair<int,int>,int>record;int global=100;cout<<"live_graphs "<<graphs.size()<<" mixed_classes "<<special.size()-1<<"\n"<<flush;
 for(int rr=0;rr<runs;rr++){
   auto [g,mask]=graphs[rnd(graphs.size())];int mode=rnd(12);mode=mode<7?0:1+(mode-7)%(special.size()-1);
   array<int,7>perm{0,1,2,3,4,5,6};for(int j=6;j>0;j--)swap(perm[j],perm[rnd(j+1)]);
   int m=0;for(int j=0;j<21;j++)if(mask>>j&1)m|=1<<ij[perm[E[j].first]][perm[E[j].second]];
   int slots=25-pc(m)-(mode!=0),lim=(mode==0);array<int,63>cov{},wt{};array<int,128>gc{};array<int,441>tab{};wt.fill(1);if(mode)gc[gs[mode]]++;
   auto update=[&](U t,int sign){for(;t;t&=t-1)cov[__builtin_ctzll(t)]+=sign;};
   for(int j=0;j<21;j++)if(m>>j&1)update(cut[j],1);update(special[mode],1);
   vector<int>col(slots);for(auto&q:col){int best=-999,k=0;for(int j=0;j<80;j++){int t=rnd(441);if(gc[ga[t]]>=2)continue;int sc=0;for(U a=h[t];a;a&=a-1){int i=__builtin_ctzll(a);sc+=max(0,10-cov[i])-(cov[i]>=10&&(sing>>i&1)?10:0);}if(sc>best||sc==best&&!rnd(++k+1)){q=t;best=sc;}}while(gc[ga[q]]>=2)q=rnd(441);gc[ga[q]]++;update(h[q],1);}
   int best=100,idle=0;auto bc=col;auto cv=cov;auto bg=gc;
   for(int it=0;it<iterations;it++){
    U def=0,eq=0,hi=0,wm[5]{};int loss=0,ex=0;for(int i=0;i<63;i++){U z=1ull<<i;if(cov[i]<10)def|=z,loss+=10-cov[i];else if(cov[i]==10)eq|=z;else hi|=z;if(z&sing)ex+=max(0,cov[i]-10);for(int b=0;b<5;b++)if(wt[i]>>b&1)wm[b]|=z;}
    if(loss==0){cout<<"WITNESS graph "<<g<<" cutmask "<<m<<" mode "<<mode<<" fixed_nonunit_mask "<<special[mode]<<" noncuts";for(int x:col)cout<<' '<<ids[x];cout<<"\n63counts";for(int x:cov){assert(x>=10);cout<<' '<<x;}cout<<endl;return 0;}
    int ob=loss+max(0,ex-lim);if(ob<best){best=ob;bc=col;bg=gc;cv=cov;idle=0;if(best<=2){auto ky=make_pair(g,mode);if(!record.count(ky)||record[ky]>best){record[ky]=best;cout<<"NEAR "<<ob<<" raw "<<loss<<" singleton_excess "<<ex<<" graph "<<g<<" mode "<<mode<<" cutmask "<<m<<" columns";for(int x:col)cout<<' '<<ids[x];cout<<endl;}}if(ob<global){global=ob;cout<<"global "<<ob<<" graph "<<g<<" mode "<<mode<<" run "<<rr<<" it "<<it<<endl;}}else ++idle;
    if(idle>120+rnd(140)){col=bc;gc=bg;cov=cv;wt.fill(1);for(int j=0;j<slots;j++)if(!rnd(6)){int o=col[j];gc[ga[o]]--;update(h[o],-1);int q;do q=rnd(441);while(gc[ga[q]]>=2);col[j]=q;gc[ga[q]]++;update(h[q],1);}idle=0;continue;}
    if(it%10==9){for(U x=def;x;x&=x-1){int i=__builtin_ctzll(x);wt[i]=min(30,wt[i]+1);}if(!rnd(40))for(auto&x:wt)x=max(1,x/2);}
    U t=def;int a=rnd(pc(t));while(a--)t&=t-1;int r=__builtin_ctzll(t);
    auto ww=[&](U x){return pc(x&wm[0])+2*pc(x&wm[1])+4*pc(x&wm[2])+8*pc(x&wm[3])+16*pc(x&wm[4]);};
    int bj=-1,bq=-1,bs=-100000,ties=0;bool full=!rnd(4);int L=full?slots:4+rnd(5);
    for(int jj=0;jj<L;jj++){int j=full?jj:rnd(slots);int o=col[j];U old=h[o],need=def|(eq&old);int base=ww((def|eq)&old);
     for(int q:row[r]){if(q==o||ga[q]!=ga[o]&&gc[ga[q]]>=2)continue;U hq=h[q];int dx=pc((hq&~old)&sing&(eq|hi))-pc((old&~hq)&sing&hi);int val=ww(hq&need)-base-4*(max(0,ex+dx-lim)-max(0,ex-lim));if(tab[q]>it&&val<=0)continue;if(val>bs){bj=j;bq=q;bs=val;ties=1;}else if(val==bs&&!rnd(++ties)){bj=j;bq=q;}}
    }
    if(bj<0||!rnd(90)){bj=rnd(slots);bq=-1;for(int z=0;z<90;z++){int q=row[r][rnd(row[r].size())];if(q!=col[bj]&&(ga[q]==ga[col[bj]]||gc[ga[q]]<2)){bq=q;break;}}if(bq<0){idle=999;continue;}}
    int o=col[bj];gc[ga[o]]--;gc[ga[bq]]++;update(h[o],-1);update(h[bq],1);col[bj]=bq;tab[o]=it+3+rnd(8);
   }if(rr%300==299)cout<<"runs "<<rr+1<<" global "<<global<<endl;
 }cout<<"Heuristic exhausted, never a lower bound.\n";
}

~~~~~~


<a id="item-82c774ab8825"></a>

### astra_max_plane/k10/repair_primal.cpp

~~~~~~cpp
// LNS witness finder only. Node caps and restricted neighbourhoods are never
// used as a lower bound. Every positive check is on 63 ORIGINAL incidence rows.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;int pc(U x){return __builtin_popcountll(x);}
struct C{U h;int id,cost;};vector<C>all;vector<int>cut;vector<U>A;using Arr=array<U,12>;const U FULL=(U(1)<<63)-1;vector<int>ans;long long nodes,NMAX;mt19937_64 R;U ls[3]={};int wgt(U m){return 10*pc(ls[0]&m)+2*pc(ls[1]&m)+pc(ls[2]&m);}
int dc(int id){if(id<0)return 0;return 60-wgt(A[id]);}U col(int id){if(id>=0)return A[id];return all[(-id)-1].h;}
bool rec(Arr a,int r,const vector<int>&dom,int used){
 if(!a[0])return true;if(!r||nodes++>NMAX||a[r])return false;
 U must=a[r-1],u=a[0];int rem=0,wt=0;for(int s=0;s<r;s++)rem+=pc(a[s]),wt+=wgt(a[s]);
 if(wt>60*r)return false;vector<int> cand;for(int j:dom){auto c=all[j];if((must&~c.h)||c.cost&&used||wgt(c.h&u)<wt-60*(r-1)||pc(c.h&u)<rem-32*(r-1))continue;cand.push_back(j);}if(cand.empty())return false;
 if(r==1){for(int j:cand)if(!(u&~all[j].h)){ans.push_back(all[j].id);return true;}return false;}
 // most restrictive row among nonzero demands; cannot miss any actual replacement if no cutoff.
 int ct[63]={};for(int j:cand)for(U x=all[j].h&u;x;x&=x-1)ct[__builtin_ctzll(x)]++;
 int i=-1;double best=-1;for(U x=u;x;x&=x-1){int v=__builtin_ctzll(x),d=0;while(d<r&&((a[d]>>v)&1))d++;if(!ct[v])return false;double sc=(d+.1)/(ct[v]+.1);if(sc>best){i=v;best=sc;}}
 U b=1ull<<i;vector<pair<double,int>> branch;for(int j:cand)if(all[j].h&b){double z=0;for(int k=0;k<r;k++)z+=(1+.25*k)*pc(all[j].h&a[k]);z+= double(R()%10000)/5000-0.1*all[j].cost;branch.emplace_back(-z,j);}sort(branch.begin(),branch.end());
 for(auto[p,j]:branch){auto c=all[j];Arr aa=a;for(int s=0;s<r;s++)aa[s]=(a[s]&~c.h)|a[s+1];if(rec(aa,r-1,cand,used||c.cost)){ans.push_back(c.id);return true;}if(nodes>NMAX)return false;}return false;
}
int main(int ac,char**av){if(ac<5)return 2;R.seed(ac>5?stoull(av[5]):912915);int it=atoi(av[3]);NMAX=stoull(av[4]);vector<int>vs;for(int s=1;s<128;s++)if(pc(s)<=3){ls[pc(s)-1]|=1ull<<vs.size();vs.push_back(s);}
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){U h=0;int e=(1<<i)|(1<<j);for(int k=0;k<63;k++)if(pc(vs[k]&e)==1)h|=1ull<<k;all.push_back({h,-1-(int)all.size(),0});}
 ifstream f(av[1],ios::binary);U u;while(f.read((char*)&u,8)){int id=A.size();A.push_back(u);int c=60-wgt(u);if(c==0||c==12||c==14||c==15||c==16)all.push_back({u,id,c});}
 vector<vector<int>>seeds;ifstream q(av[2]);string l;while(getline(q,l)){stringstream s(l);int g,o,e,v;s>>g>>o>>e;vector<int>a;for(int j=0;j<21;j++)if(e>>j&1)a.push_back(-1-j);while(s>>v)a.push_back(v);if(a.size()==25)seeds.push_back(a);}
 vector<int>dom(all.size());iota(dom.begin(),dom.end(),0);if(seeds.empty())return 2;long long total=0;vector<int>ix(25);iota(ix.begin(),ix.end(),0);
 for(int z=0;z<it;z++){const auto &s=seeds[R()%seeds.size()];int r=3+R()%6;shuffle(ix.begin(),ix.end(),R);array<int,63>cov{};vector<int>keep;int used=0;
  for(int j=r;j<25;j++){int id=s[ix[j]];keep.push_back(id);used|=dc(id)!=0;for(U x=col(id);x;x&=x-1)cov[__builtin_ctzll(x)]++;}
  Arr a{};bool far=0;for(int i=0;i<63;i++){int d=max(0,10-cov[i]);if(d>r){far=1;break;}for(int j=0;j<d;j++)a[j]|=1ull<<i;}if(far)continue;
  nodes=0;ans.clear();if(rec(a,r,dom,used)){keep.insert(keep.end(),ans.begin(),ans.end());while(keep.size()<25)keep.push_back(-1);assert(keep.size()==25);array<int,63>v{};for(int id:keep)for(U x=col(id);x;x&=x-1)v[__builtin_ctzll(x)]++;assert(*min_element(v.begin(),v.end())>=10);cout<<"WITNESS";for(int i:keep)cout<<' '<<i;cout<<"\nCOUNTS";for(int c:v)cout<<' '<<c;cout<<endl;return 0;}total+=nodes;if((z+1)%2000==0)cout<<"trials "<<z+1<<" nodes "<<total<<" seedcount "<<seeds.size()<<endl;}
 cout<<"NO PRIMAL WITNESS in "<<it<<" neighbourhoods; not an impossibility certificate. nodes "<<total<<endl;}

~~~~~~


<a id="item-4a5a7808a2bc"></a>

### astra_max_plane/k10/replay_highcuts.py

~~~~~~py
"""Standalone restricted k10 proof: every putative 25-cover with >=E cut
hyperplanes (defaults to 17). Treat all actual real nonunit traces inside the
full 30/60 budget: does not need any separate k10 mixed elimination. The only
nontrivial imported numerical lemma is f(5,10)>=24, proved in ../sibling/small/.
Requires C++17 and HiGHS C API, or the HiGHS library in CasADi."""
import argparse,json,collections,itertools,os,shutil,sys,tempfile,struct,subprocess,importlib.util
from pathlib import Path
p=Path(__file__).resolve().parent;cp=p.parents[1]/'astra_cube6/small8proof'
def run(cmd,t,out=None):
 z=subprocess.run(list(map(str,cmd)),cwd=t,check=True,text=True,capture_output=True)
 if out:(t/out).write_text(z.stdout)
 return z.stdout,z.stderr
def main(t,E,limit):
 if any(t.iterdir()):raise RuntimeError('Use a fresh empty directory')
 inc=os.getenv('HIGHS_INCLUDE_DIR');lib=os.getenv('HIGHS_LIB_DIR')
 if not inc:
  sp=importlib.util.find_spec('casadi')
  if sp:
   lib=sp.submodule_search_locations[0];inc=str(Path(lib)/'include/highs')
  else:inc=next((str(x) for x in [Path('/usr/include/highs'),Path('/usr/local/include/highs')] if (x/'interfaces/highs_c_api.h').exists()),None)
 if not inc:raise RuntimeError('HiGHS include directory required')
 flags=[os.getenv('CXX','c++'),'-std=c++17','-O3'];more=['-I'+inc]+(['-L'+lib,'-Wl,-rpath,'+lib] if lib else [])+['-lhighs']
 for name in ['enumerate_maximal','catalog','graph6all','sig_moments','sig_mcut_cross','sig_search_cut','graph_spectra','graph_hotdual']:
  src=(p if name.startswith('graph_') else cp)/(name+'.cpp')
  run(flags+[src,'-o',t/name]+(more if name in ['sig_search_cut','graph_hotdual'] else []),t)
 s,er=run([t/'enumerate_maximal',6],t);assert 'traces=223559' in er
 D={};V=[x for x in range(1,128) if x.bit_count()<=3]
 for l in s.splitlines():
  dn,*a,w0=map(int,l.split());a=tuple(sorted(a+[2*dn-sum(a)]));D[dn,a]=sum((10,2,1)[x.bit_count()-1] for x in V if sum(v for k,v in enumerate(a) if x>>k&1)==dn)
 assert len(D)==243
 (t/'classes.txt').write_text(''.join(' '.join(map(str,(d,w,*a)))+'\n' for (d,a),w in sorted(D.items(),key=lambda z:(-z[1],z[0]))))
 print(run([t/'catalog'],t)[0].strip(),flush=True)
 print(run([t/'graph6all',10,25,24,'.','six10'],t)[0].strip(),flush=True)
 # No LP column prefilter: start directly with the catalogue and contraction counts.
 gs={};ng=0
 with (t/'six10.cols').open('rb') as inp,(t/'coarse.in').open('w') as out:
  for l in (t/'six10.graphs').read_text().splitlines():
   g,ma,e,orb,n,*d=map(int,l.split());ids=struct.unpack('<'+'i'*n,inp.read(4*n));gs[g]=e
   if e>=E:print(g,n,*ids,file=out);ng+=1
  assert not inp.read(1)
 print('cut graphs after size/projection filters with >=',E,'edges:',ng,flush=True)
 shutil.copy(cp/'sig6.py',t/'sig6.py');run([sys.executable,'sig6.py',10,25],t)
 x=json.loads((t/'sig6-10.json').read_text());opts=x['options'];types=x['types']
 with (t/'typeops').open('w') as f:
  print(len(types),file=f)
  for a in types:print(*a,file=f)
  print(sum(map(len,opts.values())),file=f)
  for e,z in opts.items():
   for j,a in enumerate(z):y=[v for k,b in enumerate(a) if b for v in [k,b]];print(e,j,len(y)//2,*y,file=f)
 print(run([t/'graph_spectra','.',t/'typeops',t/'all-pair',3],t)[0].strip(),flush=True)
 print(run([t/'graph_hotdual','.',t/'typeops',t/'all-pair',t/'hot',3,0,1],t)[0].strip(),flush=True)
 print(run([t/'sig_moments','six10','hot.in','mom.in',1],t)[0].strip(),flush=True)
 print(run([t/'sig_mcut_cross','six10','mom.in','mom.rows',32],t)[0].strip(),flush=True)
 s,_=run([t/'sig_search_cut',10,25,'six10','mom.in',limit,'mom.rows'],t,'dfs.log')
 print(s.splitlines()[-1],flush=True);assert 'WITNESS' not in s and not any(' closed 0 ' in l for l in s.splitlines()),'not a completed elimination; inspect dfs.log'
 print('ALL candidate real planes and allowed type profiles were included; no 25-plane cover with at least',E,'cuts.',flush=True)
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--work',type=Path);a.add_argument('--edges',type=int,default=17);a.add_argument('--nodes',type=int,default=12000);args=a.parse_args();t=(args.work or Path(tempfile.mkdtemp(prefix='k10-high-cuts-'))).resolve();t.mkdir(parents=True,exist_ok=True);main(t,args.edges,args.nodes)

~~~~~~


<a id="item-fec2971cb537"></a>

### astra_max_plane/k10/slot_sat.cpp

~~~~~~cpp
// K10 independent slot-CNF exact check. Repeated choices inside a type are sorted, not disallowed.
// Signed capacities optional; SAT models are checked back on original 63 rows. Conflict cutoff never proves UNSAT.
#include <bits/stdc++.h>
#include "cadical.hpp"
using namespace std;using U=uint64_t;int pc(U x){return __builtin_popcountll(x);}
struct X{
 CaDiCaL::Solver solver;int n=0;long long nc=0;
 X(){solver.set("quiet",1);}int var(){return ++n;}
 void cl(vector<int>v){for(int x:v)solver.add(x);solver.add(0);nc++;}
 void eqor(int y,int a,int b){cl({-a,y});cl({-b,y});cl({a,b,-y});}
 // Full sorting totalizer, small numbers of slots.
 vector<int> tot(vector<int>leaves){if(leaves.size()<=1)return leaves;int n1=leaves.size()/2;vector<int>L(leaves.begin(),leaves.begin()+n1),R(leaves.begin()+n1,leaves.end());L=tot(L);R=tot(R);vector<int>z(L.size()+R.size());for(int&v:z)v=var();
 for(int i=0;i<=(int)L.size();i++)for(int j=0;j<=(int)R.size();j++){int k=i+j;if(k){vector<int>c={z[k-1]};if(i)c.push_back(-L[i-1]);if(j)c.push_back(-R[j-1]);cl(c);}if(k<(int)z.size()){vector<int>c={-z[k]};if(i<(int)L.size())c.push_back(L[i]);if(j<(int)R.size())c.push_back(R[j]);cl(c);}}return z;}
 void box(vector<int>z,int l,int u){if(l>(int)z.size()||u<0||l>u){cl({});return;}if(l<=0&&u>=(int)z.size())return;z=tot(z);if(l>0)cl({z[l-1]});if(u<(int)z.size())cl({-z[u]});}
 // At most one encoded as prefix-or. Also usable to compare sorted slots. 
 vector<int>choice(const vector<int>&xs){cl(xs);vector<int>p;for(int x:xs){if(p.empty()){p.push_back(x);continue;}cl({-p.back(),-x});int v=var();eqor(v,p.back(),x);p.push_back(v);}return p;}
};
struct Slot{vector<int>id,z,p;};vector<U>cols,layer(4);vector<int>rankv;struct Pt{int E,cap,b;U row;};vector<Pt>pt;struct Gr{int g,E;vector<int>d;};vector<Gr>graph;
int main(int ac,char**av){if(ac<5)return 2;string dir=av[1],inp=av[2];int limit=atoi(av[3]),maxn=atoi(av[4]);ifstream ff(dir+"/nonedge.bin",ios::binary);U m;while(ff.read((char*)&m,8))cols.push_back(m);
 for(int s=1;s<128;s++)if(pc(s)<=3){layer[pc(s)]|=1ull<<rankv.size();rankv.push_back(pc(s));}ifstream fp(dir+"/six10.parts");Pt p;while(fp>>p.E>>p.row>>p.cap>>p.b)pt.push_back(p);ifstream fg(dir+"/six10.graphs");Gr a;int id,o,n;while(fg>>id>>a.g>>a.E>>o>>n){a.d.resize(63);for(int&i:a.d)fg>>i;graph.push_back(a);}
 ifstream ii(inp);int gid,typ,num;int ns=0;while(ii>>gid>>typ>>num){vector<int>t(num),ct(num),len(num);for(int j=0;j<num;j++)ii>>t[j]>>ct[j]>>len[j];vector<vector<int>>gr(num);for(int z=0;z<num;z++){gr[z].resize(len[z]);for(int&j:gr[z])ii>>j;}
 if(ns++>=maxn)break;X f;vector<Slot>ss;auto G=graph[gid];map<vector<int>,int>Q;vector<int>ex(4);for(int j=0;j<63;j++)ex[rankv[j]]-=G.d[j];
 for(int g=0;g<num;g++){for(int l=1;l<=3;l++)ex[l]+=ct[g]*pc(cols[gr[g][0]]&layer[l]);for(int r=0;r<ct[g];r++){Slot s;s.id=gr[g];for(int j:s.id)s.z.push_back(f.var());s.p=f.choice(s.z);
  if(r)for(int k=0;k<(int)s.id.size()-1;k++)f.cl({-s.p[k],ss.back().p[k]});ss.push_back(move(s));}}
 auto subset=[&](const Slot&s,U set,bool checkbit,int bit){vector<int>yes,no;for(int j=0;j<(int)s.id.size();j++){bool b=checkbit?(cols[s.id[j]]>>bit&1):(bool)(set&cols[s.id[j]]);(b?yes:no).push_back(s.z[j]);}
  if(yes.empty())return -1;if(no.empty())return -2;auto it=Q.find(yes);if(it!=Q.end())return it->second;int hit=f.var();Q[yes]=hit;
  for(int x:yes)f.cl({-x,hit});for(int x:no)f.cl({-x,-hit});return hit;};
 auto row=[&](U z,bool point,int bit,int l,int u){vector<int>h;for(auto&s:ss){int q=subset(s,z,point,bit);if(q==-2){l--;u--;}if(q>0)h.push_back(q);}f.box(h,l,u);};
 for(int j=0;j<63;j++)row(0,1,j,G.d[j],G.d[j]+ex[rankv[j]]);
 for(auto&p:pt){int room=p.cap-pc(G.g&p.E);if(room>=0&&room<=2)row(p.row,0,0,ss.size()-room,ss.size());}
 if(limit>=0)f.solver.limit("conflicts",limit);int res=f.solver.solve();cout<<gid<<" opt "<<typ<<" variables "<<f.n<<" clauses "<<f.nc<<" result "<<res<<endl;
 if(res==10){vector<int>pick;for(auto&s:ss)for(int j=0;j<(int)s.id.size();j++)if(f.solver.val(s.z[j])>0)pick.push_back(s.id[j]);assert(pick.size()==ss.size());for(int v=0;v<63;v++){int h=0;for(auto j:pick)h+=cols[j]>>v&1;assert(h>=G.d[v]);}cout<<"WITNESS: graph "<<G.g<<" noncuts";for(int j:pick)cout<<' '<<j;cout<<endl;return 0;}
 }
}

~~~~~~


<a id="item-ebae3c973250"></a>

### astra_max_plane/k10/verify_one_vertex_relax.py

~~~~~~py
"""Independent direct checker: 7 digits are the deficits in the augmented integer normal c'_i=1-digit_i."""
import json,sys
from fractions import Fraction as F
from math import comb,ceil
from collections import Counter
from pathlib import Path
z=json.loads((Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('one_vertex_relax.json')).read_text())
for k,o in z.items():
    planes=o['planes'];v=o['target6'];assert (min(v.bit_count(),7-v.bit_count())==int(k) and 0<v<64)
    assert sum(planes.values())==25 and all(len(c)==7 and sum(map(int,c))==5 and cnt>0 for c,cnt in planes.items())
    cov={s:sum(n for c,n in planes.items() if sum(1-int(c[j]) for j in range(6) if s>>j&1)==1) for s in range(1,64)}
    assert all(x>=10-(s==v) for s,x in cov.items())
    bound=10*sum(F(1,j) for j in range(1,7))-F(1,v.bit_count()*comb(6,v.bit_count()));assert ceil(bound)==25
    print('six-dimensional original target',v,'multiplicity',cov[v],'profile',dict(sorted(Counter(cov.values()).items())),'exact optimum',ceil(bound),'rational lower',bound)

~~~~~~


<a id="item-10ff5938b227"></a>

### astra_max_plane/lift_first_period.py

~~~~~~py
"""Uniform m-cover lift: from dimension n-1 to n, exact nk at size nM+k when input exactly k.
Writes the optimal n=7,k=140 cover using the independently supplied n=6,k=20 cover."""
from collections import Counter
from pathlib import Path
import json
def counts(n,H):
 return [sum(c for v,c in H.items()if sum(v[j]for j in range(n)if s>>j&1)==1)for s in range(1<<n)]
def lifted(H):
 m=len(next(iter(H)));n=m+1;v=counts(m,H);assert v[0]==0 and len(set(v[1:]))==1
 k=v[1];R=Counter()
 for j in range(n):
  for v,c in H.items():R[v[:j]+(0,)+v[j:]]+=c
 R[(1,)*n]+=k
 assert counts(n,R)==[0]+[n*k]*((1<<n)-1)
 return R
if __name__=='__main__':
 p=Path(__file__).parent;C=json.loads((p.parent/'astra_cube6/cover-20-49-cyclic.json').read_text());H={tuple(1-int(x)for x in s[:6]):v for s,v in C.items()}
 R=lifted(H);assert sum(R.values())==363;out=dict(n=7,k=140,size=363,uniform=True,planes=[dict(normal=list(c),multiplicity=v)for c,v in sorted(R.items())]);(p/'certificate_examples/first_period_n7_k140.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
 print('n=7,k=140,native count at origin 0, all 127 nonzero points exactly 140; size',sum(R.values()),'types',len(R))

~~~~~~


<a id="item-56cac7044457"></a>

### astra_max_plane/marked_bridge.py

~~~~~~py
"""Extend a rational, calibrated square witness by a sparse new denominator bridge.
All output certificates are explicit Boolean hit-vertex rows."""
def extend(C,M):
 if M<2:raise ValueError('integer bridge scale >=2')
 old=C['numerators'];D0=C['denominator'];D=D0*M
 A=old.index(D0//4);Y=old.index(D0//4+1);yb=old.index(3*D0//4-1)
 assert D0%4==0 and old[Y]+old[yb]==D0
 v=[a*M for a in old]; rs=[tuple(r)for r in C['rank_rows']];base=len(v);copy={};com={}
 def mk(x):
  assert 0<x<=D;v.append(x);return len(v)-1
 def hit(*s):
  assert len(set(s))==len(s) and sum(v[i]for i in s)==D;rs.append(s)
 def bar(i):
  if i not in com:com[i]=mk(D-v[i]);hit(i,com[i])
  return com[i]
 def clone(i):
  if i not in copy: bb=bar(i);copy[i]=mk(v[i]);hit(copy[i],bb)
  return copy[i]
 Z={0:A,1:mk(D//4+1)}
 def add(i,j):
  if i+j not in Z:
   assert 0<i+j<=M
   l=Z[i];r=clone(l)if i==j else Z[j];z=mk(D-v[l]-v[r])
   Z[i+j]=mk(D//4+i+j);hit(l,r,z);hit(Z[i+j],A,z)
  return i+j
 t=1
 for b in bin(M)[3:]:
  t=add(t,t)
  if b=='1':t=add(t,1)
 assert t==M
 hit(Z[M],yb);barZ=bar(Z[1])
 assert len(rs)==len(v) and all(4*x>=D for x in v[base:])
 return dict(denominator=D,numerators=v,rank_rows=rs,original_n=base,A=A,barZ=barZ,bridge_ids=list(range(base,len(v))),layer=C.get('layer'))
def signed(E,j,h):
 """Flip the unique sentinel: {-D+1}, j true units, positive base and h copies of D."""
 assert j>=1 and h>=0
 v=E['numerators'].copy();r=[set(s) for s in E['rank_rows']];D=E['denominator'];units=[]
 for _ in range(j):units.append(len(v));v.append(1)
 b=len(v);v.append(D-1);r+=[{units[0],E['A'],E['barZ']}]+[{u,b}for u in units]
 for _ in range(h):x=len(v);v.append(D);r.append({x})
 assert len(r)==len(v) and all(sum(v[i]for i in s)==D for s in r)
 v[b]=1-D; rr=[tuple(sorted(s^{b}))for s in r]
 assert all(sum(v[i]for i in s)==1 for s in rr)
 return dict(denominator=1,numerators=v,rank_rows=rr,expected_determinant_absolute=1)

~~~~~~


<a id="item-fcc26fae278b"></a>

### astra_max_plane/native_missing_repair.cpp

~~~~~~cpp
// Arbitrary REAL hyperplane residual repair (no catalog). A subspace of normalized normals carries 3 statuses
// for each vertex: hit is forced, equality impossible, or imposing it raises rank. Complete unless node cap.
#include<bits/stdc++.h>
using namespace std;using U=uint64_t;using B=array<U,2>;using ZZ=array<int,9>;int ncalls,limit,t,invp[127];struct H{array<array<unsigned char,8>,7>E{};int pivot=0;B yes{},no{};};
vector<H>S;map<B,int>ids;int reqs[128];vector<int>ans;unordered_set<string>mem;bool capped;
int reduce(H const&a,int p,int*v){for(int j=0;j<7;j++)v[j]=p>>j&1;v[7]=1;for(int j=0;j<7;j++){if(!v[j])continue;if(!(a.pivot>>j&1))return j;int c=127-v[j];for(int k=j;k<8;k++)v[k]=(v[k]+c*a.E[j][k])%127;}return v[7]?-2:-1;}
int add(int state,int p){H a=S[state];int v[8],j=reduce(a,p,v);assert(j>=0);int q=invp[v[j]];for(int k=j;k<8;k++)a.E[j][k]=v[k]*q%127;a.pivot|=1<<j;a.yes={};a.no={};for(int s=1;s<128;s++){int z=reduce(a,s,v);if(z==-1)a.yes[s/64]|=1ull<<(s%64);if(z==-2)a.no[s/64]|=1ull<<(s%64);}auto it=ids.find(a.yes);if(it!=ids.end())return it->second;int i=S.size();ids[a.yes]=i;S.push_back(a);return i;}
ZZ get(int ii){auto&a=S[ii];ZZ v{};if(!a.pivot){v[0]=v[1]=v[8]=1;return v;}int x[7]{};for(int j=6;j>=0;j--)if(a.pivot>>j&1){int y=a.E[j][7];for(int i=j+1;i<7;i++)y-=a.E[j][i]*x[i];x[j]=(y%127+127)%127;}
 for(int d=1;d<=32;d++){v[0]=d;int tot=0;for(int j=0;j<7;j++){int q=d*x[j]%127;if(q>63)q-=127;v[1+j]=q;tot+=q;}v[8]=2*d-tot;bool ok=true;for(int s=1;s<128;s++)if(a.yes[s/64]>>(s%64)&1){int y=0;for(int j=0;j<7;j++)if(s>>j&1)y+=v[j+1];if(y!=d)ok=false;}if(ok)return v;}abort();}
bool rec(vector<int>I){if(++ncalls>limit){capped=true;return false;}sort(I.begin(),I.end());string key((char*)I.data(),I.size()*sizeof(int));if(!mem.insert(key).second)return false;
 int bx=-1,rq=0,bf=0,bscore=999,bi=0;for(int s=1;s<128;s++)if(reqs[s]){int z=reqs[s],free=0;for(int j=0;j<t;j++){U b=1ull<<(s%64);if(S[I[j]].yes[s/64]&b)z--;else if(!(S[I[j]].no[s/64]&b))free|=1<<j;}if(z<=0)continue;int l=__builtin_popcount((unsigned)free);if(l<z)return false;int score=30*(l-z)+5*l-z;if(l==z)score-=50;if(score<bscore||(score==bscore&&reqs[s]>bi)){bscore=score;bx=s;rq=z;bf=free;bi=reqs[s];}}
 if(bx<0){ans=I;return true;}vector<int>na=I;for(int u=0;u<t;u++)if(bf>>u&1)na[u]=add(I[u],bx);for(int b=bf;b;b=(b-1)&bf)if(__builtin_popcount((unsigned)b)==rq){vector<int>v=I;for(int i=0;i<t;i++)if(b>>i&1)v[i]=na[i];if(rec(v))return true;if(capped)return false;}return false;}
bool hit(const ZZ&v,int s){int d=0;for(int i=0;i<7;i++)if(s>>i&1)d+=v[i+1];return v[0]==d;}
int main(int ac,char**av){int k=atoi(av[1]),m=atoi(av[2]);t=atoi(av[3]);int first=atoi(av[4]);limit=atoi(av[5]);const char*file=av[6];ifstream g(file);int z;g>>z;vector<ZZ>old;ZZ v;while(g>>v[0]){for(int j=1;j<=8;j++)g>>v[j];old.push_back(v);}assert(old.size()<=m);for(int j=1;j<127;j++)for(int l=1;l<127;l++)if(j*l%127==1){invp[j]=l;break;}
 int rm=t-(m-old.size());assert(rm>=0);vector<int>V;for(int i=0;i<(1<<old.size());i++)if(__builtin_popcount((unsigned)i)==rm)V.push_back(i);mt19937 G(first);shuffle(V.begin(),V.end(),G);long long all=0;int open=0,done=0;
 for(int b:V){vector<ZZ>fixed;for(int i=0;i<int(old.size());i++)if(!(b>>i&1))fixed.push_back(old[i]);bool out=false;for(int s=1;s<128;s++){int n=0;for(auto &g:fixed)n+=hit(g,s);reqs[s]=max(0,k-n);if(reqs[s]>t){out=true;break;}}if(out)continue;
 S.assign(1,H{});ids.clear();ids[S[0].yes]=0;mem.clear();ans.clear();ncalls=0;capped=false;if(rec(vector<int>(t,0))){for(int j:ans)fixed.push_back(get(j));assert(fixed.size()==m);for(int s=1;s<128;s++){int q=0;for(auto&g:fixed)q+=hit(g,s);assert(q>=k);}ofstream f(av[7]);f<<"0\n";for(auto&v:fixed){for(int a:v)f<<a<<" ";f<<"\n";}cerr<<"YES "<<k<<" "<<m<<" nsub "<<done<<" nodes "<<all<<"\n";return 0;}
 all+=ncalls;open+=capped;done++;}cerr<<"NO or open k="<<k<<" m="<<m<<" free="<<t<<" cases="<<V.size()<<" completed="<<done-open<<" capped="<<open<<" nodes="<<all<<"\n";return 0;}

~~~~~~


<a id="item-9ec35eb9bb24"></a>

### astra_max_plane/native_period_blocks.py

~~~~~~py
"""Constructive local support Möbius trades on fixed symmetric coordinate blocks. Native normal has one negative; no full symmetry claim."""
from math import comb,lcm,prod
from fractions import Fraction as F
from functools import cache
import itertools,sys,numpy as np
from star_cover_witness import solve_mod
from scipy.optimize import milp,Bounds,LinearConstraint
import warnings
warnings.filterwarnings('ignore',message='Unrecognized options')
@cache
def tbl(u,b,tau,inside):
 def P(s):return F((-1)**tau*comb(s-1,tau)-1,s)
 d=u-b
 if inside:
  return int(d==0)+sum((-1)**h*comb(d,h)*P(b+h)for h in range(d+1))
 if not d:return 0
 return -sum((-1)**h*comb(d-1,h)*P(b+1+h)for h in range(d))
def go(blocks,sw,tm=20):
 n=sum(blocks); k=sum(F(1,i)for i in range(1,n+1)).denominator;D=lcm(*range(1,n+1))//k
 assert D==3
 allb=list(itertools.product(*(range(c+1)for c in blocks))); perms=[tuple(range(len(blocks)))];ind=[q for q,w in enumerate(blocks)if w==blocks[0]]
 if sw:perms=[tuple(list(z)+list(range(len(ind),len(blocks))))for z in itertools.permutations(ind)]
 def maps(a,g):
  return {(tuple(a[i]for i in p),p.index(g) if g is not None else None)for p in perms}
 B=[a for a in allb if sum(a)and(a,None)==min(maps(a,None))];w=[F(k,s*comb(n,s)) for s in map(sum,B)];den=D
 cols=[];Meta=[];L=[]
 for a in allb:
  u=sum(a)
  for g,c in enumerate(a):
   if not c:continue
   orb=maps(a,g)
   if (a,g)!=min(orb):continue
   for h in [3,4,5,6,7,8,9]:
    if h>=u:continue
    v=[]
    for b in B:
     z=0
     if sum(b)>=u-h and sum(b)<=u:
      p=tbl(u,sum(b),h,True);q=tbl(u,sum(b),h,False)
      for ap,gp in orb:
       if all(y>=x for x,y in zip(b,ap)):
        z+=prod(comb(c-x,y-x)for c,x,y in zip(blocks,b,ap))*(b[gp]*p+(ap[gp]-b[gp])*q)
     v.append(F(z))
    scale=lcm(*(z.denominator for z in v));f=scale//3 if scale%3==0 else scale
    if not any((3*t*f)%3 for t in v):continue
    cc=np.array([int(t*3*f) for t in v],dtype='int64');assert all(t*3*f==int(t*3*f)for t in v)
    cols.append(cc);nc=sum(prod(comb(c,i)for c,i in zip(blocks,ap))*ap[gp]for ap,gp in orb);L.append(f*nc);Meta.append((a,g,h,f))
 G=np.array(cols).T;Y=np.array([int(z*3)for z in w],dtype='int64');print(n,blocks,sw,'rows',len(B),'columns',len(cols),'k',k, 'min b',min(w),flush=True)
 try:x=solve_mod(G%3,Y%3,3,3);print('true mod3 lattice',int(min((Y-G@x)//3)),sum(L[i]*c for i,c in enumerate(x)), 'required',sum(k//i for i in range(1,n+1)),flush=True)
 except AssertionError:print('false mod3 lattice',flush=True);return
 import json
 from pathlib import Path
 J=Path(__file__).parent/'certificate_examples'
 np.savez_compressed('/tmp/maxplane_period'+str(n)+'_'+str(blocks)+str(sw)+'.npz',G=G,Y=Y,L=L)
 sol=milp(np.array(L,dtype=float).tolist()+[0]*len(B),integrality=np.ones(len(L)+len(B)),bounds=Bounds(0,np.inf),constraints=LinearConstraint(np.hstack([G,3*np.eye(len(B),dtype='int64')]),Y,Y),options={'time_limit':tm,'threads':1,'mip_rel_gap':1,'presolve':True})
 print('milp found',sol.x is not None,flush=True)
 if sol.x is not None:
  X=np.rint(sol.x).astype('int64');binx=X[len(L):];X=X[:len(L)];assert min(binx)>=0 and min(X)>=0 and np.array_equal(G@X+3*binx,Y)
  out=dict(n=n,k=k,blocks=blocks,swap=sw,binary=[[b,int(t)]for b,t in zip(B,binx)if t],star=[[a,g,h,int(t)*f]for(a,g,h,f),t in zip(Meta,X)if t]);(J/('native_first_blocks_n%d.json'%n)).write_text(json.dumps(out,separators=(',',':'))+'\n')
if __name__=='__main__':go(tuple(int(x)for x in sys.argv[1].split(',')),int(sys.argv[2]),int(sys.argv[3]))

~~~~~~


<a id="item-c23c4d35a1f9"></a>

### astra_max_plane/one_excess_symmetry.py

~~~~~~py
"""Fixed-point modular test for optimal one-defect systems in augmented dimension."""
import itertools,numpy as np
from math import comb
from collections import defaultdict

def norm(n,good):
 out=[]
 for stars in itertools.combinations(range(2*n-1),n):
  sep=[-1]+list(stars)+[2*n-1];v=tuple(2+sep[i]-sep[i+1]for i in range(n+1))
  if good is None or v[good]>=0:out.append(v)
 return out
def perm(n,s,q,u,v,swap=False,good=None):
 pp=list(range(n+1));sides=([i for i in range(s)if i!=good],[i for i in range(s,n+1)if i!=good])
 if swap:return list(range(s,2*s))+list(range(s))
 for side,l in zip(sides,[u,v]):
  for j in range(l):
   g=side[j*q:(j+1)*q]
   for i,o in zip(g,g[1:]+g[:1]):pp[i]=o
 return pp
def test(n,s,q,good=None,gap=1):
 N=1<<n;M=np.arange(N,dtype='int64');E=(1<<s)-1;X=np.stack([(M>>i)&1 for i in range(n)],axis=1);ns=norm(n,good);out={}
 for a in range((s-(good is not None and good<s))//q+1):
  for b in range((n+1-s-(good is not None and good>=s))//q+1):
   if a==b==0:continue
   pp=perm(n,s,q,a,b,False,good);out[a,b]=check(pp,n,s,q,ns,X,gap)
 if q==2 and good is None and n+1==2*s:out['swap']=check(perm(n,s,q,0,0,True),n,s,q,ns,X,gap)
 return out
def check(pp,n,s,q,ns,X,gap):
 E=(1<<s)-1;full=(1<<(n+1))-1
 def pm(v):return sum(1<<pp[i]for i in range(n+1)if v>>i&1)
 points=[M for M in range(1,1<<n) if pm(M)in(M,M^full)];F=[c for c in ns if tuple(c[i]for i in pp)==c];V=np.array([[int(sum(c[i]for i in range(n) if M>>i&1)==1)for c in F]for M in points],dtype='int64');P=np.eye(len(points),dtype='int64');i=0
 for j in range(len(F)):
  jj=np.flatnonzero(V[i:,j]%q)
  if not len(jj):continue
  t=i+jj[0];V[[i,t]]=V[[t,i]];P[[i,t]]=P[[t,i]];inv=pow(int(V[i,j]),-1,q);V[i]=V[i]*inv%q;P[i]=P[i]*inv%q
  z=V[:,j].copy();z[i]=0;V=(V-z[:,None]*V[i])%q;P=(P-z[:,None]*P[i])%q;i+=1
  if i==len(points):break
 c=P[i:];ok=[k for k in range(q)if not np.any(c@np.array([k+gap*(M==E)for M in points])%q)]
 return (len(points),len(F),ok)
if __name__=='__main__':
 for g in [None,0]:
  for q in [2,3]:print('mark',g,'q',q,test(7,4,q,g))

~~~~~~


<a id="item-919e7aadceca"></a>

### astra_max_plane/one_excess_symmetry_count.py

~~~~~~py
"""Fixed-point modular test for optimal one-defect systems in augmented dimension."""
import itertools,numpy as np
from math import comb
from collections import defaultdict

def norm(n,good):
 out=[]
 for stars in itertools.combinations(range(2*n-1),n):
  sep=[-1]+list(stars)+[2*n-1];v=tuple(2+sep[i]-sep[i+1]for i in range(n+1))
  if good is None or v[good]>=0:out.append(v)
 return out
def perm(n,s,q,u,v,swap=False,good=None):
 pp=list(range(n+1));sides=([i for i in range(s)if i!=good],[i for i in range(s,n+1)if i!=good])
 if swap:return list(range(s,2*s))+list(range(s))
 for side,l in zip(sides,[u,v]):
  for j in range(l):
   g=side[j*q:(j+1)*q]
   for i,o in zip(g,g[1:]+g[:1]):pp[i]=o
 return pp
def test(n,s,q,good=None,gap=1):
 N=1<<n;M=np.arange(N,dtype='int64');E=(1<<s)-1;X=np.stack([(M>>i)&1 for i in range(n)],axis=1);ns=norm(n,good);out={}
 for a in range((s-(good is not None and good<s))//q+1):
  for b in range((n+1-s-(good is not None and good>=s))//q+1):
   if a==b==0:continue
   pp=perm(n,s,q,a,b,False,good);out[a,b]=check(pp,n,s,q,ns,X,gap)
 if q==2 and good is None and n+1==2*s:out['swap']=check(perm(n,s,q,0,0,True),n,s,q,ns,X,gap)
 return out
def check(pp,n,s,q,ns,X,gap):
 E=(1<<s)-1;full=(1<<(n+1))-1
 def pm(v):return sum(1<<pp[i]for i in range(n+1)if v>>i&1)
 points=[M for M in range(1,1<<n) if pm(M)in(M,M^full)];F=[c for c in ns if tuple(c[i]for i in pp)==c];V=np.array([[int(sum(c[i]for i in range(n) if M>>i&1)==1)for c in F]for M in points],dtype='int64');V=np.vstack((V,np.ones((1,len(F)),dtype="int64")));P=np.eye(len(points)+1,dtype='int64');i=0
 for j in range(len(F)):
  jj=np.flatnonzero(V[i:,j]%q)
  if not len(jj):continue
  t=i+jj[0];V[[i,t]]=V[[t,i]];P[[i,t]]=P[[t,i]];inv=pow(int(V[i,j]),-1,q);V[i]=V[i]*inv%q;P[i]=P[i]*inv%q
  z=V[:,j].copy();z[i]=0;V=(V-z[:,None]*V[i])%q;P=(P-z[:,None]*P[i])%q;i+=1
  if i==len(points)+1:break
 c=P[i:];ok=[(k,m)for k in range(q)for m in range(q)if not np.any(c@np.array([k+gap*(M==E)for M in points]+[m])%q)]
 return (len(points),len(F),ok)
if __name__=='__main__':
 for g in [None,0]:
  for q in [2,3]:print('mark',g,'q',q,test(7,4,q,g))

~~~~~~


<a id="item-bba77e156eac"></a>

### astra_max_plane/one_nonunit_high.cpp

~~~~~~cpp
// k=22 adaptation of as-built S7 Walsh enumerator from the parallel cube6 branch; new symmetry reduction exhausts the six-unit defect budget.
// Independent, integer-only reconstruction of ALL possible upper (types 5, 41,
// 32 and 221) parts of a sharp 22-cover in dimension six. Unlike switch.py it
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
Bv fixedA{};int fixedB=1,budget=0,extraK=15;
W fixedW{};vector<int> fixedG;
void initfixed(){
 fixedG.clear();for(int g=0;g<(int)pm.size();g++){bool ok=true;for(int i=0;i<7;i++)if(fixedA[i]!=fixedA[permutations7[g][i]])ok=false;if(ok)fixedG.push_back(g);}
 fixedW={};for(int s:split){int w=0;for(int i=0;i<7;i++)if(s>>i&1)w+=fixedA[i];if(w!=fixedB)continue;
  for(int h=0;h<64;h++)fixedW[h]+=pop(s&walsh[h])%2?-1:1;
 }
}
bool budgetok(const R& p){
 int Six[7],cap=0;for(int i=0;i<7;i++){int t=127^(1<<i);int h=-targetK-fixedW[wid[t]];for(int j:p)h+=(pop(split[j]&t)&1)?-1:1;Six[i]=h;cap-=h;}
 if(cap<0)return false;
 for(int residue=0;residue<10;residue++){int sum=0;bool works=true;for(int i=0;i<7;++i){
   int x=((residue-Six[i])%10+10)%10;if(x%2){works=false;break;}sum+=x/2;}if(works&&30*sum<=cap)return true;}
 return false;
}
vector<pair<R,int>> reduced(){
 vector<pair<R,int>> ret;
 for(int d=0;2*d<=budget;++d){int q=budget-2*d;
  set<R> seen; R v;
  auto gen=[&](auto&&self,int z,int st)->void{
    if(z==d+q){
     if(!budgetok(v))return;R best,im;
     for(int g:fixedG){im.clear();for(int j:v)im.push_back(sr[pm[g][split[j]]]);sort(im.begin(),im.end());if(best.empty()||im<best)best=im;}
     seen.insert(best);return;
    }
    const vector<int>& samples=z<d?edge:tr;
    for(int i=st;i<(int)samples.size();++i){v.push_back(sr[samples[i]]);self(self,z+1,(z+1==d)?0:i);v.pop_back();}
  };gen(gen,0,0);for(auto&p:seen)ret.push_back({p,0});
 }
 return ret;
}
struct Cases{
 int id;R p;W wtar{};vector<int> Gid;Bv nd,ones,ones221,n5;vector<int> sel32;
 set<vector<int>> finalset;set<vector<int>> preseen;array<int,35> ds;array<int,21> dp;
 ll raw=0,seenSwitch=0,passed=0;ofstream& flow;ofstream& colout;
 Cases(int i,const R& prof,ofstream&f,ofstream&fcol):id(i),p(prof),flow(f),colout(fcol){
  for(int h=0;h<64;h++){int t=walsh[h];wtar[h]=(h? -targetK:63*targetK)-fixedW[h];for(int i:p)wtar[h]+=(pop(t&split[i])%2?-1:1);}
  for(int g:fixedG){R v;for(int i:p)v.push_back(sr[pm[g][split[i]]]);sort(v.begin(),v.end());if(v==p)Gid.push_back(g);}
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
  // For pair {i,j}, residual/4 modulo two = # directed 41 arcs entering it from outside.
  // Thus gamma_ij = residual/4 + l_i + l_j equals beta_ij + deg_beta(i)+deg_beta(j).
  u32 gamma=0;int deg[7]={};for(int h=0;h<21;h++){
   int sm=0,ls=0;for(int i=0;i<7;i++){if(!(edge[h]>>i&1))sm+=nd[i];else ls+=ones[i];}
   int residual=wtar[wid[edge[h]]]-a[wid[edge[h]]]-2*sm;if(residual%4)return;
   if((residual/4+ls)&1){gamma|=1u<<h;for(int i=0;i<7;i++)if(edge[h]>>i&1)deg[i]^=1;}
  }
  if(any_of(deg,deg+7,[](int d){return d!=0;}))return;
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
  int d=0;for(int j:p)d+=(pop(split[j])==2);int cap=0;for(int i=0;i<7;i++)cap-=wtar[wid[127^(1<<i)]];
  // Congruence differences independent of #32; early purely generic restriction.
  int req=-1;for(int i=0;i<7;i++){int z=(-2*n5[i]-wtar[wid[127^(1<<i)]])%10;if(z<0)z+=10;if(i&&z!=req)return;req=z;}
  for(int c=0;30*nm+35*c<=cap;c++){
   if((cap-30*nm-35*c)%10!=0)continue;try32(c,0,cs);
  }
 }
 void run(){
  int d=0;for(int j:p)d+=(pop(split[j])==2);int cap=0;for(int i=0;i<7;i++)cap-=wtar[wid[127^(1<<i)]];for(int m=0;30*m<=cap;m++)visit5(0,m);
  int ix=0;for(auto cs:finalset){const W a=fwcols(cs);
   flow<<id<<' '<<ix;for(int h:tr)flow<<' '<<(a[wid[h^127]]-wtar[wid[h^127]])/8;for(int h:edge)flow<<' '<<(a[wid[h]]-wtar[wid[h]])/8;flow<<'\n';
   colout<<id<<' '<<ix;for(int j:cs)colout<<' '<<j;colout<<'\n';ix++;
  }cout<<id<<" switch="<<seenSwitch<<" raw="<<raw<<" feasible-quota="<<passed<<" high-orbits="<<ix<<endl;
 }
};
int main(int ac,char**av){if(ac!=4)return 2;init();targetK=atoi(av[1]);string pre=av[3];ifstream fi(av[2]);int counter=0,plane=0;ofstream f(pre+"-lower.txt"),hi(pre+"-high.txt"),pat(pre+"-patterns.txt");
 while(fi>>budget>>fixedB){for(int&x:fixedA)fi>>x;if(budget<0||budget>9)return 3;initfixed();auto profiles=reduced();
 cout<<"fixed_plane "<<plane<<" fixed_group="<<fixedG.size()<<" excess_budget="<<budget<<" allowed_profiles="<<profiles.size()<<endl;
 for(auto&rec:profiles){pat<<counter<<" "<<plane;for(int j:rec.first)pat<<" "<<split[j];pat<<"\n";Cases cs(counter,rec.first,f,hi);cs.run();counter++;}plane++;f.flush();hi.flush();pat.flush();}
 return 0;
}

~~~~~~


<a id="item-c3eb853494e9"></a>

### astra_max_plane/one_nonunit_secondary.cpp

~~~~~~cpp
// k=22 adaptation of as-built S7 Walsh enumerator from the parallel cube6 branch; new symmetry reduction exhausts the six-unit defect budget.
// Independent, integer-only reconstruction of ALL possible upper (types 5, 41,
// 32 and 221) parts of a sharp 22-cover in dimension six. Unlike switch.py it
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
Bv fixedA{};int fixedB=1,budget=0,extraK=15;
W fixedW{};vector<int> fixedG;
void initfixed(){
 fixedG.clear();for(int g=0;g<(int)pm.size();g++){bool ok=true;for(int i=0;i<7;i++)if(fixedA[i]!=fixedA[permutations7[g][i]])ok=false;if(ok)fixedG.push_back(g);}
 fixedW={};for(int s:split){int w=0;for(int i=0;i<7;i++)if(s>>i&1)w+=fixedA[i];if(w!=fixedB)continue;
  for(int h=0;h<64;h++)fixedW[h]+=pop(s&walsh[h])%2?-1:1;
 }
}
bool budgetok(const R& p){
 int Six[7],cap=0;for(int i=0;i<7;i++){int t=127^(1<<i);int h=-targetK-fixedW[wid[t]];for(int j:p)h+=(pop(split[j]&t)&1)?-1:1;Six[i]=h;cap-=h;}
 if(cap<0)return false;
 for(int residue=0;residue<10;residue++){int sum=0;bool works=true;for(int i=0;i<7;++i){
   int x=((residue-Six[i])%10+10)%10;if(x%2){works=false;break;}sum+=x/2;}if(works&&30*sum<=cap)return true;}
 return false;
}
// Alternate exhaustive defect generation: grow the list one row at a time,
// canonicalizing within fixed-plane stabilizer; do not use top-budget filter.
vector<pair<R,int>> reduced(){
 vector<pair<R,int>> ret;for(int d=0;2*d<=budget;d++){int q=budget-2*d;set<R> now={{}};
  for(int j=0;j<d+q;j++){set<R> next;for(auto&p:now)for(int sm:(j<d?edge:tr)){R t=p;t.push_back(sr[sm]);sort(t.begin(),t.end());
    R best,im;for(int g:fixedG){im.clear();for(int i:t)im.push_back(sr[pm[g][split[i]]]);sort(im.begin(),im.end());if(best.empty()||im<best)best=im;}next.insert(best);}
    now.swap(next);}
  for(auto&p:now)ret.push_back({p,0});
 }return ret;
}
struct Cases{
 int id;R p;W wtar{};vector<int> Gid;Bv nd,ones,ones221,n5;vector<int> sel32;
 set<vector<int>> finalset;set<vector<int>> preseen;array<int,35> ds;array<int,21> dp;
 ll raw=0,seenSwitch=0,passed=0;ofstream& flow;ofstream& colout;
 Cases(int i,const R& prof,ofstream&f,ofstream&fcol):id(i),p(prof),flow(f),colout(fcol){
  for(int h=0;h<64;h++){int t=walsh[h];wtar[h]=(h? -targetK:63*targetK)-fixedW[h];for(int i:p)wtar[h]+=(pop(t&split[i])%2?-1:1);}
  for(int g:fixedG){R v;for(int i:p)v.push_back(sr[pm[g][split[i]]]);sort(v.begin(),v.end());if(v==p)Gid.push_back(g);}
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
  int d=0;for(int j:p)d+=(pop(split[j])==2);int cap=0;for(int i=0;i<7;i++)cap-=wtar[wid[127^(1<<i)]];
  // Congruence differences independent of #32; early purely generic restriction.
  int req=-1;for(int i=0;i<7;i++){int z=(-2*n5[i]-wtar[wid[127^(1<<i)]])%10;if(z<0)z+=10;if(i&&z!=req)return;req=z;}
  for(int c=0;30*nm+35*c<=cap;c++){
   if((cap-30*nm-35*c)%10!=0)continue;try32(c,0,cs);
  }
 }
 void run(){
  int d=0;for(int j:p)d+=(pop(split[j])==2);int cap=0;for(int i=0;i<7;i++)cap-=wtar[wid[127^(1<<i)]];for(int m=0;30*m<=cap;m++)visit5(0,m);
  int ix=0;for(auto cs:finalset){const W a=fwcols(cs);
   flow<<id<<' '<<ix;for(int h:tr)flow<<' '<<(a[wid[h^127]]-wtar[wid[h^127]])/8;for(int h:edge)flow<<' '<<(a[wid[h]]-wtar[wid[h]])/8;flow<<'\n';
   colout<<id<<' '<<ix;for(int j:cs)colout<<' '<<j;colout<<'\n';ix++;
  }cout<<id<<" switch="<<seenSwitch<<" raw="<<raw<<" feasible-quota="<<passed<<" high-orbits="<<ix<<endl;
 }
};
int main(int ac,char**av){if(ac!=4)return 2;init();targetK=atoi(av[1]);string pre=av[3];ifstream fi(av[2]);int counter=0,plane=0;ofstream f(pre+"-lower.txt"),hi(pre+"-high.txt"),pat(pre+"-patterns.txt");
 while(fi>>budget>>fixedB){for(int&x:fixedA)fi>>x;if(budget<0||budget>9)return 3;initfixed();auto profiles=reduced();
 cout<<"fixed_plane "<<plane<<" fixed_group="<<fixedG.size()<<" excess_budget="<<budget<<" allowed_profiles="<<profiles.size()<<endl;
 for(auto&rec:profiles){pat<<counter<<" "<<plane;for(int j:rec.first)pat<<" "<<split[j];pat<<"\n";Cases cs(counter,rec.first,f,hi);cs.run();counter++;}plane++;f.flush();hi.flush();pat.flush();}
}

~~~~~~


<a id="item-e2fa745e5f1c"></a>

### astra_max_plane/one_nonunit_types.py

~~~~~~py
from fractions import Fraction as Q
from math import ceil
from pathlib import Path
import csv,sys
def main(k):
  inp=Path(__file__).with_name('orbits_n6.csv');need=Q(49*k,20);m=ceil(need);seen=set()
  for row in csv.DictReader(inp.open()):
   w=Q(int(row['weight_num']),int(row['weight_den']));r=60*(m-need-1+w)
   if w==1 or r<0 or r>9:continue
   b=int(row['positive_denominator']);a=list(map(int,row['sorted_numerators'].split()))
   seen.add((int(r),b,*sorted(a+[2*b-sum(a)])))
  for rec in sorted(seen):print(*rec)
if __name__=='__main__':main(int(sys.argv[1]))

~~~~~~


<a id="item-9fa674008d31"></a>

### astra_max_plane/paired_partition_counter.py

~~~~~~py
#!/usr/bin/env python3
"""Exact simultaneous cyclic set partitions from NONNEGATIVE port rows p=1-a.
Any number of rows. Inactive labels (zero in every row) are compressed.
Entry count is labelled: equal rows/columns do not identify permutations.
"""
from math import factorial,comb,prod
from functools import lru_cache
from fractions import Fraction

def falling(x,r):
    return 0 if r<0 or r>x else prod(range(x-r+1,x+1))

def coefficients(rows):
    if not rows:raise ValueError('at least one row is required')
    n=len(rows[0]);E=sum(rows[0])
    if not all(len(R)==n and sum(R)==E and all(isinstance(v,int) and v>=0 for v in R) for R in rows):raise ValueError('rows must be nonnegative integral with one total')
    if not 0<=E<n:raise ValueError('require m=N-E>=1')
    active=[j for j in range(n) if any(R[j] for R in rows)]
    s=len(active);inactive=n-s
    if s>2*E:return {},inactive
    P=[]
    for R in rows:
        vals=[R[i] for i in active];ss=[0]*(1<<s)
        for x in range(1,1<<s):
            b=x&-x;ss[x]=ss[x-b]+vals[b.bit_length()-1]
        P.append(ss)
    weight=[0]*(1<<s)
    for x in range(1,1<<s):
        u=P[0][x];g=u+1-x.bit_count()
        if g>=0 and all(R[x]==u for R in P[1:]):weight[x]=factorial(u)//factorial(g)
    @lru_cache(None)
    def f(x):
        if not x:return (1,)
        a=x&-x;z=x-a;y=z;out=[0]*(x.bit_count()+1)
        while True:
            C=y|a;w=weight[C]
            if w:
                for k,v in enumerate(f(x^C)):out[k+1]+=w*v
            if not y:break
            y=(y-1)&z
        return tuple(out)
    return {E+k-s:v for k,v in enumerate(f((1<<s)-1))if v},inactive

def evaluate_raw(co,h):
    return sum(v*falling(h,j) for j,v in co.items())

def count(rows,added=0):
    co,h=coefficients(rows);return evaluate_raw(co,h+added)

def padding_coefficients(rows):
    """Dictionary degree i -> exact coefficient of (t)_i after adjoining t zero-port labels."""
    co,h=coefficients(rows);upper=max(co,default=-1)
    return {i:z for i in range(upper+1)if(z:=sum(comb(j,i)*v*falling(h,j-i)for j,v in co.items() if j>=i))}

def fixed_m(rows):
    """Number of labelled-colour assignments times weights / m!, tracking first m-1 bins."""
    if not rows:raise ValueError
    n=len(rows[0]);E=sum(rows[0]);m=n-E;d=len(rows)
    if not (m>=1 and all(len(R)==n and sum(R)==E and all(isinstance(v,int) and v>=0 for v in R) for R in rows)):raise ValueError
    width=d+1
    D={(0,)*((m-1)*width):1}
    for i in range(n):
        C={};inc=(1,)+tuple(R[i] for R in rows)
        for st,num in D.items():
            C[st]=C.get(st,0)+num # last colour
            for j in range(m-1):
                h=j*width;T=st[:h]+tuple(x+y for x,y in zip(st[h:h+width],inc))+st[h+width:]
                C[T]=C.get(T,0)+num
        D=C
    tot=0
    for st,z in D.items():
        boxes=list(zip(*(iter(st),)*width));last=tuple(x-sum(y[j]for y in boxes)for j,x in enumerate((n,)+(E,)*d))
        boxes.append(last)
        if all(x[0]>=1 and all(u==x[0]-1 for u in x[1:])for x in boxes):tot+=z*prod(factorial(x[0]-1)for x in boxes)
    assert tot%factorial(m)==0;return tot//factorial(m)

if __name__=='__main__':
    import argparse,json
    ap=argparse.ArgumentParser();ap.add_argument('rows',help='JSON array of nonnegative port rows, each summing to N-m')
    ap.add_argument('--pad',type=int,default=0);ap.add_argument('--polynomial',action='store_true');A=ap.parse_args()
    rows=json.loads(A.rows)
    if A.polynomial:print(json.dumps(padding_coefficients(rows),sort_keys=True))
    else:print(count(rows,A.pad))

~~~~~~


<a id="item-37aded566e7d"></a>

### astra_max_plane/polynomial_separator_search.py

~~~~~~py
#!/usr/bin/env python3
"""Exact symmetric polynomial separator on the r-cube, rational Hasse derivatives.
Only report existence when the full integer identity M a=b is checked."""
from itertools import permutations,product
from math import comb,lcm,gcd
from fractions import Fraction
from collections import defaultdict
from sympy.polys.matrices import DomainMatrix as DM
from sympy.polys.domains import ZZ,QQ
import numpy as np,sys,json
from pathlib import Path
def parts(r,D,lo=0):
 if not r:yield ();return
 for x in range(lo,D//r+1):
  for b in parts(r-1,D-x,x):yield (x,)+b
def alpha_pairs(s,r,k):
 for x in parts(s,k-1):
  for y in parts(r-s,k-1-sum(x)):yield x+y
def syst(r,k,degree):
 exps=sorted(parts(r,degree),key=lambda x:(sum(x),x));mons=[list(set(permutations(e)))for e in exps];f={}
 for s in range(1,r+1):
  for a in alpha_pairs(s,r,k):
   row=[]
   for m in mons:
    v=0
    for b in m:
     if a[s:]!=b[s:]:continue
     p=1
     for i in range(s):
      if a[i]>b[i]:p=0;break
      p*=comb(b[i],a[i])
     v+=p
    row.append(v)
   if any(row):f[tuple(row)]=0
 u=(1,)+(0,)*(len(exps)-1); rows=list(f)+[u];bs=[0]*len(f)+[1]
 return exps,rows,bs
def solve(r,k,D,save=True):
 ex,rows,rhs=syst(r,k,D);R=DM.from_list([list(v)+[b] for v,b in zip(rows,rhs)],ZZ).to_sparse()
 RR,den,piv=R.rref_den(method='FF'); N=len(ex)
 if N in piv:return None
 data=RR.to_dok(); x=[0]*N
 for i,j in enumerate(piv):x[j]=int(data.get((i,N),0))
 den=int(den);g=gcd(den,*x);den//=g;x=[a//g for a in x]
 if den<0:den=-den;x=[-a for a in x]
 assert all(sum(a*b for a,b in zip(v,x))==den*h for v,h in zip(rows,rhs))
 terms=[(e,v)for e,v in zip(ex,x)if v]
 if save:
  f=Path(__file__).parent/'certificate_examples'/f'jeps_r{r}_k{k}_D{D}.json'
  f.write_text(json.dumps(dict(r=r,k=k,degree=D,scale=den,symmetric_monomials=terms),separators=(',',':'))+'\n')
 return terms
if __name__=='__main__':
 r=int(sys.argv[1]);mh=int(sys.argv[2])
 for k in range(1,mh+1):
  # Complete-intersection Bezout lower bound; test every value thereafter.
  lo=((2**r-1)*k+2**(r-1)-1)//2**(r-1)
  for D in range(lo,r+2*k):
   P=solve(r,k,D)
   if P is not None:
    print('r,k,D,size',r,k,D,len(P),'lower Bezout',lo,flush=True);break

~~~~~~


<a id="item-e9e96b20c643"></a>

### astra_max_plane/positive_mask_obstruction.py

~~~~~~py
#!/usr/bin/env python3
"""Numerical search for a dual, then rigorous integer-only verification; no infeasibility from solver status."""
from positive_mask_search import system
from scipy.optimize import linprog
from math import gcd
import numpy as np,sys,json
from pathlib import Path
def run(k):
 D=2*k-1;ex,M=system(k,D);A=np.array(M[1:],dtype=float);nr=np.maximum(abs(A).max(axis=1),1);B=A/nr[:,None]
 m=len(B);r=linprog(np.ones(2*m),A_ub=np.c_[-B.T,B.T],b_ub=-np.ones(len(ex)),bounds=(0,None),method='highs',options={'primal_feasibility_tolerance':1e-8})
 if r.x is None:print('no dual support',k,r.status,flush=True);return
 u=(r.x[:m]-r.x[m:])/nr
 for scale in (10**3,10**7,10**11,10**15,10**19,10**24):
  mints=[round(float(f)*scale) for f in u];g=gcd(*mints) or 1;z=[m//g for m in mints];a=[sum(x*y for x,y in zip(z,v))for v in zip(*M[1:])]
  if min(a)<=0:continue
  wo=[(i,v)for i,v in enumerate(z)if v];c=dict(k=k,D=D,positive_dual=wo,min_coefficient=min(a),terms=len(ex));f=Path(__file__).parent/'certificate_examples'/f'positive_obstruction3_k{k}.json';f.write_text(json.dumps(c,separators=(',',':'))+'\n')
  print('exact positive-dual lower',k,'Dmin>=',D+1,'used',len(wo),'minstrict',min(a),flush=True);return
 print('rounded dual not certified',k,flush=True)
if __name__=='__main__':
 for k in range(int(sys.argv[1]),int(sys.argv[2])+1):run(k)

~~~~~~


<a id="item-9b56d0dd2841"></a>

### astra_max_plane/positive_mask_search.py

~~~~~~py
#!/usr/bin/env python3
"""Positive trivariate dyadic mask symbols: use floating LP only to find a support; independent exact positive rationals accepted."""
from polynomial_separator_search import parts,alpha_pairs
from itertools import permutations,product
from math import comb,lcm,gcd
from pathlib import Path
from fractions import Fraction as F
import sys,json
import numpy as np
from scipy.optimize import linprog
from scipy.linalg import qr
from sympy import Matrix,ZZ
from sympy.polys.matrices import DomainMatrix as DM
def system(k,D):
 r=3;ex=sorted(parts(r,D),key=lambda x:(sum(x),x));mo=[set(permutations(z)) for z in ex]
 rows=[[len(m)for m in mo]]
 for s in range(1,r+1):
  for a in alpha_pairs(s,r,k):
   row=[]
   for m in mo:
    ww=0
    for b in m:
     if any(b[j]<a[j]for j in range(r)):continue
     t=(-1)**((sum(b[:s])-sum(a[:s]))%2)
     for i,j in zip(a,b):t*=comb(j,i)
     ww+=t
    row.append(ww)
   if any(row):rows.append(row)
 return ex,rows
def run(k,D):
 ex,M=system(k,D);rhs=[1]+[0]*(len(M)-1);A=np.asarray(M,dtype=float);fac=np.maximum(np.max(np.abs(A),axis=1),1);B=A/fac[:,None];c=np.array(rhs)/fac
 res=linprog(np.zeros(len(ex)),A_eq=B,b_eq=c,bounds=(0,None),method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
 if res.x is None:print("no numerical support",k,D,res.status,flush=True);return False
 for tol in (1e-8,1e-12,1e-15):
  ix=[j for j,v in enumerate(res.x)if v>tol]
  Q=DM.from_list([[v[j] for j in ix]+[z]for v,z in zip(M,rhs)],ZZ).to_sparse()
  R,den,pv=Q.rref_den(method='FF');N=len(ix)
  if N in pv:continue
  y=[0]*N;sp=R.to_dok()
  for i,j in enumerate(pv):y[j]=int(sp.get((i,N),0))
  den=int(den);g=gcd(den,*y);den//=g;y=[t//g for t in y]
  if den<0:den=-den;y=[-t for t in y]
  if min(y)<0:continue
  assert sum(y[t]*M[0][j]for t,j in enumerate(ix))==den and all(not sum(y[t]*M[l][j]for t,j in enumerate(ix))for l in range(1,len(M)))
  jj=[dict(exponents=ex[j],weight=y[t])for t,j in enumerate(ix)if y[t]];cer=dict(n=3,k=k,total_degree=D,denominator=den,terms=jj)
  p=Path(__file__).parent/'certificate_examples'/f'positive_filter_n3_k{k}_D{D}.json';p.write_text(json.dumps(cer,separators=(',',':'))+'\n')
  print('exact positive support',k,D,len(jj),'den',den,flush=True);return True
 print('failed exact certification',k,D,flush=True);return False
if __name__=='__main__':
 from math import ceil
 for k in range(int(sys.argv[1]),int(sys.argv[2])+1):
  for D in range(max(3,ceil(11*k/6)),2*k+2):
   if run(k,D):break

~~~~~~


<a id="item-7cc4037f3418"></a>

### astra_max_plane/q15_packing.cpp

~~~~~~cpp
// k=22 adaptation of as-built S7 Walsh enumerator from the parallel cube6 branch; new symmetry reduction exhausts the six-unit defect budget.
// Independent, integer-only reconstruction of ALL possible upper (types 5, 41,
// 32 and 221) parts of a sharp 22-cover in dimension six. Unlike switch.py it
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
using namespace std;
using u32=uint32_t;using ll=long long;
using Bv=array<int,7>;using W=array<int,64>;using G=array<int,7>;using R=vector<int>;
const int I7=127;int pop(int m){return __builtin_popcount((unsigned)m);}
vector<Bv> cols;map<Bv,int> colid;vector<int> split,walsh,edge,tr;int sr[128],wid[128],er[128];
vector<W> fw;vector<G> permutations7;vector<array<int,128>> pm;vector<vector<int>> pc;
array<u32,64> cuttable{};array<u32,128> induced{};array<int,21> emaskid{}; array<int,7> c5;int c32[7][7],c41[7][7];vector<int> c221[7];vector<int> sorted32;
int targetK=15;int inputS=0,inputD=0;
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
 for(int j=0;j<21;j++)emaskid[j]=edge[j];for(int m=0;m<128;m++)for(int j=0;j<21;j++){if(m<64&&(pop(m&edge[j])&1))cuttable[m]|=1u<<j;if((edge[j]&m)==edge[j])induced[m]|=1u<<j;}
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
// Each canonical label order sorts bidegrees (incidences in pairs, triples).
// Within a tie-block every relabeling is tested; sorted masks are then compared.
R canonical(const R& p){
 array<int,7> degree{};for(int x:p)for(int i=0;i<7;++i)if(split[x]&(1<<i))
 degree[i]+=pop(split[x])==1?512:pop(split[x])==2?32:1;
 G sortorder={0,1,2,3,4,5,6};stable_sort(sortorder.begin(),sortorder.end(),[&](int i,int j){return degree[i]<degree[j];});
 vector<pair<int,int>> groups;for(int i=0,j;i<7;i=j){j=i+1;while(j<7&&degree[sortorder[i]]==degree[sortorder[j]])++j;groups.push_back({i,j});}
 R best;auto rec=[&](auto&&self,int block)->void{
  if(block<(int)groups.size()){
   auto [i,j]=groups[block];sort(sortorder.begin()+i,sortorder.begin()+j);
   do self(self,block+1);while(next_permutation(sortorder.begin()+i,sortorder.begin()+j));return;
  }
  G g{};for(int i=0;i<7;++i)g[sortorder[i]]=i;
  R im;for(int r:p){int y=0;for(int z=split[r];z;z&=z-1)y|=1<<g[__builtin_ctz(z)];im.push_back(sr[y]);}sort(im.begin(),im.end());
  if(best.empty()||im<best)best=im;
 };
 rec(rec,0);return best;
}

// Compact cycle space of K7 represented by the 15 edges avoiding label 6.
// Even-degree condition uniquely recovers all six missing edge bits.
int eshort[21],triShort[128],allshort=(1<<15)-1;
array<int,1<<15> minEdge;
map<int,vector<unsigned char>> reachable;
void initPatterns(){int w=0;for(int i=0;i<21;i++)if(!(edge[i]&64))eshort[i]=1<<w++;
 for(int h:tr)for(int i=0;i<21;i++)if((h&edge[i])==edge[i])triShort[h]|=eshort[i];
 minEdge.fill(99);
 for(u32 x=0;x<(1u<<21);++x){int par=0,code=0;for(u32 z=x;z;z&=z-1){int i=__builtin_ctz(z);par^=edge[i];code^=eshort[i];}for(int i=0;i<21;i++)if(pop(par&edge[i])%2)code^=eshort[i];minEdge[code]=min(minEdge[code],pop(x));}
}
const vector<unsigned char>& filter(int Le,int Lo,int available){
 int key=((Le+1)*20+Lo+1)*128+available;auto it=reachable.find(key);if(it!=reachable.end())return it->second;
 vector<unsigned char> v(1<<15);for(int x=0;x<(1<<15);x++)v[x]=(Le>=0&&minEdge[x]<=Le&&(minEdge[x]%2==0))||(Lo>=0&&minEdge[x^allshort]<=Lo&&(minEdge[x^allshort]%2==1));
 // B_cur can be altered only by triangles entirely among remaining vertex labels;
 // saturate admissible parity vectors under that binary subspace.
 int bs[15]={};for(int t:tr)if((available&t)==t){int h=triShort[t],g=h;while(g){int u=__builtin_ctz(g);if(!bs[u]){bs[u]=g;for(int y=0;y<(1<<15);y++){unsigned char z=v[y]|v[y^h];v[y]=v[y^h]=z;}break;}g^=bs[u];}}
 return reachable.emplace(key,move(v)).first->second;
}
vector<pair<R,int>> defects(){
 vector<pair<R,int>> ret;
 // Enumerate pair configurations up to label permutation; for each generate exact degree sequences
 // of the triple multiset from the necessary top Walsh residues BEFORE listing triples.
 initPatterns();for(int d=inputD;d<=inputD;++d){
  set<R> paircur={{}};if(inputS)paircur={{sr[1]}};for(int z=0;z<d;++z){set<R> next;for(auto&p:paircur)for(int e:edge){R t=p;t.push_back(sr[e]);next.insert(canonical(t));}paircur.swap(next);}
  set<R> all;ll labeled=0;
  int q=15-10*inputS-2*d,cap=(7*targetK+15-5*inputS-5*d)/30;
  for(const R&ep:paircur){
   Bv degP{};for(int r:ep)for(int i=0;i<7;++i)if(split[r]&(1<<i))degP[i]+=(pop(split[r])==1?-1:1);
   vector<int> sg;for(int g=0;g<5040;++g){R im;for(int r:ep)im.push_back(sr[pm[g][split[r]]]);sort(im.begin(),im.end());if(im==ep)sg.push_back(g);}
   set<Bv> allowed,deg_seen;
   Bv a{},tv{};
   auto fromA=[&](auto&&self,int h,int l)->void{
    if(h<7){for(int v=0;v<=l;++v){a[h]=v;self(self,h+1,l-v);}return;}
    for(int common=0;common<5;++common){
     auto degs=[&](auto&&rec,int ix,int sum)->void{
      if(ix==7){if(sum==3*q)allowed.insert(tv);return;}
      for(int t=((common-a[ix]+degP[ix])%5+5)%5;t<=q&&sum+t<=3*q;t+=5){tv[ix]=t;rec(rec,ix+1,sum+t);}
     };degs(degs,0,0);
    }
   };fromA(fromA,0,cap);
   for(auto&t:allowed){if(deg_seen.count(t))continue;
    vector<int> sgt;for(auto g:sg){Bv im{};for(int i=0;i<7;++i)im[permutations7[g][i]]=t[i];deg_seen.insert(im);if(im==t)sgt.push_back(g);}
    // Six-Walsh nonnegativity before generating any triple multigraph.
    Bv degs{};for(int i=0;i<7;i++)degs[i]=t[i]-degP[i];int kap=7*targetK+15-5*inputS-5*d;
    int Le=-1,Lo=-1;
    for(int rr=0;rr<5;rr++){Bv ax{};int A=0;for(int i=0;i<7;i++)A+=(ax[i]=((rr-degs[i])%5+5)%5);
     for(int B=0;30*A+35*B<=kap;B++){int rest=kap-30*A-35*B;if(rest%10)continue;
      int deficit=0;bool ok=true;for(int i=0;i<7;i++){int Fi=-targetK-inputS+d-q+2*degs[i];int val=-4*A-5*B-2*ax[i]-Fi;if(val%10){ok=false;break;}deficit+=max(0,-val/10);}if(!ok||deficit>B)continue;
      int l=B+rest/10;if(l%2)Lo=max(Lo,l);else Le=max(Le,l);
     }}if(max(Le,Lo)<0)continue;
    int pcod=0,pd=0;for(int j:ep){int m=split[j];if(pop(m)!=2)continue;pcod^=eshort[er[m]];pd^=m;}
    for(int j=0;j<21;j++)if(pop(pd&edge[j])%2)pcod^=eshort[j];
    if((1+d)%2)pcod^=allshort;
    R cur=ep;set<R> done;
    int parity=0;auto make=[&](auto&&rec,Bv demand)->void{int mask=0;for(int i=0;i<7;i++)if(demand[i])mask|=1<<i;if(!filter(Le,Lo,mask)[parity^pcod])return;
     int left=accumulate(demand.begin(),demand.end(),0)/3;int mx=*max_element(demand.begin(),demand.end());if(mx>left)return;
     if(!left){++labeled;R best,im;for(int g:sgt){im.clear();for(int r:cur)im.push_back(sr[pm[g][split[r]]]);sort(im.begin(),im.end());if(best.empty()||im<best)best=im;}
       done.insert(best);return;}
     int v=-1;for(int i=0;i<7;++i)if(demand[i]>0&&(v<0||demand[i]<demand[v]))v=i;
     vector<int> op;for(int h:tr)if(h&(1<<v)){bool ok=true;for(int i=0;i<7;++i)if((h&(1<<i))&&!demand[i])ok=false;if(ok)op.push_back(h);}
     auto stars=[&](auto&&choose,int st,Bv l)->void{if(!l[v]){rec(rec,l);return;}for(int j=st;j<(int)op.size();++j){auto a=l;bool ok=true;for(int i=0;i<7;++i)if(op[j]&(1<<i))if(--a[i]<0)ok=false;if(!ok)continue;cur.push_back(sr[op[j]]);parity^=triShort[op[j]];choose(choose,j,a);parity^=triShort[op[j]];cur.pop_back();}};
     stars(stars,0,demand);
    };
    make(make,t);
    // Distinct degree streams have already been quotiented by sg. Sort all image representatives in one common scheme for subsequent stability computation.
    for(auto&profile:done)ret.push_back({profile,0});
   }
  }
  cout<<"d="<<d<<" pair_orbits="<<paircur.size()<<" orbit_reps_after_mod5="<<ret.size()<<" raw_degree_constrained_profiles="<<labeled<<endl;
  for(auto&v:all)ret.push_back({v,0});
 }
 return ret;
}
struct Cases{
 int id;R p;W wtar{};vector<int> Gid;Bv nd,ones,ones221,n5;vector<int> sel32;
 set<vector<int>> finalset;set<vector<int>> preseen;array<int,35> ds;array<int,21> dp;
 ll raw=0,seenSwitch=0,passed=0;ofstream& flow;ofstream& colout;
 Cases(int i,const R& prof,ofstream&f,ofstream&fcol):id(i),p(prof),flow(f),colout(fcol){
  for(int h=0;h<64;h++){int t=walsh[h];wtar[h]=h? -targetK:63*targetK;for(int i:p)wtar[h]+=(pop(t&split[i])%2?-1:1);}
  Bv degree{};for(int row:p)for(int i=0;i<7;i++)if(split[row]>>i&1)degree[i]+=pop(split[row])==1?512:pop(split[row])==2?32:1;
  static map<Bv,vector<int>> sym;auto it=sym.find(degree);if(it==sym.end()){vector<int> c;for(int g=0;g<(int)pm.size();g++){bool ok=true;for(int i=0;i<7;i++)if(degree[i]!=degree[permutations7[g][i]]){ok=false;break;}if(ok)c.push_back(g);}it=sym.emplace(degree,move(c)).first;}
  for(int g:it->second){R v;for(int i:p)v.push_back(sr[pm[g][split[i]]]);sort(v.begin(),v.end());if(v==p)Gid.push_back(g);}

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
 int base221;vector<int> prefixGroup[7];set<vector<int>> orbit221[7];bool use221=false;
 bool keep221(int i,const vector<int>&cs){if(!use221||prefixGroup[i].size()<=1)return true;
  vector<int> best,im;for(int g:prefixGroup[i]){im.clear();for(int j=base221;j<(int)cs.size();j++)im.push_back(pc[g][cs[j]]);sort(im.begin(),im.end());if(best.empty()||im<best)best=im;}return orbit221[i].insert(best).second;}
 void start221(vector<int>&cs){int tot=accumulate(ones221.begin(),ones221.end(),0);use221=Gid.size()>1&&tot>1;base221=cs.size();
  if(use221){for(int i=0;i<7;i++){prefixGroup[i].clear();orbit221[i].clear();}vector<int> s0=cs;sort(s0.begin(),s0.end());int groups=0;for(int g:Gid){bool good=true;for(int i=0;i<7;i++)if(ones221[i]!=ones221[permutations7[g][i]])good=false;if(!good)continue;vector<int> im;for(int j:cs)im.push_back(pc[g][j]);sort(im.begin(),im.end());if(im!=s0)continue;groups++;
   for(int h=0;h<7;h++){bool ok=true;for(int i=0;i<=h;i++)if(ones221[i]&&permutations7[g][i]>h)ok=false;if(ok)prefixGroup[h].push_back(g);} }if(groups<=1)use221=false;}
  assign221(0,ones221[0],0,cs); }
 array<int,35> packcap;int emult[21],einq[21][5],bad221[462][8];bool packReady=false;
 void preparePacks(){if(packReady)return;packReady=true;for(int i=0;i<21;i++){int h=0;for(int r=0;r<35;r++)if((edge[i]&tr[r])==edge[i])einq[i][h++]=r;assert(h==5);}for(int k=0;k<7;k++)for(int j:c221[k]){int h=0;for(int r=0;r<35;r++)if(fw[j][wid[tr[r]^127]]==-4)bad221[j][h++]=r;assert(h==8);}}
 bool orientArcs(const vector<int>&es,int at,Bv& l,vector<int>& cs){if(at==(int)es.size())return true;int e=edge[es[at]],i=__builtin_ctz(e),j=__builtin_ctz(e^(1<<i));for(int a:{i,j}){if(l[a]==0)continue;int b=i+j-a;l[a]--;cs.push_back(c41[a][b]);if(orientArcs(es,at+1,l,cs))return true;cs.pop_back();l[a]++;}return false;}
 void doubles(int st,int left,vector<int>&cs){
   if(!left){int nt=cs.size();vector<int> es;for(int j=0;j<21;j++)for(int k=0;k<emult[j];k++)es.push_back(j);Bv l=ones;if(!orientArcs(es,0,l,cs))return;
    // The disjoint column expressions for every degree 0,2,4,6 character depend only on the undirected edge multigraph and its outdegree prescription; one realizing orientation suffices.
    start221(cs);cs.resize(nt);return;}
   for(int e=st;e<21;e++){bool ok=true;for(int r:einq[e])if(!packcap[r])ok=false;if(!ok)continue;emult[e]+=2;for(int r:einq[e])packcap[r]--;
    doubles(e,left-1,cs);emult[e]-=2;for(int r:einq[e])packcap[r]++;}
 }
 void undirected(const W&a,u32 beta,vector<int>&cs){preparePacks();for(int e=0;e<21;e++)emult[e]=(beta>>e)&1;
  for(int r=0;r<35;r++){int t=tr[r],v=a[wid[t^127]]-wtar[wid[t^127]];for(int i=0;i<7;i++)if(t>>i&1)v+=4*ones221[i]-2*ones[i];
   v-=4*__builtin_popcount(beta&induced[t]);if(v<0||v%8)return;packcap[r]=v/8;}
  int nm=accumulate(ones.begin(),ones.end(),0);doubles(0,(nm-pop(beta))/2,cs);}
 void assign221(int i,int left,int start,vector<int>& cs){
  if(i==7){finish(cs);return;}
  if(!left){if(!keep221(i,cs))return;if(i==6)finish(cs);else assign221(i+1,ones221[i+1],0,cs);return;}
  for(int j=start;j<15;j++){int v=c221[i][j];bool ok=true;for(int r:bad221[v])if(!packcap[r])ok=false;if(!ok)continue;for(int r:bad221[v])packcap[r]--;cs.push_back(v);assign221(i,left-1,j,cs);cs.pop_back();for(int r:bad221[v])packcap[r]++;}
 }
 void row41(int v,int to,int rem,u32 beta,const array<int,7>&order,vector<int>& cs){
  if(v==7){if(!beta)start221(cs);return;}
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
   undirected(a,beta,cs);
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
  int d=0;for(int j:p)d+=(pop(split[j])==2);int cap=7*targetK+15-5*inputS-5*d;
  // Congruence differences independent of #32; early purely generic restriction.
  int req=-1;int nv=0;for(int i=0;i<7;i++){int v=n5[i];for(int j:p)if((split[j]>>i)&1)v+=(pop(split[j])==2?-1:1);v=(v%5+5)%5;if(i&&v!=req)return;req=v;}
  for(int c=0;30*nm+35*c<=cap;c++){
   if((cap-30*nm-35*c)%10!=0)continue;try32(c,0,cs);
  }
 }
 void run(){
  // Since 30A<=120, every allowed count a_i is strictly below 5; all are therefore fixed by one residue.
  int cap=7*targetK+15-5*inputS-5*inputD;Bv v{};for(int x:p)for(int i=0;i<7;i++)if(split[x]>>i&1)v[i]+=pop(split[x])==2?-1:1;
  for(int r=0;r<5;r++){int A=0;for(int i=0;i<7;i++){n5[i]=((r-v[i])%5+5)%5;A+=n5[i];}if(30*A>cap)continue;vector<int> cs;for(int i=0;i<7;i++)cs.insert(cs.end(),n5[i],c5[i]);for(int b=0;30*A+35*b<=cap;b++)if((cap-30*A-35*b)%10==0)try32(b,0,cs);}
  int ix=0;for(auto cs:finalset){const W a=fwcols(cs);
   flow<<id<<' '<<ix;for(int h:tr)flow<<' '<<(a[wid[h^127]]-wtar[wid[h^127]])/8;for(int h:edge)flow<<' '<<(a[wid[h]]-wtar[wid[h]])/8;flow<<'\n';
   colout<<id<<' '<<ix;for(int j:cs)colout<<' '<<j;colout<<'\n';ix++;
  }cout<<id<<" switch="<<seenSwitch<<" raw="<<raw<<" feasible-quota="<<passed<<" high-orbits="<<ix<<endl;
 }
};
int main(int ac,char**av){if(ac!=7)return 2;string pre=av[1];inputS=atoi(av[2]);inputD=atoi(av[3]);int lo=atoi(av[5]),hi=atoi(av[6]);init();ifstream pat(av[4]);ofstream f(pre+"-lower.txt"),cs(pre+"-high.txt");string line;int count=0;while(getline(pat,line)){istringstream si(line);int i,v;si>>i;if(i<lo)continue;if(i>=hi)break;R p;while(si>>v)p.push_back(sr[v]);Cases h(i,p,f,cs);h.run();count++;if(count%1000==0){f.flush();cs.flush();}}cerr<<"checked="<<count<<endl;}

~~~~~~


<a id="item-a3dad180e8bf"></a>

### astra_max_plane/q15_partial.cpp

~~~~~~cpp
// k=22 adaptation of as-built S7 Walsh enumerator from the parallel cube6 branch; new symmetry reduction exhausts the six-unit defect budget.
// Independent, integer-only reconstruction of ALL possible upper (types 5, 41,
// 32 and 221) parts of a sharp 22-cover in dimension six. Unlike switch.py it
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
using namespace std;
using u32=uint32_t;using ll=long long;
using Bv=array<int,7>;using W=array<int,64>;using G=array<int,7>;using R=vector<int>;
const int I7=127;int pop(int m){return __builtin_popcount((unsigned)m);}
vector<Bv> cols;map<Bv,int> colid;vector<int> split,walsh,edge,tr;int sr[128],wid[128],er[128];
vector<W> fw;vector<G> permutations7;vector<array<int,128>> pm;vector<vector<int>> pc;
array<u32,64> cuttable{};array<u32,128> induced{};array<int,21> emaskid{}; array<int,7> c5;int c32[7][7],c41[7][7];vector<int> c221[7];vector<int> sorted32;
int targetK=15;int inputS=0,inputD=0;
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
 for(int j=0;j<21;j++)emaskid[j]=edge[j];for(int m=0;m<128;m++)for(int j=0;j<21;j++){if(m<64&&(pop(m&edge[j])&1))cuttable[m]|=1u<<j;if((edge[j]&m)==edge[j])induced[m]|=1u<<j;}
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
// Each canonical label order sorts bidegrees (incidences in pairs, triples).
// Within a tie-block every relabeling is tested; sorted masks are then compared.
R canonical(const R& p){
 array<int,7> degree{};for(int x:p)for(int i=0;i<7;++i)if(split[x]&(1<<i))
 degree[i]+=pop(split[x])==1?512:pop(split[x])==2?32:1;
 G sortorder={0,1,2,3,4,5,6};stable_sort(sortorder.begin(),sortorder.end(),[&](int i,int j){return degree[i]<degree[j];});
 vector<pair<int,int>> groups;for(int i=0,j;i<7;i=j){j=i+1;while(j<7&&degree[sortorder[i]]==degree[sortorder[j]])++j;groups.push_back({i,j});}
 R best;auto rec=[&](auto&&self,int block)->void{
  if(block<(int)groups.size()){
   auto [i,j]=groups[block];sort(sortorder.begin()+i,sortorder.begin()+j);
   do self(self,block+1);while(next_permutation(sortorder.begin()+i,sortorder.begin()+j));return;
  }
  G g{};for(int i=0;i<7;++i)g[sortorder[i]]=i;
  R im;for(int r:p){int y=0;for(int z=split[r];z;z&=z-1)y|=1<<g[__builtin_ctz(z)];im.push_back(sr[y]);}sort(im.begin(),im.end());
  if(best.empty()||im<best)best=im;
 };
 rec(rec,0);return best;
}
vector<pair<R,int>> defects(){
 vector<pair<R,int>> ret;
 // Enumerate pair configurations up to label permutation; for each generate exact degree sequences
 // of the triple multiset from the necessary top Walsh residues BEFORE listing triples.
 for(int d=inputD;d<=inputD;++d){
  set<R> paircur={{}};if(inputS)paircur={{sr[1]}};for(int z=0;z<d;++z){set<R> next;for(auto&p:paircur)for(int e:edge){R t=p;t.push_back(sr[e]);next.insert(canonical(t));}paircur.swap(next);}
  set<R> all;ll labeled=0;
  int q=15-10*inputS-2*d,cap=(7*targetK+15-5*inputS-5*d)/30;
  for(const R&ep:paircur){
   Bv degP{};for(int r:ep)for(int i=0;i<7;++i)if(split[r]&(1<<i))degP[i]+=(pop(split[r])==1?-1:1);
   vector<int> sg;for(int g=0;g<5040;++g){R im;for(int r:ep)im.push_back(sr[pm[g][split[r]]]);sort(im.begin(),im.end());if(im==ep)sg.push_back(g);}
   set<Bv> allowed,deg_seen;
   Bv a{},tv{};
   auto fromA=[&](auto&&self,int h,int l)->void{
    if(h<7){for(int v=0;v<=l;++v){a[h]=v;self(self,h+1,l-v);}return;}
    for(int common=0;common<5;++common){
     auto degs=[&](auto&&rec,int ix,int sum)->void{
      if(ix==7){if(sum==3*q)allowed.insert(tv);return;}
      for(int t=((common-a[ix]+degP[ix])%5+5)%5;t<=q&&sum+t<=3*q;t+=5){tv[ix]=t;rec(rec,ix+1,sum+t);}
     };degs(degs,0,0);
    }
   };fromA(fromA,0,cap);
   for(auto&t:allowed){if(deg_seen.count(t))continue;
    vector<int> sgt;for(auto g:sg){Bv im{};for(int i=0;i<7;++i)im[permutations7[g][i]]=t[i];deg_seen.insert(im);if(im==t)sgt.push_back(g);}
    R cur=ep;set<R> done;
    auto make=[&](auto&&rec,Bv demand)->void{
     int left=accumulate(demand.begin(),demand.end(),0)/3;int mx=*max_element(demand.begin(),demand.end());if(mx>left)return;
     if(!left){++labeled;R best,im;for(int g:sgt){im.clear();for(int r:cur)im.push_back(sr[pm[g][split[r]]]);sort(im.begin(),im.end());if(best.empty()||im<best)best=im;}
       done.insert(best);return;}
     int v=-1;for(int i=0;i<7;++i)if(demand[i]>0&&(v<0||demand[i]<demand[v]))v=i;
     vector<int> op;for(int h:tr)if(h&(1<<v)){bool ok=true;for(int i=0;i<7;++i)if((h&(1<<i))&&!demand[i])ok=false;if(ok)op.push_back(h);}
     auto stars=[&](auto&&choose,int st,Bv l)->void{if(!l[v]){rec(rec,l);return;}for(int j=st;j<(int)op.size();++j){auto a=l;bool ok=true;for(int i=0;i<7;++i)if(op[j]&(1<<i))if(--a[i]<0)ok=false;if(!ok)continue;cur.push_back(sr[op[j]]);choose(choose,j,a);cur.pop_back();}};
     stars(stars,0,demand);
    };
    make(make,t);
    // Distinct degree streams have already been quotiented by sg. Sort all image representatives in one common scheme for subsequent stability computation.
    for(auto&profile:done)all.insert(profile);
   }
  }
  cout<<"d="<<d<<" pair_orbits="<<paircur.size()<<" orbit_reps_after_mod5="<<all.size()<<" raw_degree_constrained_profiles="<<labeled<<endl;
  for(auto&v:all)ret.push_back({v,0});
 }
 return ret;
}
struct Cases{
 int id;R p;W wtar{};vector<int> Gid;Bv nd,ones,ones221,n5;vector<int> sel32;
 set<vector<int>> finalset;set<vector<int>> preseen;array<int,35> ds;array<int,21> dp;
 ll raw=0,seenSwitch=0,passed=0;ofstream& flow;ofstream& colout;
 Cases(int i,const R& prof,ofstream&f,ofstream&fcol):id(i),p(prof),flow(f),colout(fcol){
  for(int h=0;h<64;h++){int t=walsh[h];wtar[h]=h? -targetK:63*targetK;for(int i:p)wtar[h]+=(pop(t&split[i])%2?-1:1);}
  Bv degree{};for(int row:p)for(int i=0;i<7;i++)if(split[row]>>i&1)degree[i]+=pop(split[row])==1?512:pop(split[row])==2?32:1;
  static map<Bv,vector<int>> sym;auto it=sym.find(degree);if(it==sym.end()){vector<int> c;for(int g=0;g<(int)pm.size();g++){bool ok=true;for(int i=0;i<7;i++)if(degree[i]!=degree[permutations7[g][i]]){ok=false;break;}if(ok)c.push_back(g);}it=sym.emplace(degree,move(c)).first;}
  for(int g:it->second){R v;for(int i:p)v.push_back(sr[pm[g][split[i]]]);sort(v.begin(),v.end());if(v==p)Gid.push_back(g);}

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
  // For pair {i,j}, residual/4 modulo two = # directed 41 arcs entering it from outside.
  // Thus gamma_ij = residual/4 + l_i + l_j equals beta_ij + deg_beta(i)+deg_beta(j).
  u32 gamma=0;int deg[7]={};for(int h=0;h<21;h++){
   int sm=0,ls=0;for(int i=0;i<7;i++){if(!(edge[h]>>i&1))sm+=nd[i];else ls+=ones[i];}
   int residual=wtar[wid[edge[h]]]-a[wid[edge[h]]]-2*sm;if(residual%4)return;
   if((residual/4+ls)&1){gamma|=1u<<h;for(int i=0;i<7;i++)if(edge[h]>>i&1)deg[i]^=1;}
  }
  if(any_of(deg,deg+7,[](int d){return d!=0;}))return;
  int nm=accumulate(ones.begin(),ones.end(),0);
  for(int s=0;s<64;s++){
   u32 beta=gamma^cuttable[s];
   int m=pop(beta);if(m>nm || ((m^nm)&1))continue;
   // Necessary Hall inequality for one outgoing arc assigned to each odd undirected edge.
   bool ok=true;for(int mask=0;mask<128&&ok;mask++){
    int need=__builtin_popcount(beta&induced[mask]),avail=0;for(int i=0;i<7;i++)if(mask>>i&1)avail+=ones[i];if(need>avail)ok=false;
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
  int d=0;for(int j:p)d+=(pop(split[j])==2);int cap=7*targetK+15-5*inputS-5*d;
  // Congruence differences independent of #32; early purely generic restriction.
  int req=-1;int nv=0;for(int i=0;i<7;i++){int v=n5[i];for(int j:p)if((split[j]>>i)&1)v+=(pop(split[j])==2?-1:1);v=(v%5+5)%5;if(i&&v!=req)return;req=v;}
  for(int c=0;30*nm+35*c<=cap;c++){
   if((cap-30*nm-35*c)%10!=0)continue;try32(c,0,cs);
  }
 }
 void run(){
  // Since 30A<=120, every allowed count a_i is strictly below 5; all are therefore fixed by one residue.
  int cap=7*targetK+15-5*inputS-5*inputD;Bv v{};for(int x:p)for(int i=0;i<7;i++)if(split[x]>>i&1)v[i]+=pop(split[x])==2?-1:1;
  for(int r=0;r<5;r++){int A=0;for(int i=0;i<7;i++){n5[i]=((r-v[i])%5+5)%5;A+=n5[i];}if(30*A>cap)continue;vector<int> cs;for(int i=0;i<7;i++)cs.insert(cs.end(),n5[i],c5[i]);for(int b=0;30*A+35*b<=cap;b++)if((cap-30*A-35*b)%10==0)try32(b,0,cs);}
  int ix=0;for(auto cs:finalset){const W a=fwcols(cs);
   flow<<id<<' '<<ix;for(int h:tr)flow<<' '<<(a[wid[h^127]]-wtar[wid[h^127]])/8;for(int h:edge)flow<<' '<<(a[wid[h]]-wtar[wid[h]])/8;flow<<'\n';
   colout<<id<<' '<<ix;for(int j:cs)colout<<' '<<j;colout<<'\n';ix++;
  }cout<<id<<" switch="<<seenSwitch<<" raw="<<raw<<" feasible-quota="<<passed<<" high-orbits="<<ix<<endl;
 }
};
int main(int ac,char**av){
 if(ac<4)return 2;inputS=atoi(av[2]);inputD=atoi(av[3]);if(inputS<0||inputS>1||inputD<0||2*inputD+10*inputS>15)return 3; init();auto d=defects();string pre=ac>1?av[1]:"q22";ofstream f(pre+"-lower.txt");ofstream cs(pre+"-high.txt");
 int lo=ac>4?atoi(av[4]):0,hi=ac>5?atoi(av[5]):(int)d.size();
 ofstream pat(pre+"-patterns.txt");for(int i=0;i<(int)d.size();++i){pat<<i;for(int x:d[i].first)pat<<" "<<split[x];pat<<"\n";}pat.close();
 cout<<"defect-orbits="<<d.size()<<endl;
 for(int i=lo;i<min(hi,(int)d.size());i++){Cases h(i,d[i].first,f,cs);h.run();if(i%1000==0){f.flush();cs.flush();}}
}

~~~~~~


<a id="item-c46b7fcab5a9"></a>

### astra_max_plane/q15_quartic_replay.cpp

~~~~~~cpp
// k=22 adaptation of as-built S7 Walsh enumerator from the parallel cube6 branch; new symmetry reduction exhausts the six-unit defect budget.
// Independent, integer-only reconstruction of ALL possible upper (types 5, 41,
// 32 and 221) parts of a sharp 22-cover in dimension six. Unlike switch.py it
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
using namespace std;
using u32=uint32_t;using ll=long long;
using Bv=array<int,7>;using W=array<int,64>;using G=array<int,7>;using R=vector<int>;
const int I7=127;int pop(int m){return __builtin_popcount((unsigned)m);}
vector<Bv> cols;map<Bv,int> colid;vector<int> split,walsh,edge,tr;int sr[128],wid[128],er[128];
vector<W> fw;vector<G> permutations7;vector<array<int,128>> pm;vector<vector<int>> pc;
array<u32,64> cuttable{};array<u32,128> induced{};array<int,21> emaskid{}; array<int,7> c5;int c32[7][7],c41[7][7];vector<int> c221[7];vector<int> sorted32;
int targetK=15;int inputS=0,inputD=0;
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
 for(int j=0;j<21;j++)emaskid[j]=edge[j];for(int m=0;m<128;m++)for(int j=0;j<21;j++){if(m<64&&(pop(m&edge[j])&1))cuttable[m]|=1u<<j;if((edge[j]&m)==edge[j])induced[m]|=1u<<j;}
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
// Each canonical label order sorts bidegrees (incidences in pairs, triples).
// Within a tie-block every relabeling is tested; sorted masks are then compared.
R canonical(const R& p){
 array<int,7> degree{};for(int x:p)for(int i=0;i<7;++i)if(split[x]&(1<<i))
 degree[i]+=pop(split[x])==1?512:pop(split[x])==2?32:1;
 G sortorder={0,1,2,3,4,5,6};stable_sort(sortorder.begin(),sortorder.end(),[&](int i,int j){return degree[i]<degree[j];});
 vector<pair<int,int>> groups;for(int i=0,j;i<7;i=j){j=i+1;while(j<7&&degree[sortorder[i]]==degree[sortorder[j]])++j;groups.push_back({i,j});}
 R best;auto rec=[&](auto&&self,int block)->void{
  if(block<(int)groups.size()){
   auto [i,j]=groups[block];sort(sortorder.begin()+i,sortorder.begin()+j);
   do self(self,block+1);while(next_permutation(sortorder.begin()+i,sortorder.begin()+j));return;
  }
  G g{};for(int i=0;i<7;++i)g[sortorder[i]]=i;
  R im;for(int r:p){int y=0;for(int z=split[r];z;z&=z-1)y|=1<<g[__builtin_ctz(z)];im.push_back(sr[y]);}sort(im.begin(),im.end());
  if(best.empty()||im<best)best=im;
 };
 rec(rec,0);return best;
}

// Compact cycle space of K7 represented by the 15 edges avoiding label 6.
// Even-degree condition uniquely recovers all six missing edge bits.
int eshort[21],triShort[128],allshort=(1<<15)-1;
array<int,1<<15> minEdge;
map<int,vector<unsigned char>> reachable;
void initPatterns(){int w=0;for(int i=0;i<21;i++)if(!(edge[i]&64))eshort[i]=1<<w++;
 for(int h:tr)for(int i=0;i<21;i++)if((h&edge[i])==edge[i])triShort[h]|=eshort[i];
 minEdge.fill(99);
 for(u32 x=0;x<(1u<<21);++x){int par=0,code=0;for(u32 z=x;z;z&=z-1){int i=__builtin_ctz(z);par^=edge[i];code^=eshort[i];}for(int i=0;i<21;i++)if(pop(par&edge[i])%2)code^=eshort[i];minEdge[code]=min(minEdge[code],pop(x));}
}
const vector<unsigned char>& filter(int Le,int Lo,int available){
 int key=((Le+1)*20+Lo+1)*128+available;auto it=reachable.find(key);if(it!=reachable.end())return it->second;
 vector<unsigned char> v(1<<15);for(int x=0;x<(1<<15);x++)v[x]=(Le>=0&&minEdge[x]<=Le&&(minEdge[x]%2==0))||(Lo>=0&&minEdge[x^allshort]<=Lo&&(minEdge[x^allshort]%2==1));
 // B_cur can be altered only by triangles entirely among remaining vertex labels;
 // saturate admissible parity vectors under that binary subspace.
 int bs[15]={};for(int t:tr)if((available&t)==t){int h=triShort[t],g=h;while(g){int u=__builtin_ctz(g);if(!bs[u]){bs[u]=g;for(int y=0;y<(1<<15);y++){unsigned char z=v[y]|v[y^h];v[y]=v[y^h]=z;}break;}g^=bs[u];}}
 return reachable.emplace(key,move(v)).first->second;
}
vector<pair<R,int>> defects(){
 vector<pair<R,int>> ret;
 // Enumerate pair configurations up to label permutation; for each generate exact degree sequences
 // of the triple multiset from the necessary top Walsh residues BEFORE listing triples.
 initPatterns();for(int d=inputD;d<=inputD;++d){
  set<R> paircur={{}};if(inputS)paircur={{sr[1]}};for(int z=0;z<d;++z){set<R> next;for(auto&p:paircur)for(int e:edge){R t=p;t.push_back(sr[e]);next.insert(canonical(t));}paircur.swap(next);}
  set<R> all;ll labeled=0;
  int q=15-10*inputS-2*d,cap=(7*targetK+15-5*inputS-5*d)/30;
  for(const R&ep:paircur){
   Bv degP{};for(int r:ep)for(int i=0;i<7;++i)if(split[r]&(1<<i))degP[i]+=(pop(split[r])==1?-1:1);
   vector<int> sg;for(int g=0;g<5040;++g){R im;for(int r:ep)im.push_back(sr[pm[g][split[r]]]);sort(im.begin(),im.end());if(im==ep)sg.push_back(g);}
   set<Bv> allowed,deg_seen;
   Bv a{},tv{};
   auto fromA=[&](auto&&self,int h,int l)->void{
    if(h<7){for(int v=0;v<=l;++v){a[h]=v;self(self,h+1,l-v);}return;}
    for(int common=0;common<5;++common){
     auto degs=[&](auto&&rec,int ix,int sum)->void{
      if(ix==7){if(sum==3*q)allowed.insert(tv);return;}
      for(int t=((common-a[ix]+degP[ix])%5+5)%5;t<=q&&sum+t<=3*q;t+=5){tv[ix]=t;rec(rec,ix+1,sum+t);}
     };degs(degs,0,0);
    }
   };fromA(fromA,0,cap);
   for(auto&t:allowed){if(deg_seen.count(t))continue;
    vector<int> sgt;for(auto g:sg){Bv im{};for(int i=0;i<7;++i)im[permutations7[g][i]]=t[i];deg_seen.insert(im);if(im==t)sgt.push_back(g);}
    // Six-Walsh nonnegativity before generating any triple multigraph.
    Bv degs{};for(int i=0;i<7;i++)degs[i]=t[i]-degP[i];int kap=7*targetK+15-5*inputS-5*d;
    int Le=-1,Lo=-1;
    for(int rr=0;rr<5;rr++){Bv ax{};int A=0;for(int i=0;i<7;i++)A+=(ax[i]=((rr-degs[i])%5+5)%5);
     for(int B=0;30*A+35*B<=kap;B++){int rest=kap-30*A-35*B;if(rest%10)continue;
      int deficit=0;bool ok=true;for(int i=0;i<7;i++){int Fi=-targetK-inputS+d-q+2*degs[i];int val=-4*A-5*B-2*ax[i]-Fi;if(val%10){ok=false;break;}deficit+=max(0,-val/10);}if(!ok||deficit>B)continue;
      int l=B+rest/10;if(l%2)Lo=max(Lo,l);else Le=max(Le,l);
     }}if(max(Le,Lo)<0)continue;
    int pcod=0,pd=0;for(int j:ep){int m=split[j];if(pop(m)!=2)continue;pcod^=eshort[er[m]];pd^=m;}
    for(int j=0;j<21;j++)if(pop(pd&edge[j])%2)pcod^=eshort[j];
    if((1+d)%2)pcod^=allshort;
    R cur=ep;set<R> done;
    int parity=0;auto make=[&](auto&&rec,Bv demand)->void{int mask=0;for(int i=0;i<7;i++)if(demand[i])mask|=1<<i;if(!filter(Le,Lo,mask)[parity^pcod])return;
     int left=accumulate(demand.begin(),demand.end(),0)/3;int mx=*max_element(demand.begin(),demand.end());if(mx>left)return;
     if(!left){++labeled;R best,im;for(int g:sgt){im.clear();for(int r:cur)im.push_back(sr[pm[g][split[r]]]);sort(im.begin(),im.end());if(best.empty()||im<best)best=im;}
       done.insert(best);return;}
     int v=-1;for(int i=0;i<7;++i)if(demand[i]>0&&(v<0||demand[i]<demand[v]))v=i;
     vector<int> op;for(int h:tr)if(h&(1<<v)){bool ok=true;for(int i=0;i<7;++i)if((h&(1<<i))&&!demand[i])ok=false;if(ok)op.push_back(h);}
     auto stars=[&](auto&&choose,int st,Bv l)->void{if(!l[v]){rec(rec,l);return;}for(int j=st;j<(int)op.size();++j){auto a=l;bool ok=true;for(int i=0;i<7;++i)if(op[j]&(1<<i))if(--a[i]<0)ok=false;if(!ok)continue;cur.push_back(sr[op[j]]);parity^=triShort[op[j]];choose(choose,j,a);parity^=triShort[op[j]];cur.pop_back();}};
     stars(stars,0,demand);
    };
    make(make,t);
    // Distinct degree streams have already been quotiented by sg. Sort all image representatives in one common scheme for subsequent stability computation.
    for(auto&profile:done)ret.push_back({profile,0});
   }
  }
  cout<<"d="<<d<<" pair_orbits="<<paircur.size()<<" orbit_reps_after_mod5="<<ret.size()<<" raw_degree_constrained_profiles="<<labeled<<endl;
  for(auto&v:all)ret.push_back({v,0});
 }
 return ret;
}
struct Cases{
 int id;R p;W wtar{};vector<int> Gid;Bv nd,ones,ones221,n5;vector<int> sel32;
 set<vector<int>> finalset;set<vector<int>> preseen;array<int,35> ds;array<int,21> dp;
 ll raw=0,seenSwitch=0,passed=0;ofstream& flow;ofstream& colout;
 Cases(int i,const R& prof,ofstream&f,ofstream&fcol):id(i),p(prof),flow(f),colout(fcol){
  for(int h=0;h<64;h++){int t=walsh[h];wtar[h]=h? -targetK:63*targetK;for(int i:p)wtar[h]+=(pop(t&split[i])%2?-1:1);}
  Bv degree{};for(int row:p)for(int i=0;i<7;i++)if(split[row]>>i&1)degree[i]+=pop(split[row])==1?512:pop(split[row])==2?32:1;
  static map<Bv,vector<int>> sym;auto it=sym.find(degree);if(it==sym.end()){vector<int> c;for(int g=0;g<(int)pm.size();g++){bool ok=true;for(int i=0;i<7;i++)if(degree[i]!=degree[permutations7[g][i]]){ok=false;break;}if(ok)c.push_back(g);}it=sym.emplace(degree,move(c)).first;}
  for(int g:it->second){R v;for(int i:p)v.push_back(sr[pm[g][split[i]]]);sort(v.begin(),v.end());if(v==p)Gid.push_back(g);}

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
 int base221;vector<int> prefixGroup[7];set<vector<int>> orbit221[7];bool use221=false;
 bool keep221(int i,const vector<int>&cs){if(!use221||prefixGroup[i].size()<=1)return true;
  vector<int> best,im;for(int g:prefixGroup[i]){im.clear();for(int j=base221;j<(int)cs.size();j++)im.push_back(pc[g][cs[j]]);sort(im.begin(),im.end());if(best.empty()||im<best)best=im;}return orbit221[i].insert(best).second;}
 void start221(vector<int>&cs){int tot=accumulate(ones221.begin(),ones221.end(),0);use221=Gid.size()>1&&tot>1;base221=cs.size();
  if(use221){for(int i=0;i<7;i++){prefixGroup[i].clear();orbit221[i].clear();}vector<int> s0=cs;sort(s0.begin(),s0.end());int groups=0;for(int g:Gid){bool good=true;for(int i=0;i<7;i++)if(ones221[i]!=ones221[permutations7[g][i]])good=false;if(!good)continue;vector<int> im;for(int j:cs)im.push_back(pc[g][j]);sort(im.begin(),im.end());if(im!=s0)continue;groups++;
   for(int h=0;h<7;h++){bool ok=true;for(int i=0;i<=h;i++)if(ones221[i]&&permutations7[g][i]>h)ok=false;if(ok)prefixGroup[h].push_back(g);} }if(groups<=1)use221=false;}
  assign221(0,ones221[0],0,cs); }
 void assign221(int i,int left,int start,vector<int>& cs){
  if(i==7){finish(cs);return;}
  if(!left){if(!keep221(i,cs))return;if(i==6)finish(cs);else assign221(i+1,ones221[i+1],0,cs);return;}
  for(int j=start;j<15;j++){cs.push_back(c221[i][j]);assign221(i,left-1,j,cs);cs.pop_back();}
 }
 void row41(int v,int to,int rem,u32 beta,const array<int,7>&order,vector<int>& cs){
  if(v==7){if(!beta)start221(cs);return;}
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
  int d=0;for(int j:p)d+=(pop(split[j])==2);int cap=7*targetK+15-5*inputS-5*d;
  // Congruence differences independent of #32; early purely generic restriction.
  int req=-1;int nv=0;for(int i=0;i<7;i++){int v=n5[i];for(int j:p)if((split[j]>>i)&1)v+=(pop(split[j])==2?-1:1);v=(v%5+5)%5;if(i&&v!=req)return;req=v;}
  for(int c=0;30*nm+35*c<=cap;c++){
   if((cap-30*nm-35*c)%10!=0)continue;try32(c,0,cs);
  }
 }
 void run(){
  // Since 30A<=120, every allowed count a_i is strictly below 5; all are therefore fixed by one residue.
  int cap=7*targetK+15-5*inputS-5*inputD;Bv v{};for(int x:p)for(int i=0;i<7;i++)if(split[x]>>i&1)v[i]+=pop(split[x])==2?-1:1;
  for(int r=0;r<5;r++){int A=0;for(int i=0;i<7;i++){n5[i]=((r-v[i])%5+5)%5;A+=n5[i];}if(30*A>cap)continue;vector<int> cs;for(int i=0;i<7;i++)cs.insert(cs.end(),n5[i],c5[i]);for(int b=0;30*A+35*b<=cap;b++)if((cap-30*A-35*b)%10==0)try32(b,0,cs);}
  int ix=0;for(auto cs:finalset){const W a=fwcols(cs);
   flow<<id<<' '<<ix;for(int h:tr)flow<<' '<<(a[wid[h^127]]-wtar[wid[h^127]])/8;for(int h:edge)flow<<' '<<(a[wid[h]]-wtar[wid[h]])/8;flow<<'\n';
   colout<<id<<' '<<ix;for(int j:cs)colout<<' '<<j;colout<<'\n';ix++;
  }cout<<id<<" switch="<<seenSwitch<<" raw="<<raw<<" feasible-quota="<<passed<<" high-orbits="<<ix<<endl;
 }
};
int main(int ac,char**av){if(ac!=7)return 2;string pre=av[1];inputS=atoi(av[2]);inputD=atoi(av[3]);int lo=atoi(av[5]),hi=atoi(av[6]);init();ifstream pat(av[4]);ofstream f(pre+"-lower.txt"),cs(pre+"-high.txt");string line;int count=0;while(getline(pat,line)){istringstream si(line);int i,v;si>>i;if(i<lo)continue;if(i>=hi)break;R p;while(si>>v)p.push_back(sr[v]);Cases h(i,p,f,cs);h.run();count++;if(count%1000==0){f.flush();cs.flush();}}cerr<<"checked="<<count<<endl;}

~~~~~~
