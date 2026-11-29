# 单位列整数格与大重数：可复现源码

每个原文件有独立锚点与路径；可用仓库内的 <code>restore.py</code> 生成原生可执行目录。


<a id="item-77df2907a7a8"></a>

### astra_max_plane/cover_residue_semigroup.py

~~~~~~py
#!/usr/bin/env python3
"""Exact eventual gap in harmonic-multiplicity hypercube covering, given n and k (no claims on preperiod).
Apéry shortest paths give all exceptional residue counts without scanning denominator d. No third-party packages.
Example: python cover_residue_semigroup.py 22 171953 ; --table 28 emits dimensions and bad-residue counts."""
from math import comb,gcd,lcm
from fractions import Fraction as F
from heapq import heappush,heappop
from functools import lru_cache
def parameters(n):
 L=lcm(*range(1,n+1));H=sum((F(1,s)for s in range(1,n+1)),F());q=[n*comb(n-1,s)for s in range(n)]
 return L,H,q
def apery(coins):
 a=min(coins);d=[None]*a;d[0]=0;pq=[(0,0)]
 while pq:
  x,r=heappop(pq)
  if x!=d[r]:continue
  for c in coins:
   y=x+c;s=(r+c)%a
   if d[s] is None or y<d[s]:d[s]=y;heappush(pq,(y,s))
 assert all(x is not None and x%a==r for r,x in enumerate(d))
 return d
def classify(n,want_apery=True):
 L,H,q=parameters(n);g=L//H.denominator;cs=sorted({L//b for b in q});a=cs[0];D=apery(cs)
 h=gcd(g,a);step=a//h;inv=pow(g//h,-1,step) if step>1 else 0;nb=top=0
 for r,x in enumerate(D):
  if r%h:continue
  j=r//h*inv%step if step>1 else 0
  if j==0:j=step
  maxj=(x-1)//g
  if j<=maxj:
   ct=(maxj-j)//step+1;nb+=ct;top=max(top,j+step*(ct-1))
 assert top<H.denominator
 ans=dict(n=n,harmonic=str(H),L=L,g=g,least_coin=a,eventual_gap_classes=nb,largest_gap_slack_index=top,common_denominator=H.denominator)
 return (ans,D,cs) if want_apery else ans
def gap(n,k):
 a,D,cs=classify(n);H=F(a['harmonic']);m=-(-H.numerator*k//H.denominator);u=(a['L']*(m-k*H));assert u.denominator==1;u=int(u)
 return m+(u<D[u%min(cs)])
def finite_dims(N):
 L=T=1;exceptions=[];valid=[];outside=[]
 for n in range(1,N+1):
  if n>1:
   L1=lcm(L,n);T=T*(L1//L)+L1//n;L=L1
  g=gcd(T,L);d=L//g;q=n*comb(n-1,(n-1)//2)
  if d<=q:
   cs=[L//(n*comb(n-1,s))for s in range(n)];v=[True]+[False]*g
   for x in range(1,g+1):v[x]=any(x>=c and v[x-c]for c in cs)
   exceptions.append((n,g,min(cs),v[g]));(valid if v[g]else outside).append(n)
 return exceptions,valid,outside
if __name__=='__main__':
 import sys,json
 if sys.argv[1]=='--table':
  for n in range(1,int(sys.argv[2])+1):print(json.dumps(classify(n,False)),flush=True)
 elif sys.argv[1]=='--finite':print(finite_dims(int(sys.argv[2])))
 else:print(gap(int(sys.argv[1]),int(sys.argv[2])))

~~~~~~


<a id="item-aacea7c7a721"></a>

### astra_max_plane/unit_lattice.py

~~~~~~py
"""Exact full weight-one column lattice: coordinate presentation from multivariate binomial differences.
Characteristic-p nullity checks have Boolean 2^n, not binom(2n-1,n), columns."""
from math import comb,lcm
from itertools import combinations
from functools import lru_cache
from time import monotonic
def rows(n,p):
 def invL(U,s):
  mask=(1<<n)-1^U;rem=[1<<i for i in range(n)if mask>>i&1]
  return [U+sum(z)for z in combinations(rem,s-U.bit_count())]
 yield {1<<i:1 for i in range(n)}
 for t in range(n-1,0,-1):
  for T in combinations([1<<i for i in range(n)],t):
   U=sum(T)
   for s in range(t+1,n+1):
    v={i:1 for i in invL(U,s)}
    b=(-comb(s-1,t-1))%p
    if b:v[U]=b
    yield v
def dim(n,p):
 base={};D=(1<<n)-1
 if p==2:
  for d in rows(n,2):
   x=sum(1<<i for i in d)
   while x:
    lead=x.bit_length()-1
    if lead in base:x^=base[lead]
    else:base[lead]=x;break
 else:
  for v in rows(n,p):
   while v:
    t=max(v)
    if t not in base:base[t]={i:a*pow(v[t],-1,p)%p for i,a in v.items()};break
    f=v[t]
    for i,c in base[t].items():
     a=(v.get(i,0)-f*c)%p
     if a:v[i]=a
     else:v.pop(i,None)
 return D-len(base)
if __name__=='__main__':
 import sys
 for n in range(2,(int(sys.argv[1])if len(sys.argv)>1 else 10)+1):
  st=monotonic();print(n,[(p,dim(n,p))for p in [2,3,5,7,11]if p<=n],round(monotonic()-st,2),flush=True)

~~~~~~


<a id="item-2ce0bab3449e"></a>

### astra_max_plane/verify_eventual_residues.py

~~~~~~py
from cover_residue_semigroup import *
from itertools import combinations
L1=1
exc,yes,no=finite_dims(598)
assert yes==[1,2,3,4,6,7,8] and no==[22];print('1..598, all possibly harmonic denominations becoming central-sized:',exc,flush=True)
for n in range(2,251):
 L1=lcm(L1,n);q=[n*comb(n-1,j-1)for j in range(1,n+1)]
 lo=(n+2)//3; hi=2*n//3;assert lcm(*q[lo-1:hi])==L1
for t in range(1,9):
 n=3*(1<<t)-1;L=lcm(*range(1,n+1));q=[n*comb(n-1,s-1)for s in range(1,n+1)]
 assert [s+1 for s,d in enumerate(q)if L//d%2]==[1<<t,2<<t]
print('250 middle-third LCM identities and 8 two-adic sharp sequences checked',flush=True)
for n in range(1,19):
 out,D,cs=classify(n);L,H,q=parameters(n);g=L//H.denominator
 if n<=14:
  # Independent forward coin table considers each integer up to L; compare every actual k period via permutation by numerator.
  ok=[1]+[0]*(L-1)
  for x in range(1,L):ok[x]=any(x>=c and ok[x-c]for c in cs)
  blocked=[]
  for j in range(H.denominator):
   if not ok[j*g]:blocked.append(j)
  assert len(blocked)==out['eventual_gap_classes'] and max(blocked,default=0)==out['largest_gap_slack_index']
 print(n,'d',H.denominator,'least',min(cs),'eventual excess classes',out['eventual_gap_classes'],'max j',out['largest_gap_slack_index'],flush=True)
from math import isqrt
for n in range(40,801):
 p=next(p for p in range(n//3+1,n+1) if p>=2 and all(p%u for u in range(2,isqrt(p)+1)))
 if not(2*p<=n<3*p and p*p>n and p>3):continue
 q=[n*comb(n-1,j-1)for j in range(1,n+1)];r=n-2*p
 assert [s for s,d in enumerate(q,1)if not d%p]==list(range(r+1,p+1))+list(range(p+r+1,2*p+1))
 assert max(d for d in q if not d%p)==q[p-1]
print('Every closest-prime predicate and all prime-exposed individual layers exact for all qualifying 40..800.',flush=True)

large=[]
for n in range(2,60):
 D=n;cost=F(-1,n)
 for s in range(2,(n+1)//2+1):
  q=n*comb(n-1,s-1);new=lcm(D,q);cost+=F(new//D-1,q);D=new
 if cost>=F(1,60):large.append((n,cost))
assert large==[(5,F(1,60)),(7,F(3,140))]
print('Worst raw LP error: only dimensions 5 and 7 can reach 1+1/60 by the finite exact mixed-radix bound; 7 always has zero ceiling-gap.')

~~~~~~


<a id="item-0ae11a1e0039"></a>

### astra_max_plane/verify_seven_eventual.py

~~~~~~py
#!/usr/bin/env python3
"""Independent seven-cube proof verifier: JSON in, integer dot products at all 127 distinct raw points out.
No numerical solver, transform, semigroup theorem, or other witness files are needed for the upper bounds.
"""
from pathlib import Path
from collections import Counter
import json
def check(fn):
 D=json.loads(Path(fn).read_text());N=D['normals'];assert D['dimension']==7 and len(N)==len({tuple(a)for a in N}) and all(len(a)==7 and all(type(b)is int for b in a)and max(a)<=1 and sum(a)>=1 for a in N)
 hits=[[s for s in range(1,128)if sum(a[i]for i in range(7)if s>>i&1)==1]for a in N]
 def raw(P):
  Y=[0]*128;m=0;seen=set()
  for i,x in P:
   assert type(i)is int and 0<=i<len(N)and i not in seen and type(x)is int and x>0;seen.add(i);m+=x
   for s in hits[i]:Y[s]+=x
  return m,Y
 m,y=raw(D['period']);assert m==363 and y==[0]+[140]*127
 cert={};lev={};res=set();leaves=0
 for v in D['cases']:
  j,k=v['j'],v['k'];assert type(k)is int and k>=0 and len(cert)==j and 0<=j<140 and k%140 not in res;res.add(k%140)
  if 'weights'in v:
   m,y=raw(v['weights']);leaves+=1
  else:
   a,b=v['add'];assert a in cert and b in cert and a+b==j and k==lev[a]+lev[b];m=cert[a][0]+cert[b][0];y=[u+w for u,w in zip(cert[a][1],cert[b][1])]
  assert y[0]==0 and min(y[1:])>=k and 140*m-363*k==j and (363*k+139)//140==m
  cert[j]=(m,y);lev[j]=k
 assert res==set(range(140));T=max(lev.values())-139;assert T==D['threshold']
 print('period=140,363; %d native positive leaves, %d no-carry sums: all 140 residue classes checked on 127 original nonzero points; for every k >= %d, f(7,k)=ceil(363k/140).'%(leaves,140-leaves,T))
 print('max representative:',max((k,j)for j,k in lev.items()),'number of definite harmonic equalities for 0<k<threshold:',sum(k>=lev[(-363*k)%140]for k in range(1,T)))
 return T
if __name__=='__main__':
 import sys
 check(sys.argv[1]if len(sys.argv)>1 else Path(__file__).parent/'certificate_examples/seven_eventual_raw_certificate.json')

~~~~~~


<a id="item-565ae603e467"></a>

### astra_max_plane/verify_sparse_deficit_semigroup.cpp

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
 unordered_set<U> cur{0},next;long long total=0,eq=0,ant=0,nontriv=0; array<int,7>best{},MAXA{};U levels[7]={},upper[64]={}; for(int x=1;x<L;x++){levels[__builtin_popcount(unsigned(x))]|=U(1)<<x;for(int y=1;y<L;y++)if(x!=y&&(x&y)==x)upper[x]|=U(1)<<y;}array<long long,7>seen{},equal{};
 
 int DD[7]={}, K[7]={}; vector<vector<int>> coins(n+1),out(n+1);vector<vector<bool>> can(n+1); vector<unordered_set<int>> bad(n+1);
 for(int j=1;j<=n;j++){int L=1;for(int a=j;a<=n;a++)L=lcm(L,a);DD[j]=L/j;K[j]=L;for(int a=j;a<=n;a++)coins[j].push_back(L/(a*bc(n,a)));can[j].assign(DD[j]+1,false);can[j][0]=true;for(int v=1;v<=DD[j];v++)for(int c:coins[j])if(v>=c && can[j][v-c])can[j][v]=true;}
 for(int r=0;r<=n;r++){
  if(r)cout<<" n="<<n<<" affine dimension="<<r-1<<" #traces="<<cur.size()<<'\n'<<flush;
  for(U F:cur){
    if(r){int s=n,mass=0;for(U a=F;a;a&=a-1){int x=__builtin_ctzll(a);s=min(s,__builtin_popcount(unsigned(x)));mass+=w[x];}if(s*mass>Q){cerr<<"counter n="<<n<<" mask="<<F<<" min="<<s<<" mass="<<mass<<"/"<<Q<<endl;exit(1);}for(int j=1;j<=s;j++){int v=DD[j]-(K[j]*mass)/Q;assert(K[j]*mass%Q==0); if(!can[j][v])bad[j].insert(v);}total++;seen[s]++;bool ac=true;for(U a=F;a;a&=a-1)if(upper[__builtin_ctzll(a)]&F){ac=false;break;}
   if(s*mass==Q && r<n){int tiny=0;for(U a=F;a;a&=a-1){int x=__builtin_ctzll(a);if(__builtin_popcount(unsigned(x))==s){tiny=x;break;}}assert((upper[tiny]|(U(1)<<tiny))==F);}
   if(ac){ant++;if(s<n&&levels[s]!=F){nontriv++;assert(mass*(s+1)<=Q || (long long)mass*s*n<=(long long)Q*(n-s));best[s]=max(best[s],mass);if(r==n)MAXA[s]=max(MAXA[s],mass);}}
   if(s*mass==Q){eq++;equal[s]++;}}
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
 for(int j=1;j<=n;j++){cout<<"n,d "<<n<<","<<j<<" deficit coins missing: ";for(int v:bad[j])cout<<v<<"/"<<DD[j]<<" ";cout<<endl;} for(int i=1;i<n;i++)assert(best[i]==max(Q/(i+1),Q*(n-i)/(n*i)));cout<<"antichain traces "<<ant<<" proper-layer candidates "<<nontriv<<" native maxima at rank n";for(int i=1;i<n;i++)cout<<" "<<i<<":"<<MAXA[i]<<"/"<<Q;cout<<endl;
 cout<<"PASS n="<<n<<" all attainable nonempty nonorigin real hyperplane traces="<<total<<" attained equality="<<eq<<" per min:";
 for(int i=1;i<=n;i++)cout<<" "<<i<<":"<<seen[i]<<"/"<<equal[i];cout<<endl;
}
int main(int argc,char**argv){for(int i=1;i<prime;i++)for(int j=1;j<prime;j++)if(i*j%prime==1){inv_[i]=j;break;}int nmax=argc>1?atoi(argv[1]):6;assert(nmax<=6);for(int n=1;n<=nmax;n++)run(n);}

~~~~~~


<a id="item-0d060ddb2040"></a>

### astra_max_plane/verify_upper_ideal_cover.py

~~~~~~py
#!/usr/bin/env python3
"""Exact native primal/dual/smith checks for U_{n,d}; uses Fraction and sympy, never a floating LP."""
from fractions import Fraction as F
from itertools import combinations
from math import comb,gcd,lcm,prod
from sympy import Matrix,ZZ
from sympy.matrices.normalforms import smith_normal_form
import argparse

def verify(N):
 for n in range(1,N+1):
  for d in range(1,n+1):
   U=[s for s in range(1<<n) if s.bit_count()>=d]
   B=lambda s,t:(s&t).bit_count()==d
   y={s:F(d,s.bit_count()*comb(n,s.bit_count())) for s in U}
   assert all(sum(y[t] for t in U if B(s,t))==1 for s in U)
   assert all(not B(s,t) for s in range(1<<n) if s not in y for t in U)
   assert sum(y.values())==d*sum(F(1,s) for s in range(d,n+1))
   if n<=5:
    BM=Matrix([[int(B(s,t)) for t in U] for s in U]); inv=BM.inv(); assert all(inv[i,j]==(-1)**((s&t).bit_count()+d)*F(d,n*comb(n-1,(s|t).bit_count()-d)) for i,s in enumerate(U) for j,t in enumerate(U)); assert abs(BM.det(method='domain-ge'))==prod(comb(s.bit_count(),d) for s in U)
   if n<4 or d!=n-2: continue
   full=(1<<n)-1
   def col(c,b):
    hits=[s for s in range(1<<n) if sum(c[i] for i in range(n) if (full^s)>>i&1)==b]
    assert hits and set(hits)<=set(U)
    return tuple(int(s in hits) for s in U)
   def w(c):return sum(y[s]*v for s,v in zip(U,c))
   Q=n*(n-1)
   mcols=[tuple(int(B(s,t)) for s in U) for t in U]
   aux=[col([1 if i!=z else -1 for i in range(n)],0) for z in range(n)]
   assert all(w(c)==1 for c in mcols+aux)
   for I in range(1<<n):
    i=I.bit_count(); c=col([2 if I>>j&1 else 1 for j in range(n)],2)
    assert Q*(1-w(c))==i*(n+1-i)
   if n<=10:
    A=Matrix(mcols+aux).T; smith=smith_normal_form(A,domain=ZZ)
    ds=[abs(int(smith[i,i])) for i in range(len(U))]
    assert prod(ds)==Q//gcd(n,2)
    assert [u for u in ds if u>1]==[Q//gcd(n,2)]
   gens={2,n-2,(n-2)*(n-1)}|{i*(n+1-i) for i in range(n+1)}
   reach={0}
   for j in range(1,3*Q+1):
    if any(j-i in reach for i in gens if i>0):reach.add(j)
   for k in range(1,3*Q+1):
    r=((3*n-2)*k)%Q
    bad=(n%2==1 and 0<r<n-2 and r%2==1)
    assert (r not in reach)==bad and r+Q in reach
  print("all native primal/dual, basis determinants up to n=5, codim2 SNF and residue semigroup checks PASS n=",n,flush=True)

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--n',type=int,default=8);a=p.parse_args();verify(a.n)

~~~~~~


<a id="item-5092e0cb53dd"></a>

### astra_max_plane/verify_upper_ideal_lattice.py

~~~~~~py
#!/usr/bin/env python3
"""Independent raw incidence modular coranks plus full native Smith through n=5."""
from itertools import combinations
from math import comb,lcm,prod
import numpy as np
from sympy import Matrix,ZZ,primerange
from sympy.matrices.normalforms import smith_normal_form
def modrank(A,p,goal):
 A=A.astype(np.int64,copy=True)%p; rank=0
 for j in range(A.shape[1]):
  if rank==A.shape[0] or rank==goal:break
  ix=np.nonzero(A[rank:,j])[0]
  if not len(ix):continue
  k=rank+ix[0];A[[rank,k]]=A[[k,rank]];row=(A[rank]*pow(int(A[rank,j]),-1,p))%p
  rs=np.nonzero(A[rank+1:,j])[0]+rank+1
  if len(rs): A[rs]=(A[rs]-A[rs,j,None]*row)%p
  rank+=1
 return rank
def run(n):
 for d in range(1,n+1):
  L=lcm(*range(d,n+1));D=L//d;E=lcm(*(comb(t,d) for t in range(d,n+1)));assert E==D
  U=[s for s in range(1<<n) if s.bit_count()>=d]; N=len(U)
  cols=[]
  for T in U:
   vals=np.array([(S&T).bit_count() for S in U]); cols.append(vals==d)
   for i in range(n):
    if not T>>i&1:continue
    bit=np.array([S>>i&1 for S in U])
    for j in range(2,T.bit_count()-d+1):cols.append((vals-j*bit)==d)
  raw=np.unique(np.array(cols),axis=0).T
  if n<=5:
   A=Matrix(raw.astype(int).tolist());smith=smith_normal_form(A,domain=ZZ);ds=[abs(int(smith[i,i])) for i in range(N)]
   assert [j for j in ds if j!=1]==([D] if D>1 else [])
  # Explicit row-wise boolean Möbius reduction; all difficult rows for p are the coordinates whose B diagonal vanishes mod p.
  M=raw.astype('int16');ids={v:i for i,v in enumerate(U)}
  for j in range(n):
   for S in U:
    if S>>j&1 and (S^(1<<j)) in ids:M[ids[S]]-=M[ids[S^1<<j]]
  for p in list(primerange(2,n+1)):
   ix=[i for i,S in enumerate(U) if comb(S.bit_count(),d)%p==0]
   if not ix: assert D%p!=0;continue
   Mp=(M[ix,:]%p);keep=np.any(Mp!=0,axis=0);A=Mp[:,keep];expected=len(ix)-(D%p==0)
   # Do not short-circuit at the predicted rank. We check every remaining column.
   assert modrank(A,p,len(ix))==expected,(n,d,p,len(ix))
  # Exact conductor test in the range where the elementary bound predicts all lattice values.
  Q=L//n;coins={L//(s*comb(n,s)) for s in range(d,n+1)};reach={0}
  for j in range(1,3*D+2):
   if any(j-c in reach for c in coins):reach.add(j)
  assert set(range(Q,3*D+2))<=reach
 print("PASS n=",n,"all d; original one-star incidences, every prime; direct SNF through 5, mixed-radix conductor",flush=True)
if __name__=='__main__':
 import sys
 for n in range(1,int(sys.argv[1]) +1 if len(sys.argv)>1 else 9):run(n)

~~~~~~
