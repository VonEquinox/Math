# 共同容量、树与随机排列：可复现源码

每个原文件有独立锚点与路径；可用仓库内的 <code>restore.py</code> 生成原生可执行目录。


<a id="item-ffb97bcc22f0"></a>

### astra_max_plane/verify_boolean_family_second.cpp

~~~~~~cpp
#include <vector>
#include <queue>
#include <unordered_map>
#include <numeric>
#include <algorithm>
#include <cstdint>
#include <cassert>
#include <iostream>
using namespace std;using U=uint64_t;
static int bin(int n,int k){if(k<0||k>n)return 0;int b=1;for(int i=1;i<=k;i++)b=b*(n-i+1)/i;return b;}
static void rows(vector<U>&A,vector<int>&p,int i,int remain,int n){
 if(i==n){p[i]=remain;U t=0;for(int m=1;m<(1<<n);m++){int s=0;for(int j=0;j<n;j++)if(m>>j&1)s+=1-p[j+1];if(s==1)t|=U(1)<<(m-1);}A.push_back(t);return;}
 for(int x=0;x<=remain;x++){p[i]=x;rows(A,p,i+1,remain-x,n);}
}
static void test(int n){int N=n+1,E=n-1;vector<int>p(N);vector<U>A;rows(A,p,0,E,n);
 unordered_map<U,int> g;queue<U>que;U all=(U(1)<<((1<<n)-1))-1;que.push(all);g.emplace(all,0);
 int D=1;vector<int>w((1<<n)-1);for(int s=1;s<=n;s++)D=lcm(D,s*bin(n,s));for(int m=1;m<(1<<n);m++){int s=__builtin_popcount(unsigned(m));w[m-1]=D/(s*bin(n,s));}
 vector<int>h(A.size()+1,-1),h2(h);long long Ecount=0;
 while(!que.empty()){U t=que.front();que.pop();int d=g.find(t)->second,mass=0,c=0;for(U x=t;x;x&=x-1)mass+=w[__builtin_ctzll(x)];
  for(U s:A){U x=s&t;if(x==t)++c;else if(g.emplace(x,d+1).second)que.push(x);}
  for(int q=max(1,d);q<=c;++q){++Ecount;if(mass>h[q]){h2[q]=h[q];h[q]=mass;}else if(mass<h[q]&&mass>h2[q])h2[q]=mass;}
 }
 for(int q=1;q<=(int)A.size();q++){int k=0;while(bin(E+k,k)<q)k++;int M=k<=E?D*(n-k)/n:0,B=-1;
  if(k&&k<E){B=(q<=bin(E+k-1,k))?D*(n-1-k)/(n-1):D*(n-1-k)/n;}
  if(k==E&&E>=2){B=q<=2*bin(2*E-2,E-1)?D/(n*E):0;}
  if(h[q]!=M||h2[q]!=B){cerr<<"FAIL n="<<n<<" q="<<q<<" k="<<k<<" expect "<<M<<","<<B<<" got "<<h[q]<<","<<h2[q]<<'\n';abort();}
 }
 cout<<"n="<<n<<" unit rows="<<A.size()<<" distinct traces="<<g.size()<<" exact attainable (trace,q) pairs="<<Ecount<<"; first and second at all q PASS"<<endl;
}
int main(){for(int n=2;n<=6;n++)test(n);}

~~~~~~


<a id="item-f7e792c6538a"></a>

### astra_max_plane/verify_first_hit_polytope.py

~~~~~~py
"""Exact coefficientwise audit: labelled binary atom trees versus first-hit words counted by taboo DP."""
from collections import defaultdict
from fractions import Fraction as Q
from math import factorial,comb,gcd
from functools import lru_cache
from itertools import combinations_with_replacement
from random import Random
import sys
def nonempty(m):
    s=m
    while s: yield s;s=(s-1)&m
def bits(m):
    while m:
        t=m&-m;yield t;m^=t
def check(v):
    n=len(v);end=1<<n
    c=[0]*end
    for S in range(1,end):
        i=S&-S;c[S]=c[S^i]+v[i.bit_length()-1]
    pos=[1]+[0]*(end-1);Z=[0]*end;R=[1]+[0]*(end-1)
    for S in range(1,end):
        t=sum(pos[S^i]for i in bits(S))
        if c[S]>0:pos[S]=t
        if c[S]==0:
            Z[S]=t
            R[S]=sum(Z[T]*R[S^T]for T in nonempty(S))
    # L[S] is the mask->multiplicity dictionary of labelled leaves in a strict signed tree.
    L=[{}for _ in c];P=[{}for _ in c]
    tests=terms=0
    @lru_cache(None)
    def taboo(S,h):
        if not S:return 1
        if c[S]==h:return 0
        return sum(taboo(S^i,h)for i in bits(S))
    for S in range(1,end):
        h=c[S]
        if not h:continue
        f=defaultdict(int)
        for i in bits(S):
            if c[i]==h and R[S^i]:f[i]+=R[S^i]
        for T in nonempty(S):
            U=S^T
            if c[T]>0>c[U]:
                for A,x in L[T].items():
                    for B,y in L[U].items():f[A|B]+=x*y
        L[S]=f
        d=defaultdict(int)
        for A,z in f.items():d[A,1]+=z
        for T in nonempty(S):
            U=S^T
            if c[T]*h>0 and c[U]*h>0:
                for A,x in L[T].items():
                    for (B,k),y in P[U].items():d[A|B,k+1]+=x*y
        P[S]=d
        H=defaultdict(Q)
        for (A,k),x in d.items():H[A]+=Q(x,k)
        assert all((A&S)==A and c[A]==h and x>0 and all(c[i]for i in bits(A))for A,x in H.items())
        # For either sign, -v interchanges suppliers and demand labels, preserving the calculation.
        positive=lambda A: sum(max(0,c[i]*(1 if h>0 else -1))for i in bits(A))
        expect={A for A in nonempty(S) if c[A]==h and all(c[i]for i in bits(A))
                and positive(A)>=A.bit_count()*gcd(*(abs(c[i])for i in bits(A)))}
        assert set(H)==expect,(v,S,H,expect)
        assert sum(H.values())==factorial(S.bit_count()-1),(v,S,f,H)
        for i in bits(S):
            marked=sum(x for A,x in H.items()if A&i)
            assert marked==taboo(S^i,h),(v,S,i,h,marked,taboo(S^i,h))
            tests+=1
        terms+=len(H)
    return tests,terms
def main():
    q=r=z=0
    for n in range(1,6):
        for v in combinations_with_replacement(range(-2,4),n):
            x,y=check(v);q+=1;r+=x;z+=y
        print('systematic n<=%d: %d lists, %d exact marked-label coefficients, %d positive hit-skeleton terms PASS'%(n,q,r,z),flush=True)
    rng=Random(407299)
    for n,M in [(6,85),(7,50),(8,25),(9,5)]:
        for _ in range(M):
            v=tuple(rng.randint(-6,9)for i in range(n));x,y=check(v);q+=1;r+=x;z+=y
        print('plus random to n=%d: %d lists, %d exact marked-label coefficients, %d positive hit-skeleton terms PASS'%(n,q,r,z),flush=True)
if __name__=='__main__':main()

~~~~~~


<a id="item-3c76b13f573a"></a>

### astra_max_plane/verify_first_hit_trace_only.py

~~~~~~py
"""Given only F, reconstruct integer core counts by triangular and Lagrange transforms, raw first hits as a third check."""
from collections import Counter
from itertools import combinations_with_replacement, permutations
from functools import lru_cache
from math import factorial
from random import Random
def sub(m):
 t=m
 while t:yield t;t=(t-1)&m
def solve(F,n):
 phi={};margs=Counter()
 for S in sorted(F,key=int.bit_count):
  a=S.bit_count()
  @lru_cache(None)
  def k(U,r):
   if not U:return 1
   i=U&-U
   return sum(r*factorial(C.bit_count()-1)*k(U^C,r)for C in sub(U)if C&i and S^C in F)
  beta=Counter()
  for A in sub(S):
   if A in phi and phi[A]:beta[A]=phi[A]*k(S^A,A.bit_count())
  phi[S]=beta[S]=factorial(a-1)-sum(beta.values())
  closed=sum(factorial(A.bit_count())*k(S^A,-a)for A in sub(S)if A in F)
  assert a*phi[S]==closed and phi[S]>=0,(F,S,phi[S],closed)
  # native taboos use only F; coefficient of permutations with first exact hit on the given S.
  actual=Counter();bits=[1<<i for i in range(n)if S>>i&1]
  for pi in permutations(bits):
   z=0
   for i in pi:
    z|=i
    if z in F:break
   if z==S:actual[i]+=1
  for i in bits:
   assert sum(f for A,f in beta.items()if A&i)==actual[i],(S,i,F,beta,actual)
   margs[i]+=actual[i]*factorial(n-a)
 return phi,margs
def go(v,h):
 n=len(v[0]);r=len(v);sums=[tuple([0]*r)]
 for vals in zip(*v):
  sums += [tuple(a+b for a,b in zip(z,vals))for z in sums]
 F={i for i,vv in enumerate(sums)if vv==h}
 if not F:return 0,0,0
 pi,m=solve(F,n);return len(F),sum(x>0 for x in pi.values()),sum(factorial(S.bit_count())for S in F)
if __name__=='__main__':
 nr=sr=nt=nf=0; rng=Random(26011128)
 for n in range(1,9):
  for r in range(1,min(n,3)+1):
   vs=([(v,)for v in combinations_with_replacement(range(-2,4),n)]if n<=5 and r==1 else
       [tuple(tuple(rng.randint(-2,3)for i in range(n))for j in range(r))for q in range(60)])
   for v in vs:
    target=tuple(rng.choice((1,2,3,-1))for j in range(r))
    f,t,w=go(v,target);nr+=1;sr+=f;nt+=t;nf+=w
  print('n',n,'all lists',nr,'local hit tables',sr,'positive native tree cores',nt,'raw word orders',nf,'PASS',flush=True)

~~~~~~


<a id="item-26e2fc086670"></a>

### astra_max_plane/verify_first_hit_trees.py

~~~~~~py
"""Independent raw-permutation neutral-excursion decomposition. No ladder recursion or WH identities."""
from itertools import permutations,combinations_with_replacement,product
from collections import Counter,defaultdict
from functools import lru_cache
from math import factorial,gcd,prod
from random import Random
def lowbits(t):
    while t:
        i=t&-t;yield i.bit_length()-1;t-=i
def masks(t):
    m=t
    while t:yield t;t=(t-1)&m
def accounting(v,trees=False):
    n=len(v);h=sum(v);assert h!=0 and all(v)
    if h<0:v=tuple(-x for x in v);h=-h
    allmask=(1<<n)-1
    c=[0]*(allmask+1);beta={};N=Counter();core_i=defaultdict(Counter)
    for A in range(1,allmask+1):
        i=A&-A;c[A]=c[A^i]+v[i.bit_length()-1]
    for pi in permutations(range(n)):
        H=[0];a=0
        for i in pi:a+=v[i];H.append(a)
        if 0 in H[1:]:continue
        assert H[n]==h
        N[pi[0]]+=1
        # Position j just after last retained label, 1<=j<=n; dummy at n+1.
        j=1;A=1<<pi[0]
        while j<=n:
            a=H[j];s=1 if a>0 else -1;z=j;k=j+1
            while k<=n and (H[k]-a)*s>=0:
                if H[k]==a:z=k
                k+=1
            if z==n:break
            A|=1<<pi[z];j=z+1
        assert c[A]==h and (A>>pi[0]&1)
        core_i[A][pi[0]]+=1
    for A,C in core_i.items():
        assert set(C)==set(lowbits(A)) and len(set(C.values()))==1,(v,A,C)
        beta[A]=next(iter(C.values()))
    assert sum(beta.values())==factorial(n-1)
    assert all(sum(z for A,z in beta.items()if A>>i&1)==N[i]for i in range(n))
    assert sum(x*N[i]for i,x in enumerate(v))==h*factorial(n-1)
    expected={A for A in masks(allmask)if c[A]==h and sum(max(0,v[i])for i in lowbits(A))>=A.bit_count()*gcd(*(abs(v[i])for i in lowbits(A)))}
    assert set(beta)==expected,(v,h,beta,expected)
    words=0
    if trees:
        @lru_cache(None)
        def R(U):
            if not U:return 1
            if c[U]:return 0
            out=0
            for pi in permutations(lowbits(U)):
                a=0
                for j in pi:
                    a+=v[j]
                    if a<0:break
                else:out+=1
            return out
        @lru_cache(None)
        def Rpower(U,k):
            if k==0:return int(not U)
            return Rpower(U,k-1)+sum(R(L)*Rpower(U^L,k-1)for L in masks(U))
        @lru_cache(None)
        def cyc(U):
            if not U:return 1
            i=U&-U
            return sum(factorial(B.bit_count()-1)*cyc(U^B)for B in masks(U)if B&i and c[B]==0)
        for U in range(allmask+1):
            if c[U]==0:assert R(U)==cyc(U)
        for A in (B for B in masks(allmask)if c[B]==h):
            z=tuple(v[i]for i in lowbits(A))+(-h,)
            r=len(z);deg=[0]*r
            supplies={i for i,b in enumerate(z)if b>0}; non=set(range(r))-supplies
            # Prüfer: an independently generated raw labelled (not plane) spanning-tree catalogue.
            plane=0
            for code in product(range(r),repeat=r-2):
                words+=1
                if sum(i in supplies for i in code)!=len(non)-1:continue
                deg=[1]*r
                for i in code:deg[i]+=1
                rem=deg.copy();res=list(z)
                for k in code:
                    j=next(j for j in range(r)if rem[j]==1)
                    if z[j]*z[k]>=0 or res[j]*z[j]<=0:break
                    res[k]+=res[j];rem[k]-=1;rem[j]=0
                else:
                    i,j=(k for k in range(r)if rem[k])
                    if z[i]*z[j]<0 and res[i]*z[i]>0 and res[j]*z[j]>0:
                        plane+=prod(factorial(d-1)for d in deg)
            assert beta.get(A,0)==plane*Rpower(allmask^A,A.bit_count()),(v,A,beta.get(A,0),plane)
    return factorial(n),len(beta),words
if __name__=='__main__':
    N=E=B=W=0; rng=Random(620262)
    for n in range(1,7):
        for v in combinations_with_replacement((-3,-1,1,2,3),n):
            if sum(v)==0:continue
            e,b,w=accounting(v,trees=n<=4 or n==5 and rng.random()<.13)
            N+=1;E+=e;B+=b;W+=w
        print('complete through n',n,'lists',N,'label orders',E,'positive cores',B,'unrestricted Pruefer codes for cross-check',W,'PASS',flush=True)
    for n,m in ((7,25),(8,10),(9,2)):
        for j in range(m):
            while True:
                v=tuple(rng.choice((-7,-5,-3,-1,1,2,3,5,7))for i in range(n))
                if sum(v):break
            e,b,w=accounting(v);N+=1;E+=e;B+=b;W+=w
        print('random through n',n,'lists',N,'label orders',E,'positive cores',B,'unrestricted Pruefer codes',W,'PASS',flush=True)

~~~~~~


<a id="item-576309666c0b"></a>

### astra_max_plane/verify_forest_subspace.py

~~~~~~py
"""Exhaust raw labelled forests and test rational and graphic subspaces using block sums."""
from itertools import product
from functools import lru_cache
from fractions import Fraction as Q
from math import comb, factorial,prod
from collections import defaultdict,Counter
from random import Random
from verify_prufer_capacity import decode
from verify_paired_multipartition import partitions,subsetsums

def rr(M,N):
    A=[list(map(Q,x))for x in M];j=0
    for i in range(N):
        v=next((v for v in range(j,len(A))if A[v][i]),None)
        if v is None:continue
        A[j],A[v]=A[v],A[j];c=A[j][i];A[j]=[x/c for x in A[j]]
        for v in range(len(A)):
            if v!=j and A[v][i]:
                z=A[v][i];A[v]=[x-z*y for x,y in zip(A[v],A[j])]
        j+=1
    return tuple(map(tuple,A[:j]))

def graphic(pi,N):
    a=[]
    for S in pi:
        et=[i for i in range(N)if S>>i&1]
        for i in et[1:]:
            t=[0]*N;t[i]=1;t[et[0]]=-1;a.append(t)
    return rr(a,N)

def main(N):
    F=defaultdict(Counter);T=N+1
    for w in product(range(T),repeat=T-2):
        a,S=decode(w,T);p=tuple(1-x for x in a[1:]);pi=tuple(s for s in S if all((s&r)!=s or r==s for r in S))
        F[p][pi]+=1
    for p,C in F.items():
        m=N-sum(p);assert sum(C.values())==factorial(N-1)//(factorial(m-1)*prod(factorial(x)for x in p))
    gs={graphic(pi,N)for b in range(1,N+1)for pi in partitions(N,b)}
    X=set(gs);R=Random(38742+N)
    for _ in range(800):
        a=[([R.randrange(-3,4) for i in range(N-1)])for j in range(R.randrange(1,N))]
        X.add(rr([x+[-sum(x)]for x in a],N))
    pis=list({pi for C in F.values()for pi in C});chk=0
    second={}
    for V in X:
        k=len(V);sup=sum(1<<i for i in range(N)if any(v[i]for v in V))
        sums=[subsetsums(v)for v in V]
        eligible={pi for pi in pis if all(all(z[b]==0 for z in sums)for b in pi)}
        for p,C in F.items():
            E=sum(p);m=N-E;z=sum(n for pi,n in C.items()if pi in eligible);tot=sum(C.values());num=comb(E,k)if k<=E else 0;den=comb(N-1,k)
            assert z*den<=tot*num,(N,p,V,z,tot,num,den)
            if m>=2 and 1<=k<=E:
                eq=(sup.bit_count()==k+1 and all(not t or sup>>i&1 for i,t in enumerate(p)))
                assert (z*den==tot*num)==eq,(N,p,V,z,tot,eq)
                if not eq:
                    b2=(Q(comb(E-1,k),comb(N-2,k)) if k<E else (Q(num,den*k) if k>=2 else Q(0)))
                    assert Q(z,tot)<=b2,(N,p,V,z,tot,b2)
                    second[E,k]=max(second.get((E,k),Q(0)),Q(z,tot))
            chk+=1
    for (E,k),v in second.items():
        target=Q(comb(E-1,k),comb(N-2,k)) if k<E else (Q(1,comb(N-1,k)*k) if k>=2 else Q(0))
        assert v==target,(N,E,k,v,target)
    print(f'N={N}: {T**(T-2)} full labelled Prüfer trees/forests; {len(F)} (component-count,offspring) types; {len(gs)} graphic and {len(X)-len(gs)} other rational subspaces; {chk} exact inequalities and equality tests PASS',flush=True)
if __name__=='__main__':
    for n in range(2,7):main(n)

~~~~~~


<a id="item-ae5cdfc42ec9"></a>

### astra_max_plane/verify_group_records.py

~~~~~~py
"""Subset sums versus joint rank/coset identity; no symbolic ladder implementation."""
from itertools import permutations,combinations
from math import factorial
from fractions import Fraction as F
from random import Random
r=Random(14385);cnt=[0,0,0,0,0]
def cone(a,mod,deep):
 n=len(a);N=factorial(n);v=[0]
 for s in a:v+=[j+s for j in v]
 Fh=sorted(set(vv for vv in v if vv>0 and vv%mod==0));w={h:0 for h in Fh}
 for m,x in enumerate(v):
  if x in w:
   p=m.bit_count();w[x]+=factorial(p-1)*factorial(n-p)
 W={h:F(0) for h in Fh};cnt[0]+=1;cnt[1]+=N
 for p in permutations(range(n)):
  s=0;mx=0;k=0;D={0}
  for j in p:
   s+=a[j]
   if s%mod==0 and s>mx:
    k+=1;mx=s;W[s]+=F(1,k*len(D))
   D.add(s%mod)
 assert W==w,(a,mod,W,w)
 T=[i for i,z in enumerate(a) if z%mod]
 q=min((m.bit_count() for m in range(1,1<<len(T)) if sum(a[T[j]] for j in range(len(T)) if m>>j&1)%mod==0),default=n+1)
 
 rates=[1]*n
 for e in range(2,mod+1):
  if mod%e:continue
  ou=[i for i,z in enumerate(a) if z%e]
  if not ou:continue
  qe=min((m.bit_count() for m in range(1,1<<len(ou)) if sum(a[ou[j]] for j in range(len(ou)) if m>>j&1)%e==0),default=n+1)
  for i in ou:rates[i]=max(rates[i],qe)
 for hcut in ['all','odd']:
  hs=Fh if hcut=='all' else Fh[1::2]
  b={h:1+r.randrange(7) for h in hs};L=sum(F(x,k) for k,x in enumerate(sorted(b.values(),reverse=True)[:n],1))
  assert sum(b[h]*w[h] for h in hs)<=factorial(n-1)*L*(n-len(T)+F(len(T),q))
  bs=sorted(b.values(),reverse=True)
  from math import comb
  L2=F(0)
  for k,bh in enumerate(bs[:n],1):
   MI=sum(F(1,max(I)) for I in combinations(rates,k))/comb(n,k)
   L2+=F(bh,k)*MI
  assert sum(b[h]*w[h] for h in hs)<=N*L2
  cnt[2]+=1
 if not deep:return
 for m,h in enumerate(v):
  if h not in w:continue
  S=[i for i in range(n) if m>>i&1];s=len(S)
  for tail in permutations(S[1:]):
   circ=(S[0],)+tail;H=[0]
   for i in circ[:-1]:H.append(H[-1]+a[i])
   D={z%mod for z in H};scores={z:[] for z in D}
   for i in range(s):
    mx=0;k=0;last=False;x=0
    for j in range(s):
     x+=a[circ[(i+j)%s]];last=x%mod==0 and x>mx
     if last:k+=1;mx=x
    if last:scores[H[i]%mod].append(k)
   assert all(len(ls)>0 and all(k==len(ls) for k in ls) for ls in scores.values())
   cnt[3]+=1;cnt[4]+=len(D)
for n in range(1,8):
 for _ in range(24 if n<7 else 8):
  M=r.choice([1,2,3,4,5,6]);a=tuple(r.randrange(-2*M,3*M+1) for i in range(n));cone(a,M,n<=6)
for a,M in [((1,1,1,1,1,1),2),((1,2,3,3,-1,-2),3),((1,1,1,1,1,1),3),((3,-2,1,2,-1,4),1)]:cone(a,M,True)
print('PASS integer-scaled signed normals',cnt[0],'permutations',cnt[1],'weighted capacities',cnt[2],'individual cycles',cnt[3],'cycle class epochs',cnt[4])

~~~~~~


<a id="item-a272202a492d"></a>

### astra_max_plane/verify_hww_riordan_native.cpp

~~~~~~cpp
/* Native tests for the exact second plateau: tests raw Hasse rows at all nonwhite grid points, followed by all native white derivatives. No formal inverse, grouped determinant or symmetry. */
#define main old_hww_main
#include "verify_hww_boundary_native.cpp"
#undef main
int main(){for(int N:{2,3}){I t=N==2?I{0,1,3}:I{0,1,2,4};I s=t;for(auto &v:s)v*=2;for(auto [k,l]:vector<pair<int,int>>{{4,0},{5,0},{5,1},{6,1},{6,2},{7,2},{7,3}}){int D=2*N+(N+1)*(k-1)-2;check({t,s},k,l,D);}}
check({{0,1,2},{0,1,2},{0,2,4}},6,0,19);check({{0,1,2},{0,1,2},{0,2,4}},6,1,19);cout<<"PASS original-coordinate second plateau.\n";return 0;}

~~~~~~


<a id="item-ef66d4a7a4b0"></a>

### astra_max_plane/verify_joint_riordan.py

~~~~~~py
'''Specialize the entire multi-axis matrix directly using integer polynomials, reduce mod prime, and check all contiguous native Taylor-row determinants. Does not organize by a leading term or use lattice paths.'''
from itertools import product
from math import comb
p=1000000007
def coeffs(U,z,n):
 q=len(U);b=[0]*(n+1)
 for t in range(1,n+1):
  f=[1]+[0]*(t-1)
  for u in U:
   v=[(comb(t+a-1,a)*pow(u,a,p))%p for a in range(t)];f=[sum(f[h]*v[w-h] for h in range(w+1))%p for w in range(t)]
  b[t]=f[-1]*pow(t,-1,p)*pow(z,t,p)%p
 return b
def mul(a,b):return [sum(a[j]*b[i-j] for j in range(i+1))%p for i in range(len(a))]
def rank(m):
 m=[v[:] for v in m];n=len(m)
 for i in range(n):
  t=next((k for k in range(i,n) if m[k][i]),None)
  if t is None:return i
  m[i],m[t]=m[t],m[i];a=pow(m[i][i],-1,p)
  for k in range(i+1,n):
   z=m[k][i]*a%p;m[k]=[(x-z*y)%p for x,y in zip(m[k],m[i])]
 return n
c=0
for d,r in [(1,1),(1,2),(1,3),(2,1),(2,2),(2,3),(2,4),(3,1),(3,2),(3,3),(4,2),(4,3),(5,2)]:
 M=comb(d+r,r)-1;n=M+5
 B=[coeffs([3+j*(j+1)+i for j in range(r)],13+i*i*7+i*17,n) for i in range(d)];one=[1]+[0]*n;allv=[]
 def rec(i,t,v):
  if i==d:
   if t<r:allv.append(v)
   return
  for j in range(t+1):rec(i+1,t-j,v);v=mul(v,B[i])
 rec(0,r,one);assert len(allv)==M
 for off in range(1,6):assert rank([list(t) for t in zip(*(v[off:off+M] for v in allv))])==M,(d,r,off);c+=1
print('PASS',c,'complete joint Taylor minors, d<=5 and r<=4, offsets 1..5.')

~~~~~~


<a id="item-436fa3576718"></a>

### astra_max_plane/verify_ladder.py

~~~~~~py
"""Exact, independent permutation test of the two first-ladder identities; integer normals scaled by d."""
from fractions import Fraction as Q
from math import factorial
from itertools import permutations,combinations
from collections import Counter
import random

def check(vals,d):
 n=len(vals);f=factorial(n);w=Q(0)
 for k in range(1,n+1):
  w+=Q(sum(sum(s)==d for s in combinations(vals,k))*factorial(k-1)*factorial(n-k),f)
 ladder=Q(0);good=0;nonint=0;both=0;dist=Counter();weight=Counter(vals)
 # With repeated labels, permutations(vals) correctly repeats equal numerical words, preserving their label multiplicities.
 for v in permutations(vals):
  heights=[];x=0
  for a in v:x+=a;heights.append(x)
  u=next((i+1 for i,z in enumerate(heights) if z>0),0);x=0;b=0;V=None
  for a in reversed(v):
   b+=1;x+=a
   if x<=0:V=x;break
  U=heights[u-1] if u else None
  if U is not None and V is not None:assert u+b<=n;both+=1
  if U is not None:dist[U]+=1
  if V is not None:dist[V]+=1
  if U is not None and V is not None:dist[U+V]-=1
  top=0;record=0
  for z in heights:
   if z>top:
    top=z;record+=1
    if z==d:ladder+=Q(1,record);break
    if z>d:break
  good+=U==d
  nonint+=int(U is not None and U%d!=0)+int(V is not None and V%d!=0 and U!=d)
 assert w==ladder/f
 assert all(dist[x]*n==weight[x]*f for x in set(dist)|set(weight)),(vals,d,dist,weight)
 t=sum(v%d!=0 for v in vals)
 assert Q(t,n)<=Q(nonint,f)<=2*(1-Q(good,f))<=4*(1-w),(vals,d,w,t)
 return f,both

def main():
 rng=random.Random(1252808);nseq=nperm=nboth=0
 for n in range(1,8):
  for k in range(35):
   d=rng.randrange(1,6);vals=[rng.randint(-7,8) for _ in range(n)];f,b=check(vals,d);nseq+=1;nperm+=f;nboth+=b
 for n in range(2,8):
  for v in [tuple([1]*n),tuple([-1]*(n-1)+[7]),tuple([3,1]+[0]*(n-2)),tuple([-2,2]+[1]*(n-2))]:f,b=check(v,2);nseq+=1;nperm+=f;nboth+=b
 print('labelled samples',nseq,'permutations',nperm,'two simultaneous first ladders',nboth,'all exact probability identities PASS')
if __name__=='__main__':main()

~~~~~~


<a id="item-7c3dc1b10b0b"></a>

### astra_max_plane/verify_missing_singleton.py

~~~~~~py
from itertools import combinations_with_replacement,permutations
from fractions import Fraction
from math import comb,factorial
from collections import Counter
from random import Random
from verify_paired_multipartition import partitions,subsetsums
rng=Random(42671);wtests=0;ptests=0
for n in range(1,9):
    for c in combinations_with_replacement([-4,-2,-1,0,1,3,4,6],n): # common denominator 2, target numerator 2
        A={(0,0):1}
        for d in c:
            for (k,z),h in A.copy().items():A[k+1,z+d]=A.get((k+1,z+d),0)+h
        w=sum(Fraction(A.get((k,2),0),k*comb(n,k))for k in range(1,n+1))
        assert w<=Fraction(1,2);wtests+=1
    if n<=7:
        for _ in range(35):
            c=rng.choices([-7,-4,-1,0,1,3,4,6],k=n);a=b=0
            for P in permutations(c):
                u=v=None;s=0
                for t in P:
                    s+=t
                    if s>0:u=s;break
                s=0
                for t in reversed(P):
                    s+=t
                    if s<0:v=s;break
                a+=(u==2);b+=(u is not None and u>2 and v is not None and u+v==2)
            assert a==b;ptests+=1
print('raw no-singleton coefficient multisets',wtests,'exact upper bound; independent whole permutation first/last strict-ladder laws',ptests,'PASS')
j=0
for N in range(2,10):
    for m in range(2,N+1):
        for _ in range(12):
            C=rng.choices([-4,-1,0,1,3,4],k=N-1)
            C+=[2*m-sum(C)];A=subsetsums(C);Pi=partitions(N,m)
            w=sum(__import__('math').prod(factorial(s.bit_count()-1)for s in pi)for pi in Pi if all(A[s]==2 for s in pi))
            assert w*(1<<(m-1))*factorial(m-1)<=factorial(N-1);j+=1
print(j,'raw augmented multi-block systems, mixed reals with at most one unit coefficient: exponential weight bound PASS')

flow=eq=0
for n in range(2,9):
    for C in combinations_with_replacement([-4,-3,-2,-1,0,2,3,4,5],n):
        P=[i for i in C if i>0];Q=[-i for i in C if i<0]
        if not P or not Q:continue
        L=min(P);b=max(Q)
        X={(0,0):1}
        for v in C:
            for (k,z),t in X.copy().items():X[k+1,z+v]=X.get((k+1,z+v),0)+t
        o=sum(X.get((k,1),0)*factorial(k-1)*factorial(n-k) for k in range(1,n+1));fac=factorial(n)
        assert o*(1+(L-1+b-1)//b)<=fac,C;flow+=1
        if b==1:
            assert (o*L==fac)==(len(set(P))==1 and sum(C)==1),C;eq+=1
print(flow,'integer bounded-jump coefficient multisets; exact skip-free equality criterion on',eq,'PASS')

~~~~~~


<a id="item-683dd43f10d7"></a>

### astra_max_plane/verify_modular_blocks.py

~~~~~~py
"""Direct rational Boolean-subset test of the modular bound, all equality conditions and sparse construction."""
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement
from math import comb
def test():
  ncase=neq=nzero=0
  for d in range(2,6):
    # Choose all integer numerators in a fixed finite interval, repeated values included.
    for n in range(2,8):
      den=[1]+[s*comb(n,s) for s in range(1,n+1)]
      for a in combinations_with_replacement(range(1-d,d+2),n):
        if any(x%d==0 for x in a):continue
        residues=[{sum(x)%d for x in combinations(a,k)} for k in range(1,n+1)]
        g=next((i+1 for i,r in enumerate(residues) if 0 in r),n+1)
        # Any fractional sum must be integral for a hit. Check q at the most restrictive valid choice.
        w=sum((Q(sum(sum(x)==d for x in combinations(a,k)),den[k]) for k in range(1,n+1)),Q(0))
        assert w<=Q(1,g)
        if g>n:assert w==0;nzero+=1
        elif n==g:assert (w==Q(1,g))==(sum(a)==d)
        else:
          eq=(len(set(x%d for x in a))==1 and max(map(sum,combinations(a,g)))<=d and sum(a[:(n//g)*g])>=d)
          assert (w==Q(1,g))==eq,(a,d,w,g)
        ncase+=1;neq+=w==Q(1,g)
  for r in range(3,11):
    for n in range(r+1,r+4):
      p=n-r;a=[Q(1)]*(p-1)+[Q(1,r-1)]*r+[1-p-Q(1,r-1)]
      w=sum((Q(sum(sum(x)==1 for x in combinations(a,k)),k*comb(n,k)) for k in range(1,n+1)),Q(0))
      assert w==Q(p,n)+Q(r,(r-1)*comb(n,r-1))
  print('Direct finite rational normals:',ncase,'equality cases:',neq,'no zero-residue subset:',nzero,'; 24 sparse counterexamples verified.')
if __name__=='__main__':test()

~~~~~~


<a id="item-43a5fc32893c"></a>

### astra_max_plane/verify_one_large_forest.py

~~~~~~py
from fractions import Fraction as F
from itertools import combinations,combinations_with_replacement as mm,permutations,product
from math import comb,factorial,prod
def cube(a,p):
 n=p+len(a);w=F(0)
 for z in range(1<<len(a)):
  u=1+sum(v for i,v in enumerate(a) if z>>i&1);j=u+z.bit_count()
  if u<=p:w+=F(comb(p,u),j*comb(n,j))
 return n*(1-w)
def law(a,p):
 q=len(a);n=p+q;d=sum(a)-p;v=[F(0)]*(q+1)
 for l in range(1,q+1):
  for ix in combinations(range(q),l):
   aa=[a[i] for i in ix];s=sum(aa);c=[1]+[0]*d
   for x in aa:c=[sum(c[max(0,j-x):j+1]) for j in range(d+1)]
   v[l]+=F(factorial(l-1)*factorial(n-l-1),factorial(n-1))*max(s-d,0)*c[d]
 return v
def independent_ports(a,p):
 q=len(a);n=p+q;d=sum(a)-p;v=[F(0)]*(q+1)
 for l in range(1,q+1):
  w=0
  for ix in permutations(range(q),l):
   for rr in product(*(range(a[i]+1) for i in ix)):
    if sum(rr[:-1])<=d<sum(rr):w+=1
  v[l]=F(w*factorial(n-l-1),factorial(n-1))
 return v
T=S=0
for q in range(1,6):
 for a in mm(range(1,6),q):
  for p in range(1,sum(a)+1):
   v=law(a,p);assert sum(v)==1 and sum(k*m for k,m in enumerate(v))==cube(a,p),(a,p,v);T+=1
   if q<=3 and max(a)<=4:assert v==independent_ports(a,p);S+=1
print('exact independent cube/forest/normalization',T,'; explicitly ordered distinct ports',S)

~~~~~~


<a id="item-72647d7d2612"></a>

### astra_max_plane/verify_paired_multipartition.py

~~~~~~py
#!/usr/bin/env python3
"""All coefficient pairs up to simultaneous relabelling in small N, plus raw port matchings."""
from functools import lru_cache
from itertools import combinations,permutations
from math import factorial,prod,comb
from fractions import Fraction
from random import Random
from argparse import ArgumentParser

def compositions(s,n):
    for cuts0 in combinations(range(n+s-1),n-1):
        cuts=(-1,)+cuts0+(n+s-1,);yield tuple(b-a-1 for a,b in zip(cuts,cuts[1:]))

@lru_cache(None)
def partitions(n,m):
    if n==m==0:return ((),)
    if m==0 or n<m:return ()
    z=1<<(n-1)
    ans=[p+(z,) for p in partitions(n-1,m-1)]
    for p in partitions(n-1,m):
        ans.extend(p[:j]+(z|c,)+p[j+1:] for j,c in enumerate(p))
    return tuple(ans)

def subsetsums(v):
    h=[0]*(1<<len(v))
    for s in range(1,len(h)):
        b=s&-s;h[s]=h[s-b]+v[b.bit_length()-1]
    return h

def raw(p,q,m):
    n=len(p);e=sum(p);Q=subsetsums(q);P=subsetsums(p)
    return sum(prod(factorial(s.bit_count()-1) for s in pi)
        for pi in partitions(n,m) if all(P[s]==Q[s]==s.bit_count()-1 for s in pi))

def ports(p,q,m):
    n=len(p);E=sum(p);ins=[i for i,v in enumerate(p) for _ in range(v)]
    outs=[i for i,v in enumerate(q) for _ in range(v)];z=0;cy=0
    for perm in permutations(range(E)):
        head=list(range(n))
        def root(x):
            while head[x]!=x:head[x]=head[head[x]];x=head[x]
            return x
        for u,v in zip(outs,(ins[j] for j in perm)):head[root(u)]=root(v)
        names=[root(i) for i in range(n)];roots=sorted(set(names))
        d=tuple(sum(1-p[i] for i in range(n) if names[i]==s) for s in roots)
        cy+=len(roots)>m
        z+=ng(tuple(sorted(d)),m)
    return z,cy

@lru_cache(None)
def ng(d,m):
    t=subsetsums(d)
    return sum(all(t[s]==1 for s in pi) for pi in partitions(len(d),m))

def run(n):
    rng=Random(3119+n)
    for m in range(1,n+1):
        if m==1 and n>8:continue
        E=n-m;vec=list(compositions(E,n));types=[p for p in vec if sorted(p)==list(p)]
        tot=0;least=second=None;upper=set();sharp=0;seen=0
        Qs={q:subsetsums(q) for q in vec};oc=[i.bit_count()-1 for i in range(1<<n)]
        Ps=partitions(n,m);wp=[prod(factorial(oc[s]) for s in pi) for pi in Ps]
        # Boolean hit signatures indexed by the balanced partitions of the first row are sufficient.
        for p in types:
            P=Qs[p];cand=[(pi,w) for pi,w in zip(Ps,wp) if all(P[s]==oc[s] for s in pi)]
            assert sum(w for pi,w in cand)==factorial(n-1)//factorial(m-1)
            for q in vec:
                # select one representative for permutations preserving p
                if any(p[j]==p[j+1] and q[j]>q[j+1] for j in range(n-1)):continue
                Q=Qs[q];v=sum(w for pi,w in cand if all(Q[s]==oc[s] for s in pi))
                tot+=1;F=factorial(E);sharp+=v==F
                assert v>=F and ((v==F)==(m==1 or (all(a*b==0 for a,b in zip(p,q)) and min(max(p),max(q))<=1)))
                if p!=q and m>=2:
                    sup=sum(x>0 or y>0 for x,y in zip(p,q))
                    w=Fraction(v*factorial(m-1),factorial(n-1));upper.add(w)
                    assert w<=Fraction(E,n-1) and ((w==Fraction(E,n-1))==(sup==2))
                    if sup>=3: assert w<=Fraction(E-1,n-2)
                if v>F:second=v if second is None else min(second,v)
                if m>=2 and v>F:
                    rate=Fraction(1,E) if E<2 else min(Fraction(1,E),Fraction(2,E*(E-1)))
                    assert Fraction(v,F)>=1+(m-1)*rate
        if m>=2 and E>=1:
            u=sorted(upper,reverse=True);assert u[0]==Fraction(E,n-1)
            if E>=2:assert u[1]==Fraction(E-1,n-2)
            gam=Fraction(1,E) if E==1 else min(Fraction(1,E),Fraction(max(1,E-m-1),comb(E,2)))
            assert second == factorial(E)*(1+(m-1)*gam), (n,m,second,gam)
        if n<=7:
            tests={(rng.choice(vec),rng.choice(vec)) for j in range(8)}
            for p,q in tests:
                v,cy=ports(p,q,m);assert raw(p,q,m)==v and v>=factorial(E)+(m-1)*cy;seen+=1
        print('N',n,'m',m,'pairs',tot,'sharp types',sharp,'next raw F',second,'E!',factorial(E),'port checks',seen,flush=True)

if __name__=='__main__':
    a=ArgumentParser();a.add_argument('--max-n',type=int,default=7);x=a.parse_args()
    for n in range(1,x.max_n+1):run(n)

~~~~~~


<a id="item-93d14d8ee98e"></a>

### astra_max_plane/verify_prufer_capacity.py

~~~~~~py
#!/usr/bin/env python3
"""Exhaust every labelled Prüfer word up to n=6; use raw integer split counts."""
from collections import Counter, defaultdict
from itertools import product, combinations
from math import comb, factorial
from random import Random
from argparse import ArgumentParser


def decode(word, N):
    ds=[1]*N
    for i in word: ds[i]+=1
    a=tuple(2-x for x in ds); edges=[[] for _ in range(N)]
    for j in word:
        i=ds.index(1); ds[i]-=1; ds[j]-=1
        edges[i].append(j); edges[j].append(i)
    i,j=(u for u in range(N) if ds[u]==1)
    edges[i].append(j); edges[j].append(i)
    par={0:-1}; order=[0]
    for i in order:
        for j in edges[i]:
            if j!=par[i]: order.append(j); par[j]=i
    bit=[0]+[1<<i for i in range(N-1)]
    for i in reversed(order[1:]): bit[par[i]]|=bit[i]
    return a,sorted(bit[1:])


def cb(k,j): return comb(k,j) if 0<=j<=k else 0


def run(n,eq_cutoff):
    N=n+1; unit=factorial(n); # one raw split has mass raw[s]/n!
    V=range(1,1<<n); F=[factorial(i) for i in range(N+1)]
    raw={s:F[s.bit_count()-1]*F[n-s.bit_count()] for s in V}
    joint={}; rank={}
    for i,j in combinations(V,2):
        if i&j==0:
            x=i.bit_count(); z=j.bit_count()
        elif i&j==i:
            x=i.bit_count(); z=N-j.bit_count()
        elif i&j==j:
            x=j.bit_count(); z=N-i.bit_count()
        else: continue
        y=N-x-z; assert min(x,y,z)>0
        joint[i,j]=F[x-1]*F[y]*F[z-1]
    stat=defaultdict(lambda:[0,Counter(),Counter()])
    for w in product(range(N),repeat=N-2):
        a, splits=decode(w,N)
        row=stat[a]; row[0]+=1; row[1].update(splits); row[2].update(combinations(splits,2))
    truths={}
    for a,(total,ones,twos) in stat.items():
        # Regenerate each truth directly from native dot products.
        U=[s for s in V if sum(a[i+1] for i in range(n) if s>>i&1)==1]
        A=sum(1<<s for s in U); truths[A]=a
        assert set(ones)==set(U) and sum(raw[s] for s in U)==unit
        assert all(ones[s]*unit==total*n*raw[s] for s in U)
        assert all(twos[i,j]*F[N-2] == total*joint.get((i,j),0)
                   for i,j in combinations(U,2))
        assert sum(twos.values()) == total*cb(n,2)
    eq=0
    masks=list(truths)
    if n<=eq_cutoff:
        for u,A in enumerate(masks):
            for B in masks[u:]:
                C=A&B
                S=[s for s in V if C>>s&1]
                w=sum(raw[s] for s in S)
                assert n*w>=unit
                sharp=(n*w==unit); eq+=sharp
                assert sharp==all((i,j) not in joint for i,j in combinations(S,2))
    def mixed(A,Blist):
        m=len(Blist); q,r=divmod(m,n)
        h={s:sum((B>>s)&1 for B in Blist) for s in V if A>>s&1}
        numerator=sum(raw[s]*v for s,v in h.items()); q1,r1=divmod(numerator,unit)
        assert numerator*n>=m*unit
        for l in range(1,min(6,m)+1):
            t=sum(raw[s]*cb(v,l) for s,v in h.items())
            assert t*n >= unit*(n*cb(q,l)+r*cb(q,l-1))
            assert t>=unit*cb(q1,l)+r1*cb(q1,l-1)
        return h
    rng=Random(12703+n)
    for _ in range(300):
        m=rng.randint(1,4*n+1); mixed(rng.choice(masks),rng.choices(masks,k=m))
    A=sum(1<<(1<<i) for i in range(n))
    Bs=[sum(1<<s for s in V if s>>i&1) for i in range(n)]
    for m in range(1,4*n+1):
        h=mixed(A,[Bs[j%n] for j in range(m)])
        for l in range(1,m+2):
            q,r=divmod(m,n); t=sum(raw[s]*cb(v,l) for s,v in h.items())
            assert t*n==unit*(n*cb(q,l)+r*cb(q,l-1))
    assert len(stat)==len(truths)==comb(2*N-3,N-1)
    print(f'n={n}: {N**(N-2)} labelled trees; {len(stat)} degree types; '
          f'{len(joint)} compatible split pairs; sharp unit-plane pairs='+
          (str(eq) if n<=eq_cutoff else 'not exhaustively tested')+'; PASS',flush=True)

if __name__=='__main__':
    p=ArgumentParser(); p.add_argument('--max-n',type=int,default=6)
    p.add_argument('--eq-cutoff',type=int,default=6); a=p.parse_args()
    for n in range(1,a.max_n+1): run(n,a.eq_cutoff)

~~~~~~


<a id="item-eeee4308dede"></a>

### astra_max_plane/verify_q_family_second.py

~~~~~~py
"""Exact q-specific first/second probabilities on all ordinary set partitions, no forest."""
from itertools import combinations
from collections import deque
from fractions import Fraction as F
from math import comb, factorial, prod
from verify_paired_multipartition import partitions,subsetsums
import sys
def weak(n,k):
    for q in combinations(range(n+k-1),k-1):
        t=(-1,)+q+(n+k-1,);yield tuple(t[i+1]-t[i]-1 for i in range(k))
def calc(N,m):
    E=N-m;den=factorial(N-1);D=factorial(m-1)
    if E==0:return
    pi=list(partitions(N,m));weights=[D*prod(factorial(b.bit_count()-1)for b in x)for x in pi]
    A=[]
    for p in weak(E,N):
        z=subsetsums(p)
        A.append(sum(1<<j for j,x in enumerate(pi)if all(z[b]==b.bit_count()-1 for b in x)))
    all_=(1<<len(pi))-1
    g={all_:0};Q=deque([all_]);best=[[-1,-1]for _ in range(len(A)+1)];pair=0
    while Q:
        t=Q.popleft();d=g[t];c=0;u=t;w=0
        while u:
            x=u&-u;u^=x;w+=weights[x.bit_length()-1]
        for s in A:
            x=s&t
            if x==t:c+=1
            elif x not in g:g[x]=d+1;Q.append(x)
        for q in range(max(1,d),c+1):
            pair+=1;h,h2=best[q]
            if w>h:best[q]=[w,h]
            elif h>w>h2:best[q][1]=w
    for q in range(1,len(A)+1):
        k=next(i for i in range(N)if q<=comb(E+i,i));B=lambda NN,EE,k:F(comb(EE,k),comb(NN-1,k)) if k<=EE else F(0)
        a=den*B(N,E,k);b=-1
        if 1<=k<E:b=den*(B(N-1,E-1,k)if q<=comb(E+k-1,k)else B(N,E,k+1))
        elif k==E and E>=2:b=den*B(N,E,E)/E if q<=2*comb(2*E-2,E-1)else 0
        assert best[q]==[a,b],(N,m,E,q,k,best[q],(a,b))
    print('N=%d m=%d: %d original partitions, %d integer rows, %d closed traces, %d attainable trace/q pairs: all exact maxima and strict second maxima PASS'%(N,m,len(pi),len(A),len(g),pair),flush=True)
if __name__=='__main__':
    for N in range(3,1+int(sys.argv[1]if len(sys.argv)>1 else 7)):
        for m in range(3,N):calc(N,m)

~~~~~~


<a id="item-8164a6d5f09d"></a>

### astra_max_plane/verify_sign_sentinel.py

~~~~~~py
"""Exact sentinel sign capacity: independent finite checks, no prospective numerical filter."""
from fractions import Fraction as F
from itertools import combinations_with_replacement as mm,permutations
from math import factorial,comb
from pathlib import Path
import gzip
D=Path(__file__).resolve().parent
def aud(c,d,w):
 a=sum(x>=d for x in c);q=sum(x<0 for x in c);p=sum(x>0 for x in c)
 assert (2*w-1)*(q+1)<=max(0,a-1),(c,d,w,a,q)
 if all(x%d==0 for x in c):
  assert w*(q+1)<=p-1,(c,d,w,p,q)
  if all(x>=0 or x==-d for x in c):assert w*(q+1)==p-1,(c,d,w,p,q)
  pos=[x//d for x in c if x>0];neg=[-x//d for x in c if x<0]
  if p>q+2:e=all(x==1 for x in pos)
  elif p==1:e=True
  elif p==2:e=(1 in pos) or (bool(neg) and len(set(neg))==1 and (pos[0]-1)%neg[0]==0)
  else:e=all(x==1 for x in neg)
  assert (w==min(F(1),F(p-1,q+1)))==e,(c,d,w,p,q,e)
N=O=0
for n in range(1,7):
 for c in mm((-3,-2,-1,1,2,3,4),n):
  # direct distinct labelled permutations when identifying equal labels by symmetry
  words=set(permutations(c));h={}
  for v in words:
   s=0
   for x in v:
    s+=x
    if s>0:
     h[x,s]=h.get((x,s),0)+1;break
  p=sum(x<0 for x in c)
  for (x,s),m in h.items():assert m*(p+1)<=len(words)*c.count(x),(c,s,x,m)
  N+=1;O+=len(words)
print('coefficient multisets',N,'distinct orderings',O,flush=True)
N=0
for n in range(2,8):
 for c in mm(range(-4,6),n):
  sm=[0]*(1<<n);hits=[0]*(n+1)
  for j in range(1,1<<n):
   k=j&-j;sm[j]=sm[j^k]+c[k.bit_length()-1]
   if sm[j]==2:hits[j.bit_count()]+=1
  w=sum(F(v,k*comb(n,k)) for k,v in enumerate(hits) if v)
  aud(c+(4-sum(c),),2,w);N+=1
print('exact original half-integral cube weights',N,flush=True)
f=D.parent/'astra_clifton4/n8_signed_orbits.tsv.gz';N=I=E=0
if f.exists():
 for line in gzip.open(f,'rt'):
  v=list(map(int,line.split()));d=v[0];c=v[1:10];l=v[10:];w=F(105*l[0]+15*l[1]+5*l[2]+3*l[3],840);aud(c,d,w);N+=1
  if d==1:
   I+=1
   if all(x>=0 or x==-1 for x in c):E+=1
 print('all eight-dimensional full-rank augmented orbits',N,'integral',I,'all negatives -1',E,flush=True)

~~~~~~


<a id="item-880c5b8786df"></a>

### astra_max_plane/verify_singleton_stability.py

~~~~~~py
#!/usr/bin/env python3
"""Original vertex counts, exact ladder identity by permutations, published-geometry catalogue crosschecks."""
from itertools import combinations_with_replacement as multisets,permutations
from math import factorial
from fractions import Fraction as F
from collections import Counter
import csv,gzip,sys,pathlib
D=pathlib.Path(__file__).resolve().parent
def formula(c,d):
 n=len(c);w=0;z=[0]*(1<<n)
 for m in range(1,1<<n):
  bit=m&-m;z[m]=z[m^bit]+c[bit.bit_length()-1]
  if z[m]==d:
   k=m.bit_count();w+=factorial(k-1)*factorial(n-k)
 return F(w,factorial(n))
def check(w,c,d):
 p=c.count(d);b=sum(v>=2*d and not v%d for v in c);fr=sum(bool(v%d) for v in c)
 assert (w==1)==(b==0 and not fr),(c,d,w)
 if w==1:return
 bnd=max(F(1,2),F(p,p+1));assert w<=bnd,(c,d,w,bnd)
 if p<=1:
  v=[x for x in c if x and x!=d]
  half=all((2*x)%d==0 and 2*x<=d for x in v)
  exact=half if p==0 else half or len(v)==2 or set(v)=={2*d,-d}
  assert (w==F(1,2))==exact,(c,d,w,p,v,exact)
  return
 rest=[v for v in c if v!=d and v]
 exact=(not fr and b==1 and (max(rest)==2*d or len(rest)==2)) or (fr==2 and len(rest)==2)
 assert (w==bnd)==exact,(c,d,w,p,rest,exact)
ct=0
for n in range(2,8):
 for c in multisets((-5,-4,-3,-2,-1,0,1,2,3,4,5),n):
  d=2;w=formula(c,d);check(w,list(c)+[2*d-sum(c)],d);ct+=1
print('original vertex enumerations (real half-integers):',ct,flush=True)
cp=0;orders=0
for n in range(1,7):
 for c in multisets((-3,-2,-1,0,1,3,4),n):
  # all visible entries in units 1/2, none equals 1
  good=joint=zero=0
  for o in set(permutations(c)):
   s=0;u=0
   for x in o:
    s+=x
    if s>0:u=s;break
   s=0;v=0
   for x in reversed(o):
    s+=x
    if s<0:v=s;break
   good+=(u==2);joint+=(u>0 and v<0 and u+v==2);orders+=1
  assert good==joint,(c,good,joint);cp+=1
print('two-ladder exact identity:',cp,'multisets,',orders,'distinct orders',flush=True)
N=0
for row in list(csv.reader(open(D/'orbits_n6.csv')))[1:]:
 d=int(row[1]);c=list(map(int,row[2].split()));check(F(int(row[4]),int(row[5])),c+[2*d-sum(c)],d);N+=1
for row in list(csv.reader(open(D/'seven_augmented_orbits.tsv'),delimiter='\t'))[1:]:
 d=int(row[0]);c=list(map(int,row[1].split()));check(F(int(row[3]),5040),c,d);N+=1
print('dimensions 6/7: exact precomputed full rank orbit checks',N,flush=True)
D8=D.parent/'astra_clifton4/n8_signed_orbits.tsv.gz'
if D8.exists():
 ct8=0
 for line in gzip.open(D8,'rt'):
  a=list(map(int,line.split()));d=a[0];c=a[1:10];q=a[10:];w=F(105*q[0]+15*q[1]+5*q[2]+3*q[3],840);check(w,c,d);ct8+=1
 print('dimension 8 full rank orbit checks:',ct8)

~~~~~~
