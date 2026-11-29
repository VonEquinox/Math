# 近单位权的系数判据：可复现源码

每个原文件有独立锚点与路径；可用仓库内的 <code>restore.py</code> 生成原生可执行目录。


<a id="item-c426de78e51f"></a>

### astra_max_plane/linear_threshold_decider.py

~~~~~~py
#!/usr/bin/env python3
"""Standalone bounded-parameter exact decision, with polynomial working space.
Input: rational c_1,...,c_n (binary rational encoding, not necessarily dyadic)
and rational R >= 0. Answers whether n(1-w(c)) <= R.
Use CLI: python linear_threshold_decider.py --r 2 1 1 -3 4/3
Only the one-sided cyclic equality and marked sparse-slot capacity are used.
"""
from fractions import Fraction as F
from collections import Counter
from math import lcm
import argparse,json

def decide(coeff,R):
 c=list(map(F,coeff));R=F(R);n=len(c)
 if n<1 or R<0:raise ValueError('positive dimension and nonnegative threshold required')
 p=c.count(1);u=sum(x.denominator==1 and x>=2 for x in c);t=sum(x.denominator!=1 for x in c)
 d=u+F(t,2);b=u+t
 if d>R:return dict(near=False,certificate_id='first-label-budget',scaled_deficit_lower=str(d))
 giants=[x for x in c if x.denominator==1 and x< -p];q=len(giants);hh=max(0,b-1)
 phi=2+F(3*hh,q+1)+F(hh*(hh-1),(q+1)*(q+2))
 lo=max(q-b*phi,F(q) if not b else d+q-d*phi,F(q,4),d)
 if lo>R:return dict(near=False,certificate_id='giant-stop-budget',scaled_deficit_lower=str(lo))
 exc=[x for x in c if x.denominator!=1 or x>=2 or x< -p]
 o=[int(x) for x in c if x.denominator==1 and -p<=x<=1]
 assert len(exc)==q+b and len(exc)<=6*R and len(exc)+len(o)==n
 dp=[Counter() for _ in range(len(o)+1)];dp[0][0]=1
 for i,x in enumerate(o):
  for k in range(i,-1,-1):
   for s,z in dp[k].items():dp[k+1][s+x]+=z
 fac=[1]
 for k in range(1,n+1):fac.append(k*fac[-1])
 weights=[0]+[fac[k-1]*fac[n-k] for k in range(1,n+1)]
 den=1
 for x in exc:den=lcm(den,x.denominator)
 ex=[x.numerator*(den//x.denominator) for x in exc]
 prev=num=s=j=0
 # No table of exceptional subsets.  Each Gray step changes one tagged item.
 for i in range(1<<len(ex)):
  g=i^(i>>1)
  if i:
   bit=g^prev;idx=bit.bit_length()-1
   if g&bit:s+=ex[idx];j+=1
   else:s-=ex[idx];j-=1
  prev=g;delta=den-s
  if delta%den:continue
  v=delta//den
  if v < -n*p or v>p:continue
  num+=sum(z.get(v,0)*weights[j+k] for k,z in enumerate(dp))
 w=F(num,fac[n]);r=n*(1-w)
 return dict(near=r<=R,certificate_id='streaming-exact-cardinality-sum',exact_weight=str(w),scaled_deficit=str(r),exceptional_count=len(ex))
if __name__=='__main__':
 pa=argparse.ArgumentParser(description=__doc__);pa.add_argument('--r',required=True);pa.add_argument('coeff',nargs='*');pa.add_argument('--file');a=pa.parse_args()
 vals=a.coeff+((open(a.file).read().replace(',',' ').split()) if a.file else [])
 print(json.dumps(decide(vals,a.r),ensure_ascii=False,indent=2))

~~~~~~


<a id="item-0581c0c1f79d"></a>

### astra_max_plane/near_unit_certificate.py

~~~~~~py
"""Dimension-compressed, exact rational bounds for Boolean hyperplane weight.
Usage: python near_unit_certificate.py '[["1",1000],["-10",20],["2/3",1]]'
Outputs certificates for n*(1-w), not an exact weight evaluation or novelty claim.
Repeated values may be grouped; only rational input is accepted by this utility.
The proofs allow arbitrary real coefficients. The unit threshold is exactly 1.
"""
import json,sys
from collections import Counter
from fractions import Fraction as F

def certify(rows):
 c=Counter()
 for v,m in rows:
    if type(m)!=int or m<=0:raise ValueError("multiplicities must be positive integers")
    c[F(v)]+=m
 n=sum(c.values())
 if not n:raise ValueError("dimension zero")
 t=sum(m for v,m in c.items() if v.denominator>1)
 u=sum(m for v,m in c.items() if v.denominator==1 and v>=2)
 b=t+u;N=n-b;d=Counter()
 for v,m in c.items():
    if v.denominator==1 and v<=1:d[1-int(v)]+=m
 C0=sum(h*m for h,m in d.items());D=min(N,C0)
 if C0<=N:e=d.copy();L=None
 else:
    s=0;lo=0;active=N-d[0]
    for h in sorted(k for k in d if k):
        nx=s+active*(h-lo)
        if nx>=N:
            L=lo+(N-s+active-1)//active
            break
        s=nx;active-=d[h];lo=h
    e=Counter()
    for h,m in d.items():
        e[min(h,L-1)]+=m
    r=N-sum(h*m for h,m in e.items());e[L-1]-=r;e[L]+=r
 H=N-D;S=sum(h*(h-1)*m for h,m in e.items())
 assert sum(e.values())==N and sum(h*m for h,m in e.items())==D
 basic=F(2*u+t,2);lo=basic;hi=F(n);best=None;R=F(0);J=None
 if N:
    if N==1:R=F(1);J=0
    else:
        A=F(H,N);B=F(S,2*N*(N-1))
        l=0;r=N
        while r-l>1:
            m=(l+r)//2
            if 1-A*m-B*m*(m-1)>=0:l=m
            else:r=m
        J=l;p1=F(J*(J+1),2);p2=F(J*(J+1)*(2*J+1),6);p3=p1*p1
        R=(J+1)+(B-A-F(1,N))*p1+(-B-(B-A)/N)*p2+B*p3/N
    if t:lo=max(lo,R*(1 if b==1 else F(t,2*b)))
    # Remove all exceptions plus r most negative ordinary labels as possible interlopers.
    # If residual drift is positive, without-replacement first passage has mean <= (N-r)/s.
    r=0;s=N-C0
    def test(r,s,threshold):
        nonlocal hi,best
        if s<=0 or r==N:return
        v=F((b+r)*(N-r),s)
        if v<hi:hi=v;best={'extra_deleted':r,'deleted_degrees_at_least':threshold,'remaining_length':N-r,'remaining_drift':s}
    test(r,s,None)
    for h in sorted((k for k in d if k>=2),reverse=True):
        m=d[h];r+=m;s+=(h-1)*m;test(r,s,h)
 assert 0<=lo<=hi<=n,(lo,hi)
 return {'n':n,'nonintegral':t,'integer_overshoots':u,'ordinary':N,'waterfill_level':L,'H':H,'S':S,
         'safe_prefix_cutoff':J,'birthday_path_lower_bound':str(R),'n_times_deficit_interval':[str(lo),str(hi)],
         'upper_certificate':best,'criterion_scope':'nonintegral families (t>=1); finite bounds are not exact weights'}
if __name__=='__main__':print(json.dumps(certify(json.loads(sys.argv[1]) if len(sys.argv)>1 else json.load(sys.stdin)),indent=2))

~~~~~~


<a id="item-bdd6becc7fd3"></a>

### astra_max_plane/near_weight_decider.py

~~~~~~py
#!/usr/bin/env python3
"""Provably FPT exact near-one decision for a binary-rational normalized Boolean hyperplane.
Examples: python near_weight_decider.py --r 2 1 1 -1 -1
          python near_weight_decider.py --r 3 --file rational-coefficients.txt
An early NO certificate need not evaluate the full weight by exponential subset enumeration."""
from fractions import Fraction as F
from math import factorial
from collections import Counter
from itertools import chain
import argparse,json
def decide(coeff,r):
    c=list(map(F,coeff));r=F(r);n=len(c)
    if n<1 or r<0:raise ValueError('positive dimension and nonnegative deficit threshold required')
    p=c.count(F(1));b=sum(x.denominator!=1 or x>=2 for x in c)
    if b>2*r:return dict(near=False,certificate='first-step (sharper combined test below)',n=n,observed=b,limit=str(2*r))
    t=sum(x.denominator!=1 for x in c);u=b-t
    if F(t,2)+u>r:return dict(near=False,certificate='fractional/overshoot rotation bound',n=n,observed=str(F(t,2)+u),limit=str(r))
    aug=c+[2-sum(c)]
    if all(x.denominator==1 and x<=1 for x in aug):return dict(near=True,exact_weight='1',certificate='integral unit trace',n=n)
    pg=aug.count(F(1))
    if n*(1-max(F(1,2),F(pg,pg+1)))>r:return dict(near=False,certificate='augmented singleton stability',n=n,p=pg,deficit_lower=str(n*(1-max(F(1,2),F(pg,pg+1)))),limit=str(r))
    exceptional=[];ordinary=[];q=0
    for x in c:
        if x.denominator!=1 or x>=2:exceptional.append(x)
        elif x< -p:q+=1;exceptional.append(x)
        else:ordinary.append(int(x))
    # Reversal plus the exact without-replacement two-giant record potential.
    hh=max(0,b-1)
    phi=2+F(3*hh,q+1)+F(hh*(hh-1),(q+1)*(q+2))
    qbound=min(r+2*b*b,r+b*phi,r+3*b,r+(u+F(t,2))*(phi-1),4*r)
    if q>qbound:return dict(near=False,certificate='giant negative gaps: cyclic quadratic plus linear marked sparse-tail capacity',certificate_id='giant-negative-gaps',n=n,p=p,b=b,giants=q,limit=str(qbound))
    d=max(0,-sum(ordinary));lim=2*p*(r+1+2*b*(len(exceptional)+1))
    if d>lim:return dict(near=False,certificate='periodic descending record gaps',certificate_id='descending-record-gaps',n=n,p=p,b=b,giants=q,ordinary_deficit=d,limit=str(lim))
    # DP only on bounded integer ordinary sums and subset cardinality.
    a=[Counter() for _ in range(len(ordinary)+1)];a[0][0]=1
    for i,x in enumerate(ordinary):
        for j in range(i,-1,-1):
            for s,v in a[j].items():a[j+1][s+x]+=v
    fac=[1]
    for i in range(1,n+1):fac.append(fac[-1]*i)
    weights=[0]+[fac[j-1]*fac[n-j] for j in range(1,n+1)]
    # Dynamic multiplicities grouped by (size,rational sum) on the small core.
    ex=Counter({(0,F(0)):1})
    for x in exceptional:
        ex.update(Counter({(j+1,s+x):v for (j,s),v in ex.items()}))
    lo=sum(min(0,x) for x in ordinary);hi=p
    num=0
    for (j,s),v in ex.items():
        target=1-s
        if target.denominator!=1 or not lo<=target<=hi:continue
        target=int(target);num+=v*sum(weights[j+k]*z.get(target,0) for k,z in enumerate(a))
    w=F(num,fac[-1]);return dict(near=n*(1-w)<=r,exact_weight=str(w),certificate='exact ordinary sum/count DP + exceptional subset aggregation',n=n,p=p,b=b,giants=q,ordinary_sum_range=[lo,hi],exceptional_slots=len(exceptional),exceptional_states=len(ex),weight_deficit_scaled=str(n*(1-w)))
if __name__=='__main__':
    pa=argparse.ArgumentParser(description=__doc__);pa.add_argument('--r',required=True);pa.add_argument('coeff',nargs='*');pa.add_argument('--file');a=pa.parse_args()
    vals=a.coeff+((open(a.file).read().replace(',',' ').split()) if a.file else []);print(json.dumps(decide(vals,a.r),ensure_ascii=False,indent=2))

~~~~~~


<a id="item-ccac573774a2"></a>

### astra_max_plane/q13_counts.py

~~~~~~py
"""Independent count of all labeled k=13 defect patterns satisfying the elementary degree-six residue bound.
Uses the logarithmic derivative of the complete-homogeneous generating function, not edge list construction."""
from functools import lru_cache
from itertools import combinations
from math import prod,factorial
from collections import Counter
from pathlib import Path
import sys

@lru_cache(None)
def count(r,deg):
    # coefficient of monomial x^deg in the multiset generating function of r-subsets
    n=len(deg);q=sum(deg)//r
    if min(deg)<0 or max(deg)>q:return 0
    if not q:return 1
    ans=0
    for s in combinations(range(n),r):
        for ell in range(1,min(deg[i] for i in s)+1):
            z=list(deg)
            for i in s:z[i]-=ell
            ans+=count(r,tuple(sorted(z)))
    assert ans%q==0
    return ans//q
def vec(q,total,n=7,low=0,sortedonly=False):
    if n==0:
        if not total:yield ()
        return
    for z in range(max(low,total-q*(n-1)),min(q,total)+1):
        for b in vec(q,total-z,n-1,z if sortedonly else 0,sortedonly):yield (z,)+b
def go():
    expect=[]
    for d in range(5):
        q=9-2*d;cap=(7*13+9-5*d)//30
        # A coordinate list can be sorted for pair degrees only. Sum triple-degree vectors relative to that fixed ordering.
        # Need only distinct residue classes of the triple sequence. Pre-hash by ordered mod5 signature.
        tc=Counter()
        for z in vec(q,3*q):
            val=count(3,tuple(sorted(z)))
            if val:tc[tuple(i%5 for i in z)]+=val
        total=0
        for p in vec(d,2*d,sortedonly=True):
            mul=count(2,p)*factorial(7)//prod(factorial(c) for c in Counter(p).values())
            if not mul:continue
            admissible=set()
            for a in range(5):
                for c in range(cap+1):
                    for m in vec(cap,c):
                        admissible.add(tuple((a+u-v)%5 for u,v in zip(p,m)))
            total+=mul*sum(tc[h] for h in admissible)
        expect.append(total);print('d,independent labeled degree-polynomial count',d,total,flush=True)
    if len(sys.argv)>1:
        lines=[list(map(int,l.split())) for l in Path(sys.argv[1]).read_text().splitlines()]
        assert [r[0] for r in lines]==list(range(5))
        assert [r[2] for r in lines]==expect
        print('PASS: 4713 unique S7-orbits cover exactly every labeled profile still possible.')
if __name__=='__main__':go()

~~~~~~


<a id="item-623aa3b04f0c"></a>

### astra_max_plane/q13_high.cpp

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
int targetK=13;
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
// Each canonical label order sorts bidegrees (incidences in pairs, triples).
// Within a tie-block every relabeling is tested; sorted masks are then compared.
R canonical(const R& p){
 array<int,7> degree{};for(int x:p)for(int i=0;i<7;++i)if(split[x]&(1<<i))
 degree[i]+=pop(split[x])==2?16:1;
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
 for(int d=0;d<=4;++d){
  set<R> paircur={{}};for(int z=0;z<d;++z){set<R> next;for(auto&p:paircur)for(int e:edge){R t=p;t.push_back(sr[e]);next.insert(canonical(t));}paircur.swap(next);}
  set<R> all;ll labeled=0;
  int q=9-2*d,cap=(7*targetK+9-5*d)/30;
  for(const R&ep:paircur){
   Bv degP{};for(int r:ep)for(int i=0;i<7;++i)if(split[r]&(1<<i))degP[i]++;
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
  int d=0;for(int j:p)d+=(pop(split[j])==2);int cap=7*targetK+9-5*d;
  // Congruence differences independent of #32; early purely generic restriction.
  int req=-1;int nv=0;for(int i=0;i<7;i++){int v=n5[i];for(int j:p)if((split[j]>>i)&1)v+=(pop(split[j])==3?1:-1);v=(v%5+5)%5;if(i&&v!=req)return;req=v;}
  for(int c=0;30*nm+35*c<=cap;c++){
   if((cap-30*nm-35*c)%10!=0)continue;try32(c,0,cs);
  }
 }
 void run(){
  int d=0;for(int j:p)d+=(pop(split[j])==2);for(int m=0;30*m<=7*targetK+9-5*d;m++)visit5(0,m);
  int ix=0;for(auto cs:finalset){const W a=fwcols(cs);
   flow<<id<<' '<<ix;for(int h:tr)flow<<' '<<(a[wid[h^127]]-wtar[wid[h^127]])/8;for(int h:edge)flow<<' '<<(a[wid[h]]-wtar[wid[h]])/8;flow<<'\n';
   colout<<id<<' '<<ix;for(int j:cs)colout<<' '<<j;colout<<'\n';ix++;
  }cout<<id<<" switch="<<seenSwitch<<" raw="<<raw<<" feasible-quota="<<passed<<" high-orbits="<<ix<<endl;
 }
};
int main(int ac,char**av){
 init();auto d=defects();string pre=ac>1?av[1]:"q22";ofstream f(pre+"-lower.txt");ofstream cs(pre+"-high.txt");
 int lo=ac>2?atoi(av[2]):0,hi=ac>3?atoi(av[3]):(int)d.size();
 ofstream pat(pre+"-patterns.txt");for(int i=0;i<(int)d.size();++i){pat<<i;for(int x:d[i].first)pat<<" "<<split[x];pat<<"\n";}pat.close();
 cout<<"defect-orbits="<<d.size()<<endl;
 for(int i=lo;i<min(hi,(int)d.size());i++){Cases h(i,d[i].first,f,cs);h.run();f.flush();cs.flush();}
}

~~~~~~


<a id="item-6b6655482604"></a>

### astra_max_plane/q13_high_secondary.cpp

~~~~~~cpp
// Independent quartic-switching replay on independently counted profiles.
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
int targetK=13;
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
 int cap=(7*targetK+9-5*d)/30;for(int a=0;a<5;a++){int s=0;for(int i=0;i<7;i++)s+=((a-v[i])%5+5)%5;if(s<=cap)return true;}return false;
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
  int d=0;for(int j:p)d+=(pop(split[j])==2);int cap=7*targetK+9-5*d;
  // Congruence differences independent of #32; early purely generic restriction.
  int req=-1;int nv=0;for(int i=0;i<7;i++){int v=n5[i];for(int j:p)if((split[j]>>i)&1)v+=(pop(split[j])==3?1:-1);v=(v%5+5)%5;if(i&&v!=req)return;req=v;}
  for(int c=0;30*nm+35*c<=cap;c++){
   if((cap-30*nm-35*c)%10!=0)continue;try32(c,0,cs);
  }
 }
 void run(){
  int d=0;for(int j:p)d+=(pop(split[j])==2);for(int m=0;30*m<=7*targetK+9-5*d;m++)visit5(0,m);
  int ix=0;for(auto cs:finalset){const W a=fwcols(cs);
   flow<<id<<' '<<ix;for(int h:tr)flow<<' '<<(a[wid[h^127]]-wtar[wid[h^127]])/8;for(int h:edge)flow<<' '<<(a[wid[h]]-wtar[wid[h]])/8;flow<<'\n';
   colout<<id<<' '<<ix;for(int j:cs)colout<<' '<<j;colout<<'\n';ix++;
  }cout<<id<<" switch="<<seenSwitch<<" raw="<<raw<<" feasible-quota="<<passed<<" high-orbits="<<ix<<endl;
 }
};
int main(int ac,char**av){
 if(ac!=3)return 2;init();string pre=av[1];ifstream in(av[2]);if(!in)return 2;
 ofstream f(pre+"-lower.txt"),colsout(pre+"-high.txt");string line;while(getline(in,line)){
  istringstream ss(line);int id,m;ss>>id;R p;while(ss>>m)p.push_back(sr[m]);sort(p.begin(),p.end());Cases care(id,p,f,colsout);care.run();
 }
}

~~~~~~


<a id="item-bccac6b70e42"></a>

### astra_max_plane/q13_orbit_check.cpp

~~~~~~cpp
// Standalone independent validation of a complete k=13 defect-profile list.
// Checks every permutation of labels, pairwise nonisomorphism, exact labelled counts.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
long long binom(int n,int k){long long v=1;for(int i=1;i<=k;++i)v=v*(n-i+1)/i;return v;}
int main(int ac,char**av){
 if(ac!=2)return 1;vector<array<uint8_t,128>> tg;array<int,7> g{0,1,2,3,4,5,6};
 do{array<uint8_t,128>a{};for(int m=0;m<128;++m)for(int j=0;j<7;++j)if(m&(1<<j))a[m]|=1<<g[j];tg.push_back(a);}while(next_permutation(g.begin(),g.end()));
 ifstream f(av[1]);set<uint64_t> canon;string line;long long cnt[5]{},nc[5]{};
 while(getline(f,line)){istringstream in(line);int id,a;in>>id;vector<int> v;int d=0;while(in>>a){assert(a>0&&a<128);int s=__builtin_popcount((unsigned)a);if(s==2)++d;else assert(s==3);v.push_back(a);}
  assert((int)v.size()+d==9);map<uint64_t,int> freqs;for(auto&p:tg){array<uint8_t,9> z{};for(int i=0;i<(int)v.size();++i)z[i]=p[v[i]];sort(z.begin(),z.end());uint64_t k=0;for(int i=0;i<9;++i)k=(k<<7)|z[i];++freqs[k];}
  assert(canon.insert(freqs.begin()->first).second);for(auto[h,n]:freqs)assert(n*(int)freqs.size()==5040);
  ++nc[d];cnt[d]+=freqs.size();
 }
 for(int d=0;d<=4;++d)cout<<d<<" "<<nc[d]<<" "<<cnt[d]<<"\n";
}

~~~~~~


<a id="item-d539a3bc91d3"></a>

### astra_max_plane/sparse_dual_negative.cpp

~~~~~~cpp
// Completely independent separation oracle over nonzero NEGATIVE coefficients, not full positive deficit partitions.
// Exact signed 128-bit inner products; wrapper checks final rank and binomial common-denominator limits.
#include<bits/stdc++.h>
using namespace std;using I=long long;using J=__int128_t;
int N,r,m;long long countall;J wt[70],best;I C[70][70];
J K[68][35][34][18];I DP[35][34][18];int b[35];vector<int>winner;J byval[68]{};bool seen[68]{};vector<int>by[68];
J parse(string s){J n=0;for(char c:s)if(isdigit(c))n=10*n+c-'0';return s[0]=='-'?-n:n;}
string wr(J n){if(!n)return "0";if(n<0)return "-"+wr(-n);string s;for(;n;n/=10)s+=char('0'+(int)(n%10));reverse(s.begin(),s.end());return s;}
void rec(int h,int sum,int lo){int z=N-2-sum;if(sum+2>=r){J v=0;for(int a=0;a<=min(m-1,sum);a++)for(int j=0;j<=min(h,a/2);j++)if(DP[h][a][j])v+=(J)DP[h][a][j]*K[z][h][a][j];if(!countall||v>best){best=v;winner.assign(b,b+h);}int sz=2+sum;if(!seen[sz]||v>byval[sz]){seen[sz]=true;byval[sz]=v;by[sz].assign(b,b+h);}countall++;}
 for(int x=lo;x<=z;x++){b[h]=x;for(int i=0;i<m;i++)for(int j=0;j<=min(h+1,i/2);j++)DP[h+1][i][j]=DP[h][i][j]+(i>=x&&j>0?DP[h][i-x][j-1]:0);rec(h+1,sum+x,x);}}
int main(int ac,char**av){N=atoi(av[1]);r=atoi(av[2]);assert(N<=66&&r>=2);m=N/2;for(int i=0;i<=N;i++){C[i][0]=C[i][i]=1;for(int j=1;j<i;j++)C[i][j]=C[i-1][j]+C[i-1][j-1];}
 for(int j=1;j<=m;j++){string s;cin>>s;wt[j]=parse(s);}
 for(int z=0;z<=N-2;z++)for(int h=0;h<=(N-2-z)/2;h++){int p=N-z-h;for(int a=0;a<m;a++)for(int j=0;j<=min(h,a/2);j++){int np=1+a-j;if(np<0||np>p)continue;J v=0;for(int t=a+1;t<=min(m,a+1+z);t++){int hit=t-1-a;v+=wt[t]*(J)C[z][hit];}K[z][h][a][j]=v*(J)C[p][np];}}
 DP[0][0][0]=1;rec(0,0,2);cout<<countall<<" "<<wr(best)<<"\n";cerr<<"argmax negative deficits:";for(int x:winner)cerr<<" "<<x;cerr<<"\n";if(ac>3)for(int z=0;z<=N;z++)if(seen[z]){cerr<<"p "<<z<<" "<<wr(byval[z]);for(int a:by[z])cerr<<" "<<a;cerr<<"\n";}}

~~~~~~


<a id="item-854607899917"></a>

### astra_max_plane/verify_collinear_maximal_iff.py

~~~~~~py
"""Two genuinely different checks: (A) the predicted joint Hermite division
test on visible local jets of polynomial graphs, (B) original native (x,y)
Hasse evaluation over the entire red coordinate algebra; no inverse local
maps, residues, E_j, or generating-function identity enter (B)."""
import numpy as np, math
from verify_delayed_staircase import P,poly,conv,powpoly,erem,hpoly
from verify_guardo_first_jumps import basis,dtype_poly,mult,rowrank
from verify_guardo_multipuncture import evalblock
def plus(a,b,u=1):
 z=np.zeros(max(len(a),len(b)),dtype=np.int64);z[:len(a)]+=a;z[:len(b)]+=u*b;return z%P
def term(z,d,c):return plus(z,poly([0]*d+[c]))
def strip(z):
 while len(z) and not z[-1]:z=z[:-1]
 return z
def rem(z,Q):return strip(erem(strip(z),Q))
def squarefree(z):
 u,v=z.copy(),strip(z[1:]*np.arange(1,len(z))%P)
 while len(v):u,v=v,erem(u,v)
 return len(u)==1
def make(t,a,orderh,defect):
 H=hpoly(t);q,r=divmod(a,t); assert r==0
 # F=y-f(x); f=H^q or H^q+H^h. A=1 exactly.
 f=powpoly(H,q)
 if orderh<q:f=plus(f,powpoly(H,orderh))
 b=a+t-1;K=[H]+[poly([3+j+i*j for i in range(t-j+1)]) for j in range(1,t+1)]
 G=K+[poly([])]*(b-t-1)+[poly([1])]
 if defect=='slope':G[0]=plus(G[0],conv(H,poly([0,1])))
 if isinstance(defect,int):
  j=defect-1;G[j]=term(G[j],max(0,t-j+1),1)
 for coeff in range(1,20):
  G[b]=poly([coeff]);s=poly([])
  for v in reversed(G):s=plus(conv(s,f) if len(s) else poly([]),v)
  assert len(s)==a*b+1 and not len(rem(s,H))
  red=np.polynomial.polynomial.polydiv([0],[1])[0] if False else np.zeros(len(s)-t,dtype='int64')
  z=s.copy()
  for j in range(len(red)-1,-1,-1):
   red[j]=z[t+j];z[j:j+t+1]=(z[j:j+t+1]-red[j]*H)%P
  assert not np.any(z)
  red=red*pow(int(red[-1]),-1,P)%P
  if squarefree(red) and all(sum(int(c)*pow(i,k,P) for k,c in enumerate(red))%P for i in range(1,t+1)):break
 else:raise ValueError('many bad reductions')
 return H,f,G,red,b
def check(t,a,orderh,defect,mm):
 H,f,G,red,b=make(t,a,orderh,defect);N=len(red)-1;mx=max(mm);maxD=mx*a+a-2-(mx-1)
 col=basis(2,maxD);xx=dtype_poly([0,1],red);yy=dtype_poly(f,red);mons={(0,0):dtype_poly([1],red)}
 for i,j in col[1:]:mons[i,j]=mult(mons[i-1,j],xx,red) if i else mult(mons[i,j-1],yy,red)
 ntest=0
 for m in mm:
  # Direct hidden–joint–factor checker with A=(F-F|L)/y=1, no curve root evaluation.
  eligible=not len(rem(f,powpoly(H,m)))
  if eligible:
   for l in range(m):
    rr=rem(G[l],powpoly(H,m-l))
    if len(rr)-1>t-l and len(rr):eligible=False;break
  D=m*a+a-2-(m-1);cols=basis(2,D);ders=basis(2,m-1);R=np.zeros((N*len(ders),len(cols)),np.int32)
  for k,(p,q) in enumerate(ders):
   for j,(u,v) in enumerate(cols):
    if u>=p and v>=q:R[k*N:(k+1)*N,j]=math.comb(u,p)*math.comb(v,q)%P*mons[u-p,v-q]%P
  W=np.vstack([R]+[evalblock(2,D,m,(i,0)) for i in range(1,t+1)]);h=rowrank(W)-rowrank(R)
  assert h==int(eligible),(t,a,m,defect,h,eligible)
  print('native a,b,t,F-contact,defect,m,D,dim',a,b,t,orderh,defect,m,D,h,flush=True);ntest+=1
 return ntest
todo=[(2,6,3,None,[2,3,4]),(2,6,3,'slope',[2,3]),(2,6,3,3,[2,3]),(2,6,2,None,[2,3]),(2,8,4,4,[2,3,4]),(2,8,4,None,[3,4]),(3,9,3,None,[2,3]),(3,9,3,3,[2,3]),(3,9,2,None,[2,3])]
print('PASS',sum(check(*c) for c in todo),'independent raw rank vs Hermite division at full gain.',flush=True)

~~~~~~


<a id="item-c66710efd85e"></a>

### astra_max_plane/verify_escaping_jumps.py

~~~~~~py
from fractions import Fraction as F
from math import comb
from itertools import combinations_with_replacement as mm,permutations,product
def orig(c,d=1):
 n=len(c);s=[0]*(1<<n);v=[0]*(n+1)
 for x in range(1,1<<n):
  b=x&-x;s[x]=s[x-b]+c[b.bit_length()-1]
  if s[x]==d:v[x.bit_count()]+=1
 return sum(F(v[k],k*comb(n,k)) for k in range(1,n+1))
a=0
for n in range(2,8):
 for c in mm(range(-4,6),n):
  aug=c+(4-sum(c),);R=n*(1-orig(c,2));g=sorted([-x for x in aug if x<0],reverse=True);assert max(aug)-4<=sum(g[:int(R)]);a+=1
print('real half-integral majorization and exact original weights:',a,flush=True)
N=0
for m in range(2,8):
 for v in mm((-6,-3,-1,0,1),m):
  W=set(permutations(v));M=sum(max(0,-x) for x in v)
  for B in [2,4,7,12]:
   h=m//2;Ltot=Ttot=0
   for x in W:
    s=0;T=D=m+1
    for j,y in enumerate(x,1):
     s+=y
     if s==1 and T==m+1:T=j
     if s<=1-B and D==m+1:D=j
    Ttot+=min(m,T);Ltot+=min(T,D,h)
   assert Ttot<=Ltot*(1+F(2*M,B-1)+F(m,h)),(v,B)
   for rest in [(),(-9,),(2,)]:
    c=v+(B,)+rest;n=len(c);e=len(rest)+1
    assert F(Ltot,len(W))<=n*(1-orig(c))*e,(v,B,rest)
   N+=1
print('ordinary order/marked step finite-stop cases:',N,'with three distinct exceptional environments and original cube checks',flush=True)

~~~~~~


<a id="item-1ec3e6d7b5c4"></a>

### astra_max_plane/verify_guardo_first_jumps.py

~~~~~~py
"""Independent raw original-coordinate Hasse check of degree thresholds and jump sizes.
No local residue conditions. Red points in graph families are evaluated in their
univariate coordinate algebra; vertical punctures use two monic power relations.
The finite checks supplement the characteristic-free/characteristic-zero proofs."""
import sys,numpy as np,itertools,math
P=1009
def rowrank(A):
 A=np.array(A,dtype=np.int32)%P
 nr,n=A.shape;r=0
 for c in range(n):
  nz=np.nonzero(A[r:,c])[0]
  if not nz.size:continue
  k=r+int(nz[0])
  if k!=r:A[[r,k]]=A[[k,r]]
  inv=pow(int(A[r,c]),-1,P)
  ix=np.flatnonzero(A[r+1:,c])+r+1
  # Chunk to minimize peak temporary memory.
  for i in range(0,len(ix),70):
   uu=ix[i:i+70];A[uu,c:]=(A[uu,c:]-(A[uu,c]*inv%P)[:,None]*A[r,c:])%P
  r+=1
  if r==nr:break
 return r
def comps(n,d):
 if n==1:yield(d,);return
 for i in range(d+1):
  for t in comps(n-1,d-i):yield(i,)+t
def basis(n,d):return [t for e in range(d+1) for t in comps(n,e)]
def dtype_poly(u,g):
 v=np.array(u,dtype=np.int64)%P;k=len(g)-1
 if len(v)<k:v=np.pad(v,(0,k-len(v)))
 for j in reversed(range(k,len(v))):
  if v[j]:v[j-k:j]-=v[j]*g[:k];v[j-k:j]%=P
 return v[:k].astype(np.int32)
def mult(u,v,g):return dtype_poly(np.convolve(u.astype('int64'),v.astype('int64')),g)
def raw_quotient(m,D,red):
 mons=basis(2,D);der=basis(2,m-1);N=len(next(iter(red.values())));n=len(mons);A=np.zeros((len(der)*N,n),np.int32)
 for i,(p,q) in enumerate(mons):
  for j,(u,v) in enumerate(der):
   if u<=p and v<=q:A[j*N:(j+1)*N,i]=(math.comb(p,u)*math.comb(q,v)%P)*red[p-u,q-v]%P
 # White support (0,0): original derivatives are the coordinate columns of degree <m.
 # After adding their distinct unit rows, rank is #white columns + rank(red with those columns removed).
 nw=len(der); return nw+rowrank(A[:,nw:])-rowrank(A)
def graph(a,k,m,D):
 # y=x^a+c*x^k; k=a means c=0, otherwise c is picked transverse.
 def erem(u,v):
  while len(u)>=len(v):
   h=len(u)-len(v)
   u[h:]=(u[h:]-(u[-1]*pow(int(v[-1]),-1,P)%P)*v)%P
   while len(u) and not u[-1]:u=u[:-1]
  return u
 for c in ([0] if k==a else [1,2,3,5,7]):
  g=np.zeros(a+1,dtype=np.int32);g[a]=1;g[k]=(g[k]+c)%P
  z=np.array([1],np.int64)
  for _ in range(a+1):z=np.convolve(z,g)%P
  z[1]=(z[1]-1)%P;prime=z[1:]*np.arange(1,len(z))%P;u=z.copy();v=prime.copy()
  while len(v):u,v=v,erem(u,v)
  if len(u)==1:break
 else:raise Exception('nontransverse')
 R=z[1:];one=dtype_poly([1],R);x=dtype_poly([0,1],R);y=dtype_poly(g,R);d={(0,0):one}
 for n in range(1,D+1):
  for p in range(n+1):q=n-p;d[p,q]=mult(d[p-1,q],x,R) if p else mult(d[p,q-1],y,R)
 return raw_quotient(m,D,d)
def maximal(a,m,D):
 J=np.zeros(a+1,dtype=np.int32);J[0]=P-1;J[a-1]=1;J[a]=1
 v=dtype_poly([1],J);x=dtype_poly([0,1],J);xp=[v]
 for i in range(D):xp.append(mult(xp[-1],x,J))
 H=(a-1)*(a+1);zero=np.zeros(a,np.int32);R={}
 for p,q in basis(2,D):
  e=np.zeros(H,np.int32);h,l=divmod(q,a+1);s=(p+(a+1)*h)%(a-1);e[(a+1)*s+l]=(-1)**h
  R[p,q]=np.r_[xp[p] if not q else zero,e]
 return raw_quotient(m,D,R)
def cart(t,m,D):
 n=len(t);mons=np.array(basis(n,D));der=basis(n,m-1);NW=len(der);rows=[]
 for point in itertools.product(*(range(k) for k in t)):
  if not any(point):continue
  T=[np.array([[math.comb(j,s)*pow(x,j-s,P)%P if j>=s else 0 for j in range(D+1)] for s in range(m)],np.int32) for x in point]
  for e in der:
   v=np.ones(len(mons),np.int32)
   for z,u in enumerate(e):v=v*T[z][u,mons[:,z]]%P
   rows.append(v)
 A=np.array(rows);return NW+rowrank(A[:,NW:])-rowrank(A)
if __name__=='__main__':
 done=0
 for a in (2,3,4):
  for m in range(1,a+3):
   D=a*m+a-1
   for q in range(2,a+2):
    for drop in (1,0):
     v=maximal(a,m,D-drop) if q==a+1 else graph(a,q,m,D-drop);pred=0 if drop else min(m,q)
     assert v==pred,(a,m,q,drop,v,pred);done+=1
   print('all pure and mixed row systems',a,m,'PASS',flush=True)
 for ds,ms in [((3,5),(2,3,4)),((2,2,4),(2,3)),((2,4,4),(2,3)),((2,2,2,4),(2,))]:
  a=min(ds);r=ds.count(a)
  for m in ms:
   D=(m-1)*a+sum(x-1 for x in ds)
   for drop in (1,0):
    v=cart(ds,m,D-drop);pred=0 if drop else math.comb(m+r-2,r-1)
    assert v==pred,(ds,m,D,drop,v,pred);done+=1
   print('native higher-dimensional',ds,m,'threshold',D,'jump',pred,'PASS',flush=True)
 print('PASS',done,'raw Hasse comparisons mod',P,flush=True)

~~~~~~


<a id="item-413c4ac0e70c"></a>

### astra_max_plane/verify_linear_kernel.py

~~~~~~py
"""Checks raw strict-record reversal and the exact harmonic/optimal-control sparse-tail certificate."""
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement, permutations
from math import factorial
from collections import Counter
@cache
def phi(g,h):
    return 2+F(3*h,g+1)+F(h*(h-1),(g+1)*(g+2))
@cache
def opt(g,h,k):
    if not g:return F(0)
    a=F(g,g+h);x=F(h,g+h)*opt(g,h-1,0) if h else 0
    if k==2:return x
    if k==1:return x+a*(1+opt(g-1,h,2))
    return x+a*max(opt(g-1,h,0),1+opt(g-1,h,1))
ng=0
for h in range(24):
 for g in range(1,44):
    r=F(g,g+h)*phi(g-1,h)
    if h:r+=F(h,g+h)*phi(g,h-1)
    assert r==phi(g,h)
    if g>=2:assert F(g*(g-1),(g+h)*(g+h-1))*phi(g-2,h)==1+F(g,g+h)
    assert opt(g,h,0)<=phi(g,h),(g,h)
    ng+=1
print('independent all-remainder dynamic control, harmonic equations and forced GG payment',ng,flush=True)
def weight(c):
 n=len(c);dp=[Counter() for _ in range(n+1)];dp[0][0]=1
 for i,x in enumerate(c):
  for j in range(i,-1,-1):
   for h,z in dp[j].items():dp[j+1][h+x]+=z
 return sum((F(factorial(k-1)*factorial(n-k)*dp[k][2],factorial(n)) for k in range(1,n+1)),F(0))
raw=0
for n in range(1,12):
 for c in combinations_with_replacement((-12,-5,-2,2,3,8),n):
  p=c.count(2);b=sum(x%2 or x>=4 for x in c);q=sum(not x%2 and x< -2*p for x in c);w=weight(c);r=n*(1-w)
  d=sum((F(1,2) if x%2 else F(x>=4) for x in c),F(0))
  assert q<=r+b*phi(q,max(0,b-1)) and q<=r+3*b and q<=r+d*(phi(q,max(0,b-1))-1) and q<=4*r,(c,q,r,b,d)
  raw+=1
print('original rational grouped hyperplanes vs both sharp-form giant count certificates',raw,flush=True)
profiles=[(-6,-6,-3,1,2,4),(-6,-6,-2,2,5,8),(-8,-8,-2,1,2,8,9),(-8,-8,-8,2,3,8,16),(-8,-8,-8,-5,2,4,8),(-6,-6,1,1,2,4)]
maps=0
for c in profiles:
 n=len(c);p=c.count(2);G={i for i,x in enumerate(c) if not x%2 and x< -2*p};X={i for i,x in enumerate(c) if x%2 or x>=4}
 for order in permutations(range(n)):
  if order[0] not in G:continue
  h=top=0;rec=None
  for k,i in enumerate(order):
   h+=c[i]
   if h==2 and h>top:rec=k;break
   top=max(top,h)
  if rec is None:continue
  k=max(k for k in range(rec+1) if order[k] in X);j=order[k];rs=order[:k][::-1];a=2-2*p-c[j];h=0
  assert rs[-1] in G and 0>a-2
  for u in rs:
   h+=c[u];assert h>a-2
  assert a<=h<=a+2*p
  maps+=1
print('labelled genuine giant-first strict record histories reversed at last exceptional mark',maps,flush=True)
maps=0
for c in profiles:
 n=len(c);p=c.count(2);G={i for i,x in enumerate(c) if not x%2 and x< -2*p};X={i for i,x in enumerate(c) if x%2 or x>=4}
 for order in permutations(range(n)):
  if order[0] not in G:continue
  h=0;rec=None;res={0}
  for k,i in enumerate(order):
   res.add(h%2);h+=c[i]
   if h>0 and not h%2:
    if h==2:rec=k
    break
  if rec is None:continue
  k=max(k for k in range(rec+1) if order[k] in X);j=order[k];rs=order[:k][::-1];a=2-2*p-c[j];h=0
  assert rs[-1] in G and (not c[j]%2 or len(res)>=2)
  for u in rs:
   if (h+c[j])%2==0:assert h>=a,(c,order,a,h)
   h+=c[u]
  assert a<=h<=a+2*p and (h+c[j])%2==0
  maps+=1
print('true first-positive-integral histories, fixed residue barrier and fractional mark payment',maps,flush=True)

~~~~~~


<a id="item-3e822682b567"></a>

### astra_max_plane/verify_linear_threshold.py

~~~~~~py
from linear_threshold_decider import decide
from fractions import Fraction as F
from itertools import product,combinations_with_replacement
from math import factorial
from random import Random

def raw(c):
 n=len(c);sn=[F(0)]*(1<<n);v=0
 for k in range(1,len(sn)):
  bit=k&-k;sn[k]=sn[k^bit]+c[bit.bit_length()-1]
  if sn[k]==1:a=k.bit_count();v+=factorial(a-1)*factorial(n-a)
 return F(v,factorial(n))
def check(c):
 w=raw(c);r=len(c)*(1-w)
 for h in [F(0),r,max(0,r-F(1,31)),r+F(1,31)]:
  z=decide(c,h);assert z['near']==(r<=h),(c,r,h,z)
  if 'exact_weight' in z:assert w==F(z['exact_weight'])
  if 'scaled_deficit_lower' in z:assert F(z['scaled_deficit_lower'])<=r
 return 4
ct=0
for n in range(1,8):
 for c in combinations_with_replacement([F(-4),F(-1),F(0),F(1),F(2),F(1,2),F(4,3)],n):
  ct+=check(c)
rs=Random(6447908)
for n in range(7,13):
 for k in range(8):
  ct+=check([rs.choice([F(1),F(-777),F(0),F(10**61+9,10**57+7),F(-10**55+17,10**54+3),F(5,7)]) for _ in range(n)])
print(ct,'standalone threshold decisions including exact boundary and high-bit rationals passed; no auxiliary deficit or height assumptions')

~~~~~~


<a id="item-15874ae4fb3b"></a>

### astra_max_plane/verify_mesoscopic_renewal.py

~~~~~~py
from math import exp,factorial
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement as mm
def calc(types,d,exact=False):
 num=F if exact else float;memo={}
 def row(S,t):
  if S not in memo:memo[S]=[num(1)]
  c=memo[S];M=sum(a*n for a,n in S);q=sum(n for a,n in S)
  while len(c)<=t:
   k=len(c);v=(q-1)*c[-1]
   for i,(a,n) in enumerate(S):
    if a<k:
     T=S[:i]+(((a,n-1),) if n>1 else ())+S[i+1:]
     v-=n*row(T,k-a-1)
   c.append(c[-1]+v/(M-k+2))
  return c[t]
 M=sum(a*n for a,n in types);q=sum(n for a,n in types);p=M-d
 return row(tuple(types),d)*(p+q)/(p+1)
def cube(a,d):
 from math import comb
 p=sum(a)-d;q=len(a);n=p+q;w=F(0)
 for m in range(1<<q):
  k=1+sum(x for i,x in enumerate(a) if m>>i&1);j=k+m.bit_count()
  if k<=p:w+=F(comb(p,k),j*comb(n,j))
 return n*(1-w)
from collections import Counter
z=0
for a in mm(range(1,6),4):
 tp=list(sorted(Counter(a).items()))
 for d in range(sum(a)+1):
  assert calc(tp,d,True)==cube(a,d);z+=1
print('exact recursion versus original grouped cube subsets:',z)
for name,A,q,t,types,truth in [
 ('uniform',A,4*A,t,[(A,4*A)],sum((-1)**j*exp(t-j)*(t-j)**j/factorial(j) for j in range(int(t)+1)))
 for t in [.5,1.,1.5,2.,2.5] for A in [30,100,320]]+[
 ('two scales',A,4*A,t,[(1,2*A),(2*A-1,2*A)],exp(t/2)) for t in [.5,1.,1.5,2.] for A in [30,100,320]]:
 val=calc(types,round(A*t));print(name,A,t,'finite',round(val,7),'limit',round(truth,7))

~~~~~~


<a id="item-1202612c71ac"></a>

### astra_max_plane/verify_multijump_records.py

~~~~~~py
"""Independent exact checks via subset DP/permutation, not the asymptotic proof."""
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement, permutations,combinations,product
from math import factorial,comb
from collections import defaultdict
from decimal import Decimal,localcontext

@cache
def meander(c):
    # Count complete nonpositive paths, by last-step recursion in the RAW labelled walk.
    if not c:return F(1)
    if sum(c)>0:return F(0)
    return sum((meander(c[:i]+c[i+1:]) for i in range(len(c))), F(0))/len(c)

def direct_weight(c):
    n=len(c)
    return sum((F(1,s*comb(n,s)) for s in range(1,n+1) for a in combinations(c,s) if sum(a)==1),F(0))

ncase=nr=0
for n in range(1,10):
    for d in combinations_with_replacement((-4,-2,-1,0,1,2,3,5),n+1):
        if sum(d)!=2:continue
        f=sum((meander(d[:i]+d[i+1:]) for i,x in enumerate(d) if x>=2),F(0))
        assert f+direct_weight(d[:-1])==1,(d,f)
        ncase+=1
print('raw integer chart weight versus marked meanders',ncase,flush=True)

def U(a,B,t):
    p=sum(a)-sum(B)-t
    assert p>=0
    return (p+1)*meander(tuple(sorted(tuple(-x for x in a)+tuple(B)+(1,)*p)))

for k in range(1,5):
    for a in combinations_with_replacement([1,2,3,5],k):
        for r in range(0,4):
            for B in combinations_with_replacement([2,3,4],r):
                for t in range(0,1+sum(a)-sum(B)):
                    p=sum(a)-sum(B)-t
                    if p+k+r>14:continue
                    R=U(a,B,t)
                    if t==0:
                        val=F(1)-sum((U(a,B[:h]+B[h+1:],B[h]-1) for h in range(r)),F(0))/(p+2)
                    else:
                        x=U(a,B,t-1);zneg=sum((U(a[:i]+a[i+1:],B,t-ai-1) for i,ai in enumerate(a) if ai<t),F(0));zpos=sum((U(a,B[:h]+B[h+1:],t-1+B[h]) for h in range(r)),F(0));val=x+((k+r-1)*x-zneg-zpos)/(p+2)
                    assert R==val,(a,B,t,R,val);nr+=1
print('mixed-jump bridge and positive-deficit terminal recurrences',nr,flush=True)

def cycle(w,L,m):
    h=[0]
    for v in w[:-1]:h.append(h[-1]+v)
    classes=defaultdict(list)
    for i,x in enumerate(h):classes[x%L].append(i)
    pay=F(0)
    for ids in classes.values():
        rec=[i for i in ids if all(h[i]>h[k]-(m*L if k>=i else 0) for k in ids)]
        if len(rec)!=m:continue
        den=1
        for k,x in enumerate(rec):
            y=rec[(k+1)%len(rec)]
            arc=h[x:y] if y>x else h[x:]+h[:y]
            den*=len({z%L for z in arc})
        pay+=F(1,den)
    return pay

def part(d,L,m):
    # List ordered-by-least-label partitions into m hit blocks using a subset DP.
    N=len(d)
    h=[0]*(1<<N)
    for s in range(1,len(h)):
        t=s&-s;h[s]=h[s^t]+d[t.bit_length()-1]
    @cache
    def count(mask):
        if not mask:return 1
        t=mask&-mask;s=mask;z=0
        while s:
            if s&t and h[s]==L:z+=factorial(s.bit_count()-1)*count(mask^s)
            s=(s-1)&mask
        return z
    return F(factorial(m-1)*count((1<<N)-1),factorial(N-1))
count=0
for L,m in product((1,2,3),(2,3,4)):
    for n in range(1,6):
        for c in combinations_with_replacement((-1,0,1,2,3),n):
            d=(m*L-sum(c),)+c
            v=part(d,L,m)
            assert (v==1)==(all(x%L==0 and x<=L for x in d)),(d,L,m,v)
            words=set(permutations(c))
            val=sum((cycle((d[0],)+w,L,m) for w in words),F(0))/len(words)
            assert val==v,(d,L,m,val,v)
            count+=1
print('arbitrary-residue multipartition circle identity, value 1 iff all integral steps <=1:',count,flush=True)

# Optional directly computable homogeneous large examples.  The proposal is NOT fitted.
if __name__=='__main__':
    from scipy.special import gammaln as lg
    import numpy as np
    for A in [4,8,16,32,64]:
        q=A*A
        for B in [[A+2,A+2],[A,2*A],[A*A,A*A]]:
            p=A*q+2-sum(B);n=p+q+len(B)-1
            w=0.0
            for ts in product((0,1),repeat=len(B)-1):
                j=np.arange(q+1);u=1+A*j-sum(z*b for z,b in zip(ts,B));k=j+u+sum(ts);v=(u>=0)&(u<=p)&(k>=1);u,j,k=u[v],j[v],k[v]
                logw=(lg(q+1)-lg(j+1)-lg(q-j+1))+(lg(p+1)-lg(u+1)-lg(p-u+1))-(lg(n+1)-lg(k+1)-lg(n-k+1))-np.log(k)
                w+=np.exp(logw).sum()
            print(f'A={A} q={q} B={B} n={n} n(1-w) approx={n*(1-w):.7f}')

~~~~~~


<a id="item-0974fbc76242"></a>

### astra_max_plane/verify_near_decider.py

~~~~~~py
#!/usr/bin/env python3
from near_weight_decider import decide
from fractions import Fraction as F
from collections import Counter
from itertools import combinations_with_replacement
from random import Random
from math import factorial
from sys import argv
def direct(c):
 n=len(c);v=[F(0)]*(1<<n);den=factorial(n);num=0
 for m in range(1,1<<n):
    f=m&-m;v[m]=v[m^f]+c[f.bit_length()-1]
    if v[m]==1:
        j=m.bit_count();num+=factorial(j-1)*factorial(n-j)
 return F(num,den)
def check(x,rs):
 global ct
 w=direct(x);n=len(x)
 for r in rs:
    z=decide(x,r);assert z['near']==(n*(1-w)<=r),(x,w,r,z)
    if 'exact_weight' in z:assert F(z['exact_weight'])==w,(x,w,r,z)
    c[z['certificate']]+=1;ct+=1
ct=0;c=Counter();R=Random(812993)
for n in range(1,7):
 for x in combinations_with_replacement(list(map(F,(-9,-2,-1,0,1,2,8)))+[F(1,2),F(3,2)],n):
  check(x,[F(n*(1-direct(x))),F(n,3),F(1,2)])
for n in range(2,12):
 for i in range(15):
    pool=[F(-10000),F(-2),F(-1),F(0),F(1),F(2),F(10**40+7,10**36+3),F(-10**40+7,10**36+3),F(6,7)]
    x=[R.choice(pool) for j in range(n)];check(x,[2,F(n,2)])
print(f'{ct} decisions including exact-boundary tests passed; certificates:',dict(c))

# Large exact-by-inspection examples for both structural rejection mechanisms.
for P,Q,Z,A,R,cert in [(20,10,20,100,3,'giant-negative-gaps'),(15,18,7,15,3,'descending-record-gaps')]:
 x=[1]*P+[-A]*Q+[0]*Z;v=decide(x,R);assert not v['near'] and v.get('certificate_id')==cert and len(x)*(1-F(P,P+Q))>R,(x,v)
 print('analytic guard witness',len(x),'exact weight',F(P,P+Q),v)

~~~~~~


<a id="item-8c2a9c920628"></a>

### astra_max_plane/verify_near_unit_union.py

~~~~~~py
"""Enumerate ALL low-mass unions, n=4..6, from direct signed subset sums, without Prüfer bounds."""
from itertools import combinations
from functools import lru_cache
from math import comb,lcm
from collections import Counter
import sys
def parts(s,k):
    if k==1: yield(s,);return
    for i in range(s+1):
        for r in parts(s-i,k-1):yield(i,)+r
def verify(n):
    N=n+1
    eps=[k*comb(n,k)for k in range(1,N)]
    W=lcm(*eps);v=[0]+[W//eps[s.bit_count()-1]for s in range(1,1<<n)]
    cap=W+2*W//n; cheap=W+W//n
    @lru_cache(200000)
    def mass(t):
        s=0
        while t:
            i=t&-t;t^=i;s+=v[i.bit_length()-1]
        return s
    idx={}
    stars=0;two=[]
    for p in parts(n-1,N):
        z=[0]*(1<<n)
        for t in range(1,1<<n):
            i=t&-t;z[t]=z[t^i]+1-p[i.bit_length()-1]
        face=sum(1<<t for t in range(1,len(z))if z[t]==1)
        assert mass(face)==W and face not in idx
        idx[face]=p
        k=sum(x>0 for x in p)
        if k==1:stars|=face
        if k==2:two.append(face)
    assert mass(stars)==cheap
    faces=list(idx)
    stack=[0];seen={0};fringe=set();hist=Counter();bounds=[W*12]*(N+2)
    while stack:
        x=stack.pop(); mask=0;count=0;nstar=0
        for j,f in enumerate(faces):
            if f&~x==0:
                count+=1; nstar+=sum(i>0 for i in idx[f])==1
                continue
            y=x|f
            if y not in seen and mass(y)<=cap:
                seen.add(y);stack.append(y)
        w=mass(x);hist[w,count]+=1
        for q in range(2,min(N+1,count)+1):bounds[q]=min(bounds[q],w)
        assert count<=N+1
        if count>=3 and w==cheap:
            assert nstar==count
        if count==N+1:
            assert nstar==N and w==cap
            fringe.add(x)
    assert all(bounds[q]==cheap for q in range(2,N+1)) and bounds[N+1]==cap
    assert fringe=={stars|f for f in two}and len(fringe)==len(two)
    print('n',n,'native unit rows',len(faces),'all low unions',len(seen),'minimum q>=3 uses only stars; q=n+2 extrema',len(fringe),'PASS',flush=True)
if __name__=='__main__':
    for n in map(int,sys.argv[1:]or ['4','5','6']):verify(n)

~~~~~~


<a id="item-847702b0e992"></a>

### astra_max_plane/verify_partition_padding.py

~~~~~~py
from paired_partition_counter import count,fixed_m,padding_coefficients,falling
from verify_paired_multipartition import compositions,partitions,subsetsums
from math import factorial,prod,comb
from random import Random
rng=Random(20261128)
def brute(rows):
    n=len(rows[0]);m=n-sum(rows[0]);V=[subsetsums(R)for R in rows]
    return sum(prod(factorial(S.bit_count()-1)for S in P)for P in partitions(n,m)if all(R[S]==S.bit_count()-1 for R in V for S in P))
k=0
for n in range(2,7):
    for m in range(1,n+1):
        E=n-m;D=list(compositions(E,n))
        for t in [1,2,3,4]:
            for _ in range(2):
                rs=[rng.choice(D)for _ in range(t)]
                v=brute(rs);assert v==count(rs)==fixed_m(rs)
                co=padding_coefficients(rs)
                for j in range(4):
                    assert sum(w*falling(j,i)for i,w in co.items())==count(rs,j)==brute([r+(0,)*j for r in rs])
                k+=1
print(k,'raw 1..4-row inputs, direct partitions vs fixed-m and sparse-port engines; padding at +0,+1,+2,+3 PASS',flush=True)
def triples(X):
    if not X:return 1
    from itertools import combinations
    return sum(triples([x for j,x in enumerate(X) if j not in sel])for u,v in combinations(range(1,len(X)),2)
               if sum(X[j]for j in (0,u,v))==B for sel in ((0,u,v),))
for A in ([2]*6,[4,4,4,4,4,6],[13,14,21,15,16,17],[3,3,3,3,3,3,3,3,3]):
    h=len(A)//3;B=sum(A)//h;E=h*B;n=E+2;D=n-4*h;assert min(A)>B/4 and max(A)<B/2
    p=list(A)+[0]*(h+D);q=[0]*(3*h)+[B]*h+[0]*D
    r=E-3*h;sol=triples(list(A));target=factorial(h)*falling(B,3)**h*sol
    v=padding_coefficients([p,q]).get(r,0);assert v==target
    # Recover from the permitted oracle values alone, using finite differences.
    v=sum((-1)**(r-t)*comb(r,t)*count([p,q],t)for t in range(r+1))//factorial(r)
    assert v==target
    print('3-partition:',A,'B',B,'# unordered labelled triples',sol,'degree test',r,'exact leading coefficient',v,flush=True)

~~~~~~


<a id="item-8e86367418b5"></a>

### astra_max_plane/verify_q13_branches.py

~~~~~~py
"""Direct exact subset weights, independent subset DP for first hitting-time distributions."""
from fractions import Fraction as F
from math import comb
from collections import Counter
from itertools import combinations_with_replacement
from functools import lru_cache
@lru_cache(None)
def bulk(l):
    m=len(l); cnt=Counter(l); items=tuple(cnt); N=tuple(cnt[a] for a in items)
    # Number of surviving orderings of labelled prefixes, collected by unordered type.
    d={N:1}; hit=[F(0)]*(m+1); falling=1
    for j in range(1,m+1):
        e=Counter(); falling*=m-j+1
        for R,v in d.items():
            s=sum(a*(k-i) for a,k,i in zip(items,N,R))
            for i,(a,k) in enumerate(zip(items,R)):
                if not k:continue
                if s+a==1:hit[j]+=F(v*k,falling)
                else:
                    L=list(R);L[i]-=1;e[tuple(L)]+=v*k
        d=e
    return 1-sum(hit),tuple(hit)
def w(c):
    n=len(c);d={(0,0):1}
    for x in c:
        e=Counter(d)
        for (j,h),v in d.items():e[j+1,h+x]+=v
        d=e
    return sum(F(d.get((j,1),0),j*comb(n,j)) for j in range(1,n+1))
Z=(F(-3),F(-1),F(0),F(1),F(2)); frac=(F(-3,2),F(1,3),F(1,2),F(5,2)); tests=Counter()
for n in range(1,8):
  for c in combinations_with_replacement(sorted(Z+frac),n):
    ww=w(c); a=tuple(x for x in c if x.denominator==1 and x<=1);b=n-len(a);t=sum(x.denominator!=1 for x in c)
    if t:
        p,hit=bulk(a);Q=p+sum(v*(1-F(comb(n-j,b),comb(n,b))) for j,v in enumerate(hit) if v)
        assert F(t,2*b)*Q<=1-ww<=Q and t+2*(b-t)<=2*n*(1-ww)
        et=sum(j*v for j,v in enumerate(hit)); assert p+et/n<=Q<=p+b*et/n
        if b==1:assert Q==1-ww;tests['one-exception']+=1
        tests['arbitrary-real-first-defect']+=1
    if not b:
        p=sum(x==1 for x in c);d=-sum(c);nf,hit=bulk(a)
        assert 1-ww==nf
        if d<0:assert 1-ww==0 and sum(j*v for j,v in enumerate(hit))<=F(n,-d)
        else:assert 1-ww>=max(F(1,p+1),F(d,3*n))
        tests['signedbounded']+=1
    if all(x>=0 for x in c):
        z=[x for x in c if x];m=len(z);p=z.count(1);s=sum(x<1 for x in z)
        if m==0:assert ww==0
        else:
            upper=F(p,m)+(F(comb(s,2),2*comb(m,2)) if m>1 else 0)
            assert F(p,m)<=ww<=upper
        tests['nonnegative']+=1
for p in range(1,26):
    c=(1,)*p+(-1,)*p+(F(1,3),); ww=w(c);assert 1-ww==F(4**p,(2*p+1)*comb(2*p,p));tests['bridge']+=1
print('PASS',dict(sorted(tests.items())))

~~~~~~


<a id="item-9f3723e5f1ca"></a>

### astra_max_plane/verify_q13_complete.py

~~~~~~py
'''Independent finite audits for the new multiple-jump case (not a substitute for the asymptotic proof).'''
from itertools import combinations_with_replacement as mm,permutations,combinations,product
from math import comb,factorial
from fractions import Fraction as F
from collections import Counter
def cw(c):
 n=len(c);h=[0]*(1<<n);tot=0
 for s in range(1,1<<n):
  j=s&-s;h[s]=h[s^j]+c[j.bit_length()-1]
  if h[s]==1:k=s.bit_count();tot+=factorial(k-1)*factorial(n-k)
 return F(tot,factorial(n))
def vis(v,D):
 S=set(permutations(v));ct=0
 for ww in S:
  s=0;ct+=1
  for x in ww:
   s+=x
   if s<0:break
   if s<=D:ct+=1
 return F(ct,len(S))
def port_bound(v,D):
 m=len(v);a=[x for x in v if x>0];z=F(1)
 for l in range(1,len(a)+1):
  for aa in combinations(a,l):
   c=[1]+[0]*D
   for x in aa:c=[sum(c[max(0,j-x):j+1]) for j in range(D+1)]
   z+=F(sum(c),comb(m,l))
 return z
V=W=0
for m in range(1,8):
 for v in mm((-1,1,2,4),m):
  for d in [0,1,2,3,5,8]:
   assert vis(v,d)<=port_bound(v,d),(v,d);V+=1
for q in range(1,5):
 for neg in mm((-1,-2,-4),q):
  for e in range(1,4):
   for b in mm((2,3,4),e):
    p=2-sum(neg)-sum(b)
    if not 1<=p or p+q+e>9:continue
    c=(1,)*p+neg+b[:-1];d=sum(b);w=cw(c)
    lo=(1,)*(p+e-1)+neg;baseline=1-cw(lo)
    v=(-1,)*(p+e-2)+tuple(-a for a in neg)
    upper=baseline+(len(b)-1)*(vis(v,d) if len(b)>1 else F(0))/(len(c))
    assert 1-w<=upper,(q,p,b,neg,w,upper);W+=1
print('direct complete ordinary-prefix occupancy/positive forest relaxation',V,'; actual multi-jump failures vs baseline + marked bands:',W,flush=True)
T=0
for m in range(2,8):
 for c in mm((-5,-2,-1,1),m):
  for B in (2,4,7):
   h=m//2;v=[max(-2,x) for x in c];mu=F(sum(v),m);vv=sum((x-mu)**2 for x in v)/m
   cnt=0;em=ez2=el=0
   for x in set(permutations(c)):
    s=sf=L=0
    for k,y in enumerate(x,1):
     s+=y;sf+=max(-2,y);L=k
     if s==1 or s<=1-B or k==h:break
    z=sf-mu*L;em+=z/(m-L);ez2+=z*z;el+=L;cnt+=1
   assert em==0 and ez2<=8*vv*el,(c,B,em,ez2,el);T+=1
print('predictable-stop exact normalized martingale & stopped quadratic-variation cases:',T,flush=True)

~~~~~~


<a id="item-547874d8a567"></a>

### astra_max_plane/verify_queue_birthday.py

~~~~~~py
from math import comb,perm
from fractions import Fraction as F
from itertools import combinations_with_replacement
from collections import Counter
from random import Random
def queue(d):
    n=len(d);size=1<<n;sm=[0]*size;good=[0]*size;good[0]=1;cnt=[1]+[0]*n
    for m in range(1,size):
        u=m&-m;j=m.bit_count();sm[m]=sm[m^u]+d[u.bit_length()-1]
        if sm[m]<j:continue
        s=0;x=m
        while x:a=x&-x;s+=good[m^a];x^=a
        good[m]=s;cnt[j]+=s
    return sum(F(cnt[j],perm(n,j)) for j in range(n))
def water(d):
    n=len(d)
    if sum(d)<=n:return d
    lo=0;hi=n
    while hi-lo>1:
        mi=(lo+hi)//2
        if sum(min(x,mi) for x in d)<n:lo=mi
        else:hi=mi
    e=[min(x,lo) for x in d];r=n-sum(e)
    for i,x in enumerate(d):
        if x>=hi and r:e[i]+=1;r-=1
    assert sum(e)==n;return e
def rr(e):
    n=len(e);s=[1]+[0]*n
    for x in e:
        for j in range(n,0,-1):s[j]+=x*s[j-1]
    a=[F(s[j],comb(n,j)) for j in range(n+1)]
    return a,sum(a[j]*(n-j)/n for j in range(n))
def check(d):
    n=len(d);e=water(d);H=n-sum(e);S=sum(x*(x-1) for x in e);zz=queue(d);a,R=rr(e)
    assert zz>=R
    if e==d:assert zz<=2*R
    for j in range(n+1):
        assert (1-a[j])*n*max(1,n-1)<=j*H*max(1,n-1)+comb(j,2)*S
        for k in range(n-j+1):assert a[j+k]<=a[j]*a[k]
    # lower 8 EZ (1+H+sqrt(S))>=N exactly
    t=n-8*zz*(1+H);assert t<=0 or t*t<=S*(8*zz)**2
    if zz>36:
        v=36*n*n/zz-(1+H)**2-S;assert v>=0 and v*v>=4*(1+H)**2*S
    return int(sum(d)>n)
ct=Counter()
for n in range(1,8):
    for d in combinations_with_replacement([0,1,2,n+1,3*n+1],n):ct[check(d)]+=1
r=Random(6789)
for z in range(320):
    n=r.randint(4,13); d=tuple(r.choice((0,0,0,1,2,3,4,n,n**2)) for i in range(n));ct[check(d)]+=1
for q in range(3,25):
    n=q*q;ee=water([n]*q+[0]*(n-q)); assert ee==[q]*q+[0]*(n-q)
    K=q*q*(q-1);assert sum(i*(i-1) for i in ee)==K
print('PASS uncapped,capped=',[ct[i] for i in range(2)], 'squared-sharp families',22)

~~~~~~


<a id="item-98479d585d12"></a>

### astra_max_plane/verify_queue_paths.py

~~~~~~py
"""Independent labelled permutation, matching and subset tests for (6)-(9)."""
from itertools import permutations,combinations_with_replacement
from collections import Counter
from fractions import Fraction as F
from math import factorial,perm
from functools import lru_cache
def edge_counts(d):
    n=len(d);s=[0]*(n+1);s[0]=1
    for x in d:
        for j in range(n,0,-1):s[j]+=x*s[j-1]
    return [F((n-j)*factorial(j)*s[j], n*perm(n,j)) for j in range(n)]
def z(d):
    a=1; n=len(d)
    for j,x in enumerate(d):
        a+=x-1
        if not a:return j+1
    return n
def weight(c):
    from math import comb
    d={(0,0):1};n=len(c)
    for v in c:
        e=Counter(d)
        for (k,s),a in d.items():e[k+1,s+v]+=a
        d=e
    return sum(F(d.get((i,1),0),i*comb(n,i)) for i in range(1,n+1))
cnt=Counter()
for n in range(1,7):
  perms=list(permutations(range(n)))
  for d in combinations_with_replacement(range(n+1),n):
    if sum(d)>n:continue
    cf=edge_counts(d); expz=F(sum(z([d[i] for i in pi]) for pi in perms),factorial(n))
    assert expz>=sum(cf)
    if n<=5:
     m=sum(d);owner=[i for i,h in enumerate(d) for _ in range(h)];vis=Counter()
     for pi in perms:
        adj=[[] for _ in d]
        for j in range(m):adj[owner[j]].append(pi[j])
        for root in range(n):
            seen={root};q=[(root,0)]
            for v,j in q:
                vis[j]+=1
                for u in adj[v]:
                    if u in seen:
                        assert u==root
                    else:seen.add(u);q.append((u,j+1))
            cnt['rooted-matchings']+=1
     assert [F(vis[j],n*factorial(n)) for j in range(n)]==cf
    cnt['queue-multisets']+=1
for n in range(1,7):
  for c in combinations_with_replacement((-4,-2,-1,0,1,2,3,6),n):
    if sum(c)<1 or max(c)<2:continue
    w=weight(c); charge=F(0)
    for i,a in enumerate(c):
        if a<2: continue
        l=c[:i]+c[i+1:];h=0
        for pi in permutations(l):
            s=0
            for j in range(n):
                if s>0:break
                h+=s>=2-a
                if j<n-1:s+=pi[j]
        charge+=F(h,factorial(n-1))
    assert n*(1-w)==charge
    cnt['integer-bands']+=1
print('PASS',dict(cnt))

~~~~~~
