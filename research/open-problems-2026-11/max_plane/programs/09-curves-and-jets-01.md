# 曲线、完全交与射流：可复现源码

每个原文件有独立锚点与路径；可用仓库内的 <code>restore.py</code> 生成原生可执行目录。


<a id="item-26b0fced98e9"></a>

### astra_max_plane/guardo_cartesian_rank.py

~~~~~~py
'''Simplified lower certificate: two independent real Cartesian alphabets, using univariate inverse powers. If full rank occurs even on this special locus, the ordinary rank is full on a Zariski-open family of all line grids.''' 
import sys,numpy as np, math,random,time
from five_centered_low_peak import low_peak_full

def run(a,m,p,seed):
 rand=random.Random(seed);U=rand.sample(range(1,p),a-1);V=rand.sample(range(1,p),a-1);h=m-1
 def get(T):
  B=np.zeros((m,a-1),np.int64);B[0,0]=1
  for t in range(1,m):
   f=[1]+[0]*t
   for c in T:
    g=[math.comb(t+i-1,i)*pow(c,i,p)%p for i in range(t+1)]; f=[sum(f[j]*g[i-j] for j in range(i+1))%p for i in range(t+1)]
   for j in range(1,min(a-2,t)+1):B[t,j]=j*pow(t,-1,p)*f[t-j]%p
  return B
 X,Y=get(U),get(V);i0,j0=np.array([(i,n-i) for n in range(h) for i in range(n+1)]).T;A=[]
 for u in range(a-1):
  for v in range(a-1-u):
   if not u+v:continue
   for i in range(u,h-v+1):
    ii=i-i0;jj=h-i-j0;A.append(((ii>=0)*(jj>=0)*X[ii,u]*Y[jj,v]%p).astype(np.uint8))
 A=np.array(A);print('a,m,p,seed,shape,reciprocal axes',a,m,p,seed,A.shape,U,V,flush=True);print('full',low_peak_full(A,p),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))

~~~~~~


<a id="item-74df5780410a"></a>

### astra_max_plane/guardo_cert_input.py

~~~~~~py
import ast,sys,re
s=open(sys.argv[1]).readline();prefix,params=s.split(' (',1);a,m,p,seed=map(int,prefix.split(':')[1].split());t=params[params.index(')')+1:].strip();u,v=t.replace('] [','];;[').split(';;');print(a,m,p);print('\n'.join(f'{x} {y}' for arr in (u,v) for x,y,_ in ast.literal_eval(arr)))

~~~~~~


<a id="item-6b8a80777b6a"></a>

### astra_max_plane/guardo_generic_grid_rank.py

~~~~~~py
'''Exact rank-specialization certificate for Guardo–Van Tuyl Conj.2.5(1) on GENERIC line grids. F_p full column rank for one integer-coefficient line arrangement lifts to Q and to a nonempty Zariski-open family; never infer char-zero deficiency from modular deficiency. One forced row/column factor per line not through removed point is stripped first.''' 
import numpy as np, sys,random,math,itertools,time
from five_centered_low_peak import low_peak_full

def getlines(a,p,seed):
 rnd=random.Random(seed); slopes=rnd.sample(range(1,p),2*a)
 while True:
  L=[(s,rnd.randrange(1,p)) for s in slopes];verts=[]
  for (x,b),(y,c) in itertools.combinations(L,2):
   t=(b-c)*pow(y-x,-1,p)%p;verts.append((t,(x*t+b)%p))
  if len(set(verts))==len(verts):return L

def make(a,m,p,seed=63028,strip=True):
 L=getlines(a,p,seed); D=a*m-1-2*(a-1)*strip
 X=np.array([(i,n-i) for n in range(D+1) for i in range(n+1)],dtype=np.int32);ix,iy=X.T
 C=np.array([[math.comb(v,s)%p if s<=v else 0 for v in range(D+1)] for s in range(m)],dtype=np.int32)
 rows=[]
 for i,(a1,b1) in enumerate(L[:a]):
  for j,(a2,b2) in enumerate(L[a:]):
   if i==j==0:continue
   mu=m-strip*((i!=0)+(j!=0));x=(b1-b2)*pow(a2-a1,-1,p)%p;y=(a1*x+b1)%p
   z=np.arange(D+1); xx=np.array([[(int(C[s,v])*pow(x,v-s,p))%p if v>=s else 0 for v in range(D+1)] for s in range(mu)],dtype=np.int32); yy=np.array([[(int(C[s,v])*pow(y,v-s,p))%p if v>=s else 0 for v in range(D+1)] for s in range(mu)],dtype=np.int32)
   for u in range(mu):
    for v in range(mu-u):rows.append((xx[u,ix]*yy[v,iy]%p).astype(np.uint8))
 A=np.array(rows);print('a,m,D,p,strip,rawshape,lines:',a,m,D,p,strip,A.shape,L,flush=True);return A
if __name__=='__main__':
 a,m,p,seed=map(int,sys.argv[1:5]);strip=(int(sys.argv[5]) if len(sys.argv)>5 else 1);start=time.monotonic(); A=make(a,m,p,seed,strip);v=low_peak_full(A,p);print('full column rank, pivots, time:',v,round(time.monotonic()-start,2),flush=True)

~~~~~~


<a id="item-f21bfbbe5c33"></a>

### astra_max_plane/guardo_irreducible_independent.cpp

~~~~~~cpp
/* Integer-only independent reconstruction for general (not required split) curves
   of Guardo--Van Tuyl 2.5(2). Every homogeneous bivariate inverse coefficient
   is reconstructed by evaluating (s,t)=(z,lambda*z) for lambda=0,...,h and
   ordinary degree-by-degree 1D power series arithmetic, then interpolation.
   Input a m p followed by paired integer coefficients in total-degree order
   2<=n<=a; inside n use x-exponent 0,...,n. Unit Jacobian at the origin. */
#include <cstdio>
#include <vector>
#include <algorithm>
#include <utility>
#include <cassert>
using namespace std;
int main(){int a,m,p;if(scanf("%d%d%d",&a,&m,&p)!=3)return 2;int h=m-1;if(p!=251||h>=p)return 2;
using V=vector<int>;using M=vector<V>;auto mod=[&](long long z){z%=p;return int(z<0?z+p:z);};
int inv[251]={};inv[1]=1;for(int k=2;k<p;k++)inv[k]=p-(p/k*inv[p%k])%p;
vector<pair<int,int>> ex;M id(a+1,V(a+1,-1));V f,g;
for(int d=0;d<=a;d++)for(int u=0;u<=d;u++){int v=d-u;id[u][v]=ex.size();ex.emplace_back(u,v);int A=0,B=0;if(d>=2)assert(scanf("%d%d",&A,&B)==2);f.push_back(A);g.push_back(B);}
int count=ex.size(),K=id[a-2][0]+1,n=m*(m-1)/2;vector<M> vals(K,M(m,V(m)));
for(int l=0;l<=h;l++){M q(count,V(m));q[0][0]=1;
for(int d=1;d<=h;d++){
 long long fx=0,gy=0;for(int t=3;t<count;t++){auto [u,v]=ex[t];int j=u?id[u-1][v]:id[u][v-1],b=u?id[1][0]:id[0][1];long long z=0;
 for(int i=1;i<d;i++)z+=q[j][i]*q[b][d-i];q[t][d]=mod(z);fx+=(long long)f[t]*q[t][d];gy+=(long long)g[t]*q[t][d];}
 q[id[1][0]][d]=mod((d==1)-fx);q[id[0][1]][d]=mod((d==1?l:0)-gy);
}
for(int t=1;t<K;t++)for(int d=1;d<=h;d++)vals[t][d][l]=q[t][d];
}
// Precompute binomial(lambda,k), as polynomials in lambda.
M bases(m,V(m));bases[0][0]=1;
for(int k=1;k<=h;k++)for(int j=0;j<=k;j++)bases[k][j]=mod((j?bases[k-1][j-1]:0)-(k-1)*bases[k-1][j])*inv[k]%p;
for(int t=1;t<K;t++)for(int d=1;d<=h;d++){V z=vals[t][d],co(m);
for(int k=0;k<=d;k++){for(int j=0;j<=k;j++)co[j]=(co[j]+z[0]*bases[k][j])%p;
 for(int j=0;j<d-k;j++)z[j]=mod(z[j+1]-z[j]);}vals[t][d]=co;}
// For all monomials H of degree 1..a-2 and all (i,j) with i+j=h.
vector<vector<unsigned char>> A((K-1)*m,vector<unsigned char>(n));
for(int t=1;t<K;t++)for(int I=0;I<=h;I++){auto &v=A[(t-1)*m+I];int J=h-I;
 for(int e=0;e<h;e++)for(int i=max(0,e-J);i<=min(e,I);i++){int j=e-i;v[e*(e+1)/2+i]=vals[t][h-e][J-j];}}
int rows=A.size();printf("a=%d m=%d dimension=%d x %d; ",a,m,rows,n);fflush(stdout);int rank=0,det=1;
for(int c=0;c<n&&rank<rows;c++){int k=rank;while(k<rows&&!A[k][c])k++;if(k==rows)continue;if(k!=rank){swap(A[k],A[rank]);det=mod(-det);}auto&lead=A[rank];int piv=lead[c];det=det*piv%p;for(int i=rank+1;i<rows;i++)if(A[i][c]){auto &row=A[i];int mul=(p-row[c])*inv[piv]%p;for(int j=c;j<n;j++)row[j]=(row[j]+mul*lead[j])%251;}rank++;}
printf("native exact rank=%d, signed square det=%d mod %d\n",rank,det,p);return rank==n?0:1;}

~~~~~~


<a id="item-ea1dd7b279bb"></a>

### astra_max_plane/guardo_irreducible_input.py

~~~~~~py
"""Deterministic integral ordinary-curve coefficient instance (no deps)."""
import random,sys
a=int(sys.argv[1]); m=a*a-a-1;p=251;R=random.Random(721)
print(a,m,p)
for d in range(2,a+1):
 for i in range(d+1):print(R.randrange(p),R.randrange(p))

~~~~~~


<a id="item-02e2109fa5fc"></a>

### astra_max_plane/guardo_irreducible_pilot.py

~~~~~~py
'''Local-jet finite checks on Conjecture 2.5(2), the DISTINCT generic-square-curve question. A successful full determinant is generic evidence with a rigorous specialization implication; a deficient determinant alone proves nothing. No all-a assertion.''' 
import numpy as np,sys,random,math,time
from scipy.signal import fftconvolve
from five_centered_low_peak import low_peak_full
a,m,p,seed=map(int,sys.argv[1:]);rng=random.Random(seed);Z=np.zeros((m,m),dtype=np.int64);one=Z.copy();one[0,0]=1;s=np.roll(one,1,axis=0);t=np.roll(one,1,axis=1);mask=np.add.outer(np.arange(m),np.arange(m))<m
terms={(u,v):(rng.randrange(p),rng.randrange(p)) for n in range(2,a+1) for u in range(n+1) for v in [n-u]};terms.update({(1,0):(1,0),(0,1):(0,1)})
def mul(x,y):return (np.rint(fftconvolve(x,y,mode='full')[:m,:m]).astype(np.int64)%p)*mask
def inv(x):
 assert x[0,0]==1;g=one;d=1
 while d<m:g=mul(g,(2*one-mul(g,x))%p);d*=2
 return g
def powers(X,Y):
 A=[one];B=[one]
 for i in range(a):A.append(mul(A[-1],X));B.append(mul(B[-1],Y))
 return {(i,j):mul(A[i],B[j]) for i in range(a+1) for j in range(a+1-i)}
def evaluate(X,Y):
 xp=powers(X,Y);F=Z.copy();G=Z.copy();A=Z.copy();B=Z.copy();C=Z.copy();D=Z.copy()
 for (u,v),(f,g) in terms.items():
  F+=f*xp[u,v];G+=g*xp[u,v];
  if u:A+=u*f*xp[u-1,v];C+=u*g*xp[u-1,v]
  if v:B+=v*f*xp[u,v-1];D+=v*g*xp[u,v-1]
 return F%p,G%p,A%p,B%p,C%p,D%p
X=s.copy();Y=t.copy();d=1
while d<m:
 F,G,A,B,C,D=evaluate(X,Y);F=(F-s)%p;G=(G-t)%p;dJ=inv((mul(A,D)-mul(B,C))%p);X=(X-mul(dJ,(mul(D,F)-mul(B,G))%p))%p;Y=(Y-mul(dJ,(mul(A,G)-mul(C,F))%p))%p;d*=2
F,G,*_=evaluate(X,Y);assert np.array_equal(F,s) and np.array_equal(G,t);pw=powers(X,Y);h=m-1;idx,jdx=np.array([(i,w-i) for w in range(h) for i in range(w+1)]).T;M=[]
for u in range(a-1):
 for v in range(a-1-u):
  if not(u+v):continue
  for i in range(m):
   I=i-idx;J=h-i-jdx;ids=(I>=0)&(J>=0);z=np.zeros(len(idx),np.uint8);z[ids]=pw[u,v][I[ids],J[ids]];M.append(z)
M=np.array(M);print('a,m,p,seed,full-curve residue shape=',a,m,p,seed,M.shape,flush=True);print('full square minor',low_peak_full(M,p),flush=True)

~~~~~~


<a id="item-9676cc200ab0"></a>

### astra_max_plane/guardo_residue_independent.cpp

~~~~~~cpp
/* Independent exact public-checkable residue matrix for a split projective grid: native integer Lagrange residue plus an Euler differential recurrence; does NOT compute a compositional inverse or use FFT/block floating arithmetic. Input a m prime (251 or 127), followed by 2(a-1) coefficient pairs. */
#include <cstdio>
#include <vector>
#include <cstdlib>
#include <algorithm>
#include <cstdint>
using namespace std;using V=vector<int>;using P=vector<V>;
template<int mod>int canon(long long n){int t=n%mod;return t<0?t+mod:t;}
template<int mod> void go(int a,int m){int R=2*a-1;auto zero=[&](){return P(R,V(R));};auto one=zero();one[0][0]=1;auto product=[&](const P&f,const P&g){P c=zero();for(int i=0;i<R;i++)for(int j=0;j<R-i;j++)if(f[i][j])for(int k=0;k<R-i;k++)for(int t=0;t<R-i-j-k;t++)if(g[k][t])c[i+k][j+t]=(c[i+k][j+t]+f[i][j]*g[k][t])%mod;return c;};auto euler=[&](P A){for(int i=0;i<R;i++)for(int j=0;j<R-i;j++)A[i][j]=A[i][j]*(i+j)%mod;return A;};P U=one,Vv=one;
for(int i=0;i<2*(a-1);i++){int c,d;scanf("%d%d",&c,&d);P L=one;L[1][0]=c%mod;L[0][1]=d%mod;if(i<a-1)U=product(U,L);else Vv=product(Vv,L);}
auto der=[&](P L,int i,int j){P K=zero();for(int x=i;x<R;x++)for(int y=j;y<R-x;y++)K[x-i][y-j]=L[x][y]*(i?x:y)%mod;return K;};auto mon=[&](P L,int i,int j){P K=zero();for(int x=0;x<R-i;x++)for(int y=0;y<R-i-j-x;y++)K[x+i][y+j]=L[x][y];return K;};auto plus=[&](P A,P B,int s){for(int i=0;i<R;i++)for(int j=0;j<R-i;j++)A[i][j]=canon<mod>(A[i][j]+s*B[i][j]);return A;};
P D=product(U,Vv),A=product(euler(U),Vv),B=product(U,euler(Vv));P J=plus(product(plus(U,mon(der(U,1,0),1,0),1),plus(Vv,mon(der(Vv,0,1),0,1),1)),mon(product(der(U,0,1),der(Vv,1,0)),1,1),-1);
int inv[mod];inv[1]=1;for(int i=2;i<mod;i++)inv[i]=mod-mod/i*inv[mod%i]%mod;vector<pair<int,int>> beta;for(int u=0;u<a-1;u++)for(int v=0;u+v<a-1;v++)if(u+v)beta.push_back({u,v});int h=m-1,n=m*(m-1)/2;vector<vector<unsigned char>> M;auto Rids=vector<vector<int>>(beta.size(),V(h+1,-1));for(int t=0;t<(int)beta.size();t++)for(int I=beta[t].first;I<=h-beta[t].second;I++){Rids[t][I]=M.size();M.emplace_back(n,0);}
for(int ni=0;ni<=h;ni++)for(int nj=0;nj+ni<=h;nj++) {P v(ni+1,V(nj+1));v[0][0]=1;
for(int i=0;i<=ni;i++)for(int j=0;j<=nj;j++)if(i+j){long long z=0;for(int e=0;e<=min(i,R-1);e++)for(int f=0;f<=min(j,R-1-e);f++)if(e+f)z+=(long long)(-(ni+1)*A[e][f]-(nj+1)*B[e][f]-(i+j-e-f)*D[e][f])*v[i-e][j-f];v[i][j]=canon<mod>(z)*inv[i+j]%mod;}
for(int t=0;t<(int)beta.size();t++){auto [u,w]=beta[t];int i=ni-u,j=nj-w;if(i<0||j<0)continue;long long z=0;for(int e=0;e<=min(i,R-1);e++)for(int f=0;f<=min(j,R-1-e);f++)z+=J[e][f]*v[i-e][j-f];int k=z%mod;if(!k)continue;int s=h-ni-nj;if(s<0||s>=h)continue;for(int ii=0;ii<=s;ii++){int id=Rids[t][ii+ni];if(id>=0)M[id][s*(s+1)/2+ii]=k;}}
}
int nr=M.size();printf("a=%d m=%d prime=%d rows=%d cols=%d; ",a,m,mod,nr,n);fflush(stdout);V perm(nr);for(int i=0;i<nr;i++)perm[i]=i;int rank=0,det=1,swaps=0;for(int c=0;c<n &&rank<nr;c++){int at=rank;while(at<nr&&!M[at][c])at++;if(at==nr)continue;if(at!=rank){swap(M[at],M[rank]);swap(perm[at],perm[rank]);swaps++;}int pivot=M[rank][c];det=det*pivot%mod;auto &lead=M[rank];for(int i=rank+1;i<nr;i++)if(M[i][c]) {int mult=(mod-M[i][c])*inv[pivot]%mod;auto &row=M[i];for(int j=c;j<n;j++)row[j]=(row[j]+mult*lead[j])%mod;}rank++;}
// Permutation of ALL rows has 'swaps' inversions modulo 2; report determinant for pivot rows IN THE SELECTED PIVOT ORDER (no sign correction needed in that order, since previous eliminations on candidates are row additions). Re-evaluate filtered rows in precisely that order to reproduce the product.
printf("native rank=%d, pivot-product=%d, swaps=%d",rank,det,swaps);if(rank==n && nr-n<=40){printf("; unused original rows (zero-based):");sort(perm.begin()+rank,perm.end());for(int i=rank;i<nr;i++)printf(" %d",perm[i]);}puts("");}
int main(){int a,m,p; if(scanf("%d%d%d",&a,&m,&p)!=3)return 2;if(p==251)go<251>(a,m);else if(p==127)go<127>(a,m);else return 3; return 0;}

~~~~~~


<a id="item-8a536f48d7e6"></a>

### astra_max_plane/guardo_residue_rank.py

~~~~~~py
'''All original coordinates generic PROJECTIVE two-line families (not two fixed pencils). Converts a degree am-1 separator into residue constraints W*b_x^u*b_y^v of homogeneous degree m-1. The implementation computes the inverse equations directly in the bivariate truncated polynomial ring and then uses modular rank.''' 
import numpy as np,sys,random,math,time
from scipy.signal import fftconvolve
from five_centered_low_peak import low_peak_full
from guardo_generic_grid_rank import getlines

def matrices(a,m,p,seed):
 # Fix the two lines through P to be x=0,y=0, and other lines of forms 1+cx+dy. Enforce no three concurrent including at infinity by checking projective integer determinants modulo p.
 rng=random.Random(seed);det=lambda x,y,z:(x[0]*(y[1]*z[2]-y[2]*z[1])+x[1]*(y[2]*z[0]-y[0]*z[2])+x[2]*(y[0]*z[1]-y[1]*z[0]))%p
 lines=[(1,0,0),(0,1,0)]; slopes=[]
 while len(lines)<2*a:
  c,d=rng.randrange(1,p),rng.randrange(1,p); z=(c,d,1)
  if not all(det(x,y,z) for i,x in enumerate(lines) for y in lines[i+1:]):continue
  if any((x[0]*d-x[1]*c)%p==0 for x in lines):continue
  lines.append(z)
 U=lines[2:a+1];V=lines[a+1:];D=m;mask=np.add.outer(np.arange(m),np.arange(m))<m
 one=np.zeros((m,m),dtype=np.int64);one[0,0]=1;s=np.roll(one,1,axis=0);t=np.roll(one,1,axis=1)
 def mul(x,y):return np.rint(fftconvolve(x,y,mode='full')[:m,:m]).astype(np.int64)%p*mask
 def inv(f):
  assert f[0,0]==1;g=one.copy();v=1
  while v<m:g=mul(g,(2*one-mul(g,f))%p);v*=2
  return g
 def value(L,X,Y):
  q=one.copy();qx=0*one;qy=0*one
  for x,y,z in L:
   f=(one+x*X+y*Y)%p;qx=(mul(qx,f)+x*q)%p;qy=(mul(qy,f)+y*q)%p;q=mul(q,f)
  return q,qx,qy
 X,Y=s.copy(),t.copy();step=1
 while step<m:
  u,ux,uy=value(U,X,Y);v,vx,vy=value(V,X,Y);f=(mul(X,u)-s)%p;g=(mul(Y,v)-t)%p
  A=(u+mul(X,ux))%p;B=mul(X,uy);C=mul(Y,vx);E=(v+mul(Y,vy))%p;dv=inv((mul(A,E)-mul(B,C))%p);
  X=(X-mul(dv,(mul(E,f)-mul(B,g))%p))%p;Y=(Y-mul(dv,(mul(A,g)-mul(C,f))%p))%p;step*=2
 u=value(U,X,Y)[0];v=value(V,X,Y)[0];assert np.array_equal(mul(X,u),s) and np.array_equal(mul(Y,v),t)
 powersX=[one];powersY=[one]
 for j in range(a-2):powersX.append(mul(powersX[-1],X));powersY.append(mul(powersY[-1],Y))
 H=m-1; unknown=np.array([(xx,n-xx) for n in range(H) for xx in range(n+1)]).T;i0,j0=unknown; rows=[]
 for ux in range(a-1):
  for uy in range(a-1-ux):
   if ux+uy==0:continue
   v=mul(powersX[ux],powersY[uy]);
   for i in range(ux,H-uy+1):
    ix=i-i0;iy=H-i-j0;ids=(ix>=0)&(iy>=0);row=np.zeros(len(i0),np.uint8);row[ids]=v[ix[ids],iy[ids]];rows.append(row)
 A=np.array(rows);print('a,m,p,seed,rows,cols, U,V:',a,m,p,seed,A.shape,U,V,flush=True);return A
if __name__=='__main__':
 a,m,p,seed=map(int,sys.argv[1:]); start=time.monotonic();A=matrices(a,m,p,seed);ok,v=low_peak_full(A,p);print('RESIDUE full-pivot',ok,v,'time',round(time.monotonic()-start,2),flush=True)

~~~~~~


<a id="item-12f05b615492"></a>

### astra_max_plane/guardo_short_certificate.cpp

~~~~~~cpp
/* C++17 standalone Guardo–Van Tuyl 7x7/37 certificate, no dependencies.
   Intrinsic mathematical input: the 48-point Cartesian set (S x T)\{(0,0)}, and m=37. Its omitted affine point is not constrained. Native columns of the small Cauchy/Hasse matrix are (ell_x,ell_y) in total-degree then x-exponent order; rows are (u,v,i) in lex order. See GUARDO_VAN_TUYL_COUNTEREXAMPLE_ZH.md for equivalence/necessary condition.
*/
#include <cstdio>
#include <array>
#include <vector>
#include <algorithm>
using namespace std;constexpr int P=251,H=36,K=666; using A=array<int,H+1>;using V=vector<int>;
int inv(int x){int y=1;for(int e=P-2;e;e>>=1,x=x*x%P)if(e&1)y=y*x%P;return y;}
auto inverse_powers(V roots){array<array<int,6>,H+1> out{}; out[0][0]=1;
 for(int t=1;t<=H;t++){A f{};f[0]=1;for(int c:roots){A g{};g[0]=1;for(int n=1;n<=t;n++)g[n]=g[n-1]*(t+n-1)%P*c%P*inv(n)%P;A z{};for(int n=0;n<=t;n++)for(int j=0;j<=n;j++)z[n]=(z[n]+f[j]*g[n-j])%P;f=z;}
 for(int i=1;i<=min<int>(5,t);i++)out[t][i]=i*inv(t)%P*f[t-i]%P;}return out;}
void run(V U,V W,bool coords){if(coords){for(auto &a:U)a=inv(a);for(auto &a:W)a=inv(a);}auto X=inverse_powers(U),Y=inverse_powers(W);using R=array<unsigned char,K>;vector<R>M;M.reserve(670);for(int u=0;u<=5;u++)for(int v=0;u+v<=5;v++)if(u+v)for(int i=u;i<=H-v;i++){R r{};int j=0;for(int s=0;s<H;s++)for(int l=0;l<=s;l++,j++)if(i>=l&&H-i>=s-l)r[j]=X[i-l][u]*Y[H-i-s+l][v]%P;M.push_back(r);}int rank=0,det=1;M.resize(K);for(int j=0;j<K;j++){int i=rank;while(i<K&&!M[i][j])i++;if(i==K)continue;if(i!=rank){swap(M[i],M[rank]);det=P-det;}auto &q=M[rank];int a=q[j];det=det*a%P;for(int i=rank+1;i<K;i++)if(M[i][j]){int c=(P-M[i][j])*inv(a)%P;for(int l=j;l<K;l++)M[i][l]=(M[i][l]+c*q[l])%P;}rank++;}printf("rank of first 666 of 670 residue rows = %d; determinant mod 251 = %d\n",rank,rank==K?det:0);}
int main(){puts("Candidate A: literal integer axes 0,1,2,3,4,5,6 and 0,1,2,3,4,5,7");run({1,2,3,4,5,6},{1,2,3,4,5,7},true);puts("Candidate B: literal integer 0,1,2,3,4,5,6 and 0,1,2,3,5,8,13");run({1,2,3,4,5,6},{1,2,3,5,8,13},true);puts("Candidate C: literal integer 0,1,2,3,4,5,6 and 0,1,2,4,8,16,32");run({1,2,3,4,5,6},{1,2,4,8,16,32},true);puts("Candidate D: reciprocal coordinates listed in proof");run({212,189,110,44,87,49},{179,98,143,44,18,1},false);}

~~~~~~


<a id="item-fbbe09f08d81"></a>

### astra_max_plane/white_full_label_general.py

~~~~~~py
"""Arbitrary number N of projective signs: center all squared labels to mean 1,
and divide the white response by ∏ sqrt(1−4t_i). The remaining Fourier blocks
are indexed by T with |T|≡N−D mod 2 and bound M_j=(D−N+j)/2."""
from itertools import combinations
from math import comb
import numpy as np,random,sys,time
from four_catalan_third import compact_full
from centered_mod_nullity import rank
def shgen(w,C,cur=()):
 if not w:yield cur;return
 for i in range(1+C//w[0]):yield from shgen(w[1:],C-i*w[0],cur+(i,))
def mat(N,k,D,p,ns,per,seed=823549):
 L=k-1;cap=min(L,(D-N)//2) if (N-D)%2==0 else L;assert cap>=0 and p>max(k,N)
 ws=tuple(range(2,N+1));sh=sorted(shgen(ws,cap),key=lambda x:(sum(i*j for i,j in zip(ws,x)),x));sh=np.array(sh,np.int32);wt=sh@np.array(ws,np.int32)
 needs=[]
 for j in range((N-D)%2,N+1,2):
  if not j:continue
  bound=(D-N+j)//2
  for T in combinations(range(N),j):
   m=sum(1<<i for i in T)
   needs += [(m,l) for l in range(max(0,bound+1),L+1)]
 per=per or len(needs);assert 0<per<=len(needs);D0={l:np.where(wt<=l,l-wt,k) for _,l in needs};n=len(wt)
 A=np.empty((ns*per,n),np.uint8);rng=random.Random(seed);choose=random.Random(seed+27)
 co=np.array([1]+[-2*(comb(2*i-2,i-1)//i)%p for i in range(1,k)],np.int32);jr=0
 print('all-label chart N,k,D,cap,p,ns,per/full,size',N,k,D,cap,p,ns,per,len(needs),A.shape,flush=True)
 for step in range(ns):
  v=[rng.randrange(p)for _ in range(N-1)];v.append(-sum(v)%p);e=[1]+[0]*N
  for x in v:
   for j in reversed(range(1,N+1)):e[j]=(e[j]+x*e[j-1])%p
  val=np.ones(n,np.int32)
  for j,x in enumerate(e[2:]):val=val*np.array([pow(x,t,p)for t in range(1+cap//(j+2))],np.int32)[sh[:,j]]%p
  h0=np.zeros(k+1,np.int32);h0[0]=1;H={0:h0};s0=[co*np.array([pow(x,t,p)for t in range(k)],np.int32)%p for x in v]
  def h(s):
   if s not in H:
    b=s&-s;H[s]=np.append(np.convolve(h(s^b)[:k],s0[b.bit_length()-1])[:k]%p,np.int32(0))
   return H[s]
  for m,l in (needs if per==len(needs)else choose.sample(needs,per)):
   A[jr]=val*h(m)[D0[l]]%p;jr+=1
 return A
def run(N,k,D,p,ns,per):
 start=time.monotonic();A=mat(N,k,D,p,ns,per);n=A.shape[1];print('generated',round(time.monotonic()-start,1),flush=True)
 r=rank(A,p);print('N,k,D finite-field rank,cols,upper nullity,time',N,k,D,r,n,n-r,round(time.monotonic()-start,2),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))

~~~~~~
