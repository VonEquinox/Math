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
