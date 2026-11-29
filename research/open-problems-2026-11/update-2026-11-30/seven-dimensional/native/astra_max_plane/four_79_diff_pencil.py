"""Exact GF(173) screen on the S5-equivariant contractions of four full real 20/39 generators,
with two derivatives overall. It only tests this finite family, not the full 79/154 real problem."""
import numpy as np,sys,itertools as I
from math import comb,prod
import sympy as sp
from hermite_mixed_exact import build,weights
from five_centered_kernel import tail_kernel
p=173
def gram_el(v,j):
 if j==0:return np.ones(len(v),dtype='int64')
 a=np.zeros(len(v),dtype='int64')
 for T in I.combinations(range(v.shape[1]),j):a+=np.prod(v[:,T],axis=1,dtype='int64')
 return a%p
def eva(P,terms,vs):
 V=np.stack(vs,axis=1)
 o=np.zeros((len(V),2),dtype='int64')
 tables=[]
 for i in range(4):
  q=[np.ones(len(V),dtype='int64')]
  for j in range(max(t[i] for t in terms)):q.append(q[-1]*V[:,i]%p)
  tables.append(q)
 for t,c in zip(terms,P):
  if not np.any(c):continue
  v=tables[0][t[0]].copy()
  for i in range(1,4):v=v*tables[i][t[i]]%p
  o+=v[:,None]*c[None,:]
 return o%p
def zz(val):v=sp.Rational(val);return int(v.p)*pow(int(v.q),-1,p)%p
def main():
 M,sh,Wi,N=build(16,15,29);B=np.array(M.tolist(),dtype=object)%p;B=B.astype('int32');bsh=list(weights([3,2,1,2],14));bw=np.array([sum(d*v for d,v in zip([3,2,1,2],s)) for s in bsh]);K,_,_=tail_kernel(B[bw<14],p);assert K.shape[1]==2
 Ka=np.array(sh)@np.arange(1,5)==16
 BA=B[bw==14].astype('int64')@K%p;SA=np.array(sh)[Ka];SB=np.array(bsh)[bw==14];Acoeff=K[Ka];n=np.array(list(map(zz,N)))
 def J(v,neg):
  h=np.ones(5,dtype='int64');h[-neg:]=-1;s=h.sum();ds=v.sum(axis=1);iv=pow(int(s),-1,p)
  dr=(3*iv*(v-h[None,:]*ds[:,None]*iv))%p;plus=dr[:,:5-neg];minus=dr[:,5-neg:]
  if neg==1:
   x=[2*((-1)**j)*n[j-1]*gram_el(plus,j)%p for j in range(1,5)];g=eva(Acoeff,SA,x)
  else:
   x=[-36*gram_el(plus,3)%p,36*gram_el(plus,2)%p,-36*gram_el(plus,1)%p,-216*gram_el(minus,2)%p];g=eva(BA,SB,x)
  hh=np.ones(len(v),dtype='int64')
  for i,j in I.combinations(range(5),2):
   den=h[i]+h[j]
   hh=hh*((v[:,i]+v[:,j]) if den==0 else den)%p
  return g*hh[:,None]%p
 # exact univariate interpolation differentiation for degree20 at zero
 deg=20;V=np.array([[pow(i,j,p)for j in range(deg+1)] for i in range(deg+1)],dtype='int32')
 Kk,_,_=tail_kernel(np.hstack([V,np.eye(deg+1,dtype='int32')]),p)
 Vinv=(-Kk[:deg+1])%p
 assert np.all((V@Vinv-np.eye(deg+1,dtype='int32'))%p==0)
 def features(v,neg):
  Z=J(v,neg);G=[];D=[];dirs=np.vstack((np.eye(5,dtype='int32'),np.ones(5,dtype='int32')))
  for ed in dirs:
   A=np.stack([J((v+i*ed[None,:])%p,neg) for i in range(deg+1)],axis=0)
   G.append(np.sum(Vinv[1,:,None,None]*A,axis=0)%p)
   D.append((2*np.sum(Vinv[2,:,None,None]*A,axis=0))%p)
  G=np.stack(G,axis=1);D=np.stack(D,axis=1);features=[]
  def fac(a):return np.prod(Z[:,a],axis=1,dtype='int64')%p
  for ai in range(2):
   for other in I.combinations_with_replacement(range(2),3):
    f=fac(other);features.extend([D[:,:5,ai].sum(axis=1)*f%p,D[:,5,ai]*f%p])
  for ai,aj in I.combinations_with_replacement(range(2),2):
   for other in I.combinations_with_replacement(range(2),2):
    f=fac(other);features.extend([(G[:,:5,ai]*G[:,:5,aj]).sum(axis=1)*f%p,G[:,5,ai]*G[:,5,aj]*f%p])
  return np.stack(features,axis=1)
 ran=np.random.default_rng(481946);X=np.vstack([features(ran.integers(p,size=(65,5),dtype='int64'),a) for a in [1,2]]).astype('int32')
 Z,_,_=tail_kernel(X,p);print('two red leading jets: matrix',X.shape,'rank',X.shape[1]-Z.shape[1],'kernel',Z.shape[1],flush=True)
 if not Z.shape[1]:return
 # evaluate the actual homogeneous pencil off the red points and its second contractions at the true white;
 # all normalized points chosen away from S1=0 by evaluating the homogeneous expression instead.
 def full(u):
  e=[gram_el(u,j) for j in range(6)];S=e[1]
  Q=[e[j]*(-3)**j%p for j in range(6)];X=[]
  for j in range(1,5):
   l=4-j;d=j+1
   X.append(sum(comb(5-v,l)*Q[v]*np.array([pow(int(t),d-v,p) for t in S])%p for v in range(d+1))%p*n[j-1]%p)
  R=np.zeros((len(u),2),dtype='int64')
  for a,c in zip(sh,K):
   deg=sum(i*v for i,v in zip([2,3,4,5],a));v=np.array([pow(int(x),29-deg,p) for x in S],dtype='int64')
   for i,t in enumerate(a):v=v*np.array([pow(int(x),int(t),p)for x in X[i]],dtype='int64')%p
   R+=v[:,None]*c[None,:]
  H=np.ones(len(u),dtype='int64')
  for i,g in I.combinations(range(5),2):H=H*(u[:,i]+u[:,g])%p
  return R%p*H[:,None]%p
 J0=J; J=lambda u,q:full(u);deg=39
 V=np.array([[pow(i,j,p)for j in range(deg+1)] for i in range(deg+1)],dtype='int32');H,_,_=tail_kernel(np.hstack([V,np.eye(deg+1,dtype='int32')]),p);Vinv=(-H[:deg+1])%p
 R=features(np.ones((1,5),dtype='int64'),0)
 print('retained nonzero white contractions?',bool(np.any(R.astype('int64')@Z%p)),'white rank test mod173',flush=True)
if __name__=='__main__':main()
