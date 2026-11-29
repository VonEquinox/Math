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
