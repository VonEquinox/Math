"""Conservative joint value/capacity audit on the entire 12×30 actual
coefficient matrix. Different long labels have different independently
maximal admissible block prices, derived from mandatory raw grid entries.
Integer resource weights are verified over Q(phi) after any LP proposal."""
from t10_44_global_coverage import *
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from fractions import Fraction as F
from math import sqrt
E=tuple((a,j)for a in range(12)for j in range(30)if SS[j]>>a&1);assert len(E)==120
pa=[(1,0),(-1,1),(2,-1)]
phi=(1+sqrt(5))/2
def diag(r):return tuple(i for i in range(12)if r>>i&1)
RI=[tuple((n,0)for n in Y[i])for i in ID]
@lru_cache(None)
def frame(v):
 m=types(v)
 if not m:return [O]*120
 I=diag(m)
 p,T=ref(list(zip(*(RI[k]for k in I),v)))
 assert len(p)==len(I)
 c={i:T[t][-1]for t,i in enumerate(I)}
 x=[(1,0),(0,1)]
 J={}
 for j,s in enumerate(SS):
  if m&s!=m:continue
  t=[div(x[X[j][i]],c[i])for i in I]
  u=t[0]
  for w in t[1:]:
   if sign(sub(w,u))<0:u=w
  for i in I:J[i,j]=div(mul(u,c[i]),x[X[j][i]])
 return tuple(J.get(cell,O)for cell in E)
@lru_cache(None)
def get_ty(m):
 I=diag(m);J=[j for j,s in enumerate(SS)if m&s==m];res=set()
 for k in range(1<<len(I)):
  r={i:k>>a&1 for a,i in enumerate(I)}
  f={j:min(X[j][i]-n for i,n in r.items())for j in J}
  res.add(tuple(pa[X[j][i]-r[i]-f[j]] if i in r and j in f else O for i,j in E))
 return res
@lru_cache(None)
def candidate(q,mandatory):
 T=set()
 for m in range(1,4096):
  if not any(m&s==m for s in SS)or MINV[m]&mandatory!=mandatory or not sigok(q,m):continue
  T|=get_ty(m)
 return T or {(O,)*120}
def fv(s):return float(s[0])+float(s[1])*phi
def addrs(R):return tuple((sum(w[i][0]for w in R),sum(w[i][1]for w in R))for i in range(120))
def dotr(u,w):return(sum(a[0]*n for a,n in zip(u,w)if n),sum(a[1]*n for a,n in zip(u,w)if n))
def maxr(Q,w):
 m=O
 for u in Q:
  d=dotr(u,w)
  if sign(sub(d,m))>0:m=d
 return m
@lru_cache(None)
def shp(E0,V,b,fs,for1,pack):
 X=[V[k]for k in fs if k!=b];j,=sc(for1); k,x=pack[0]
 return tuple(X+[V[E0[j][int(x==23)]]])
def main(limit=9999):
 data0=json.loads((P/'t10_44_physical_residual_cases.json').read_text())
 phase={(ig,b,a,q,j):(F0,F1,Z)for ig,b,a,q,j,F0,F1,Z in data0}
 data=json.loads((P/'t10_44_exterior_coverage_open.json').read_text())
 done=[];H=Counter()
 # Global signature reversal doesn't alter allowed shapes.
 seen=set()
 for ig,b,a,q,j,si,k in data:
  si=tuple(si);si=min(si,tuple(-x for x in si));key=(ig,b,a,q,j,si,k)
  if key in seen:continue
  seen.add(key)
  if len(seen)>limit:break
  a0,b0,Z=phase[ig,b,a,q,j];assert len(a0)==len(b0)==1
  E0=tuple(map(tuple,g[ig][0]));V=D[E0,tuple(Z)]
  f,x,u=a0[0];c,y,v=b0[0]
  u=tuple(map(tuple,u));v=tuple(map(tuple,v))
  ff=shp(E0,V,b,tuple(f),a^x,u);gg=shp(E0,V,b,tuple(c),q^y,v)
  t0,L0=recipe(E0,V,b,tuple(f),a^x,u);t1,L1=recipe(E0,V,b,tuple(c),q^y,v)
  known=addrs([frame(w)for w in ff+gg+(V[b],)])
  rest=[candidate(si,s0|s1)for i,s0 in enumerate(L0)for l,s1 in enumerate(L1)if ((i>=2)^(l>=2))==k]
  assert len(rest)==8
  ct=[tuple((int(j==l),0)for i,l in E)]
  if b in E0[j]:
   ix,u=E0[j];ct.append(frame(V[ix if u==b else u]))
  rest.append(ct)
  mat=[]
  for ig0,Y in enumerate(rest):
   for s in Y:
    V0=[fv(z)for z in s]+[0.]*len(rest);V0[120+ig0]=-1
    mat.append(V0)
  C0=[fv(x)for x in known]+[1.]*len(rest)
  eq=[1.]*120+[0.]*len(rest)
  result=linprog(C0,A_ub=csr_matrix(mat),b_ub=np.zeros(len(mat)),A_eq=[eq],b_eq=[1.],bounds=(0,None),method='highs')
  assert result.success
  if result.fun<1-1e-7:
   w=list(map(int,np.rint(result.x[:120]*1e8)))
   d=dotr(known,w)
   for Y in rest:d=add(d,maxr(Y,w))
   assert min(w)>=0 and sign(sub((sum(w),0),d))>0
   done.append([key,w,[str(x)for x in d]])
   H['exact exclusions']+=1
  else:
   H['open']+=1
   if H['open']<=6:print('first',key,M0 if False else result.fun,[len(y)for y in rest],flush=True)
  if len(seen)%20==0:print(len(seen),dict(H),flush=True)
 print('charge all actual foreground and eight long profiles',len(seen),dict(H),flush=True)
 (P/f't10_44_joint_price_{limit}.json').write_text(json.dumps(done,separators=(',',':'))+'\n')
if __name__=='__main__':main(int(sys.argv[1]) if len(sys.argv)>1 else 9999)
