from pathlib import Path
from collections import Counter,defaultdict
import numpy as np,sympy as sp,itertools as it, sys
from sympy.matrices.normalforms import hermite_normal_form
p=Path(__file__).resolve().parent;V=[s for s in range(64)if s not in(0,3)];x=np.array([[(s>>i)&1 for i in range(6)]for s in range(64)]);w=lambda s:(0,10,2,1)[min(s.bit_count(),7-s.bit_count())];u=np.array([w(s)for s in range(64)]);v=np.array([w(s^3)for s in range(64)]);ss=set()
for row in(p.parents[2]/'astra_clifton4/real_orbits6.tsv').read_text().splitlines():
 d,*c,m=map(int,row.split());ss.add((d,tuple(sorted(c+[2*d-sum(c)]))))
assert len(ss)==243;rows=[];inc=[];loss=[]
for d,c in sorted(ss):
 if 60-u@(x@c[:6]==d)>25:continue
 for a in sorted(set(it.permutations(c))):
  mask=(x@a[:6]==d).astype(int);l,m=60-u@mask,60-v@mask
  if mask[3] or max(l,m)>25:continue
  rows.append((d,a));inc.append(mask[V]);loss.append((l,m))
D=np.array(inc,dtype=int).T;idl=[i for i,l in enumerate(loss)if l==(0,0)];M=sp.Matrix(D[:,idl].tolist());H=hermite_normal_form(M);ids=list(H.T.rref()[1]);om=[i for i in range(62)if i not in ids];C=H[ids,:].inv();K=np.array(60*C,dtype=int);R=np.array(H*C,dtype=int);MD=D[ids,:][:,idl];assert len(om)==2
def nul(X,p):
 A=X.T.copy()%p;i=0;PC=[]
 for j in range(A.shape[1]):
  h=next((k for k in range(i,len(A))if A[k,j]),None)
  if h is None:continue
  A[[h,i]]=A[[i,h]];A[i]=A[i]*pow(int(A[i,j]),-1,p)%p;y=A[:,j].copy();y[i]=0;A=(A-y[:,None]*A[i])%p;PC.append(j);i+=1
 FC=[j for j in range(A.shape[1])if j not in PC];T=np.zeros((len(FC),A.shape[1]),dtype=int)
 for n,j in enumerate(FC):T[n,j]=1;T[n,PC]=-A[:len(PC),j]%p
 assert not np.any(T@X%p);return T
B2,B3,B5=[nul(MD,k)for k in(2,3,5)];assert (len(B2),len(B3),len(B5))==(16,1,6)
F4=next(a for a in K if np.any(a%2));assert not np.any(F4@MD%4)
G=[tuple(list(a)+list(b))for a in it.permutations(range(2))for b in it.permutations(range(2,7))];index={t:i for i,t in enumerate(rows)};pm=[[index[d,tuple(c[j]for j in g)]for d,c in rows]for g in G]
def signature(y):
 yy=y[ids];e2=B2@yy%2;e5=B5@yy%5;t2=sum(int(x)<<j for j,x in enumerate(e2));t5=sum(int(x)<<(4*j)for j,x in enumerate(e5));u3=int((B3@yy)[0]%3);u4=int(F4@yy%4);free=R[om]@yy-y[om];return tuple(map(int,(t2,t5,(4*u3+9*u4)%12,*free)))
eye=np.eye(62,dtype=int);A,B=[],[];bins=defaultdict(list)
for j,s in enumerate(V):bins[w(s),w(s^3)].append(j)
for a in bins.values():A+=a[::2];B+=a[1::2]
target=[];Qlab=[];qt='bil'if len(sys.argv)<2 else sys.argv[1];assert qt in('bil','uni','biuni')
if qt=='bil':
 for i,(l,m)in enumerate(loss):
  if l and m and all(perm[i]>=i for perm in pm):target.append([i])
elif qt=='uni':
 for i,(l,m)in enumerate(loss):
  if (l==0)!=(m==0)and all(perm[i]>=i for perm in pm):target.append([i])
else:
 for i,(l0,m0)in enumerate(loss):
  if not l0 or m0:continue
  if not all(perm[i]>=i for perm in pm):continue
  st=[g for g in pm if g[i]==i]
  for j,(l1,m1)in enumerate(loss):
   if not m1 or l1 or not all(g[j]>=j for g in st):continue
   target.append([i,j])
fn=p/f'pair-mitm-{qt}.in'
with fn.open('w')as f:
 print(len(A),len(B),len(target),file=f)
 for i in A+B:print(V[i],w(V[i]),w(V[i]^3),*signature(eye[i]),file=f)
 for k,t in enumerate(target):
  a=25-sum(loss[i][0]for i in t);b=25-sum(loss[i][1]for i in t);Y=D[:,t].sum(axis=1)-11*np.ones(62,dtype=int);print(k,a,b,*signature(Y),file=f);Qlab.append((k,a,b,[(i,rows[i])for i in t]))
(p/f'pair-mitm-{qt}-targets.txt').write_text('\n'.join(map(str,Qlab))+'\n')
print('S2xS5 fixed multisets',qt,len(target),Counter((a,b)for k,a,b,t in Qlab),'lattice coordinates F2^16 x F5^6 x Z12 and 2 free equations; signed exact index',2**16*5**6*12//2,flush=True)
