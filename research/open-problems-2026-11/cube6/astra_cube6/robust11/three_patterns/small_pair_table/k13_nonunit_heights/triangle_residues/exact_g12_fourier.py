"""Actual orbit-hyperplane Fourier decode. No infeasibility oracle or floating arithmetic. The only assumption in this file is the explicitly selected sheet group."""
from sym12_decks import *
import numpy as np
from itertools import product
char=[sum(1<<i for i in t)for j in (0,2,4,6)for t in combinations(I,j)];cut=char[1:22];quad=char[22:57];VI=np.array([[sum(r[i]for i in I if m>>i&1)==1 for m in range(128)]for r in R],dtype=np.int16)
mat=np.array([[1-2*((u&m).bit_count()%2)for u in char]for m in range(128)],dtype=np.int16);FV=(VI@mat).astype(np.int32);assert FV.shape==(462,64)
def cfg(orbs,need):
 out=[];zero=np.zeros(64,dtype=np.int32)
 O=[(o,FV[o].sum(axis=0))for o in orbs if len(o)<=need]
 def rec(lo,rem,sel,x):
  if not rem:out.append((tuple(sel),x));return
  for i in range(lo,len(O)):
   o,v=O[i]
   if len(o)<=rem:rec(i,rem-len(o),sel+o,x+v)
 rec(0,need,[],zero);return out
def shadow(H,triples,pairs):
 tar=np.zeros(128,dtype=np.int16)
 for j,T in enumerate(S):
  m=sum(1<<i for i in T);v=8 if T==q else 13+pairs[P0.index(T)]if len(T)==2 else 13+triples[T0.index(T)]if len(T)==3 else 13
  tar[m]=tar[127^m]=v
 return tar,tar@mat
def decode(H,base,drows,F,tar,full,ds,st):
 # F is required residual Y+X exact coefficients from native occupancy.
 d,y,z=ds
 if any(F[57:]):return None
 if F[0]!=48*y+64*z:return None
 st['native six+total']+=1
 v=-F[22:57];yy=v//48
 if (v<0).any()or (v%48).any()or yy.sum()!=y:return None
 st['native four']+=1
 arrays={}
 for o in full[5]:
  if len(o)>y:continue
  j=[quad.index(sum(1<<u for u in I if R[r][u]!=0))for r in o]
  them=tuple(sorted(set(j)));arr=Counter(j);assert len(set(arr.values()))==1
  w0=next(iter(arr.values()))
  if yy[j[0]]>=w0:arrays.setdefault(them,[]).append((o,w0))
 groups=[];visited=set()
 for j,n in enumerate(yy):
  if not n or j in visited:continue
  mask=quad[j];th=tuple(sorted({quad.index(sum(1<<g[u]for u in I if mask>>u&1))for g in H}));assert len({yy[t]for t in th})==1;visited.update(th);options=arrays.get(th,[])
  alt=[]
  def ca(lo,rem,v):
   if not rem:alt.append(v);return
   for i in range(lo,len(options)):
    o,c=options[i]
    if c<=rem:ca(i,rem-c,v+o)
  ca(0,n,[])
  if not alt:return None
  groups.append(alt)
 st['orbit Y support']+=1
 for choices in product(*groups):
  L=[a for G in choices for a in G];assert len(L)==y;R2=F[1:22]-(FV[L,1:22].sum(axis=0)if L else 0);st['Y alternatives']+=1
  if (R2>0).any()or (R2%64).any():continue
  cx=-R2//64
  if cx.sum()!=z:continue
  by={sum((1<<j)for j in I if r[j]==1):i for i,r in enumerate(R)if typ(r)==6};xout=base+drows+tuple(L)+tuple(by[cut[i]]for i,v in enumerate(cx)for n in range(v));assert len(xout)==32 and np.array_equal(VI[list(xout)].sum(axis=0),tar);return list(xout)
 return None
def run(G,par):
 id,P,T,a,b,c,e,Ds=par;C=ro(G);ps=tv(G,2,P);ts=tv(G,3,T);TAR=defaultdict(list)
 for v,w in product(ps,ts):
  tar,mu=shadow(G,w,v);TAR[tuple(mu[57:])].append((tar,mu))
 big={j:cfg(C[j],u)for j,u in enumerate((a,b,c,0,e))if j!=3};rare=Counter();pref=defaultdict(list)
 for A,B,CC,E in product(big[0],big[1],big[2],big[4]):
  D=A[0]+B[0]+CC[0]+E[0];V=A[1]+B[1]+CC[1]+E[1];qv=tuple(V[57:])
  if qv in TAR:pref[qv].append((D,V))
 st=Counter()
 for d in Ds:
  y=27-4*a-3*(b+c)-2*(d+e);z=32-a-b-c-d-e-y
  for row,Dv in cfg(C[3],d):
   assert not np.any(Dv[57:])
   for sig,ls in pref.items():
    for base,v in ls:
     for tar,m in TAR[sig]:
      st['full high']+=1;found=decode(G,base,row,m-v-Dv,tar,C,(d,y,z),st)
      if found is not None:return found,st
 return None,st
if __name__=='__main__':
 for idx1,(g,par)in enumerate(zip(groups,params)):
  found,stats=run([GG[j]for j in g],par);print('COMPLETE',par[0],'order 12 invariant actual groups',len(g),'NO'if found is None else 'YES','counters',dict(stats),flush=True)
  if found is not None:(p/'construct-group12-true.rows').write_text(''.join(' '.join(map(str,R[r]))+'\n'for r in found))

