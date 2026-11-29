"""Exact additive charges for a model missed by the individual-cell LP. Uses the complete native X values for mandatory two-label demands of incompatible positive cell pairs. The ninth projected profile is identically zero on the ten fixed rows, but it may freely supply nonfixed rows."""
from native_graph_k5_cal2_fastweights import *
from scipy.sparse import bmat,csc_matrix,csr_matrix,hstack,vstack
from scipy.optimize import linprog
import numpy as np
z=t/'cal2';n0,m0,graph,lim=json.load((z/'leftDirectCases.json').open())[0];assert not(lim[-1][0]&sum(1<<j for j in fixed));A=[];B=[];counts=[];Hown=bitmem(hinge)
for ar,bc,ar0,bc0 in lim:
 cs={bc};ii=[i for i in range(24)if ar>>i&1]
 for i in ii:cs.update({SS[i]&v for v in cs})
 pp=[]
 for y in cs:
  if not y or bc0&~y:continue
  aa=sum(1<<i for i in ii if not y&~SS[i]);
  if aa and not ar0&~aa:pp.append((aa,y))
 counts.append(len(pp));A.extend(r for r,s in pp);B.extend(s for r,s in pp)
A=np.array(A,dtype=np.int64);B=np.array(B,dtype=np.int64);N=len(A);n=len(C0);X=np.array([((A>>i)&(B>>j)&1).astype(np.uint8)for i,j in C0]);rows=[];D=[];terms=[]
for e,q in enumerate(C0):
 v=1-Hown[e].bit_count()
 if v>0:rows.append(X[e]);D.append(v);terms.append(q)
for f in fixed:rows.append((A>>f&1).astype(np.uint8));D.append(2);terms.append((-1,f))
L=np.repeat(np.arange(9),counts);T0=csr_matrix((np.ones(N),(L,np.arange(N))),shape=(9,N));Y=[(a,b,2-(Hown[a]|Hown[b]).bit_count())for a,b in P2 if (Hown[a]|Hown[b]).bit_count()<2];seen=set()
for step in range(20):
 M=csr_matrix(np.array(rows,dtype=np.int8));T=bmat([[-M,None],[T0,csr_matrix(-np.ones((9,1)))]],format='csc');res=linprog(np.r_[np.zeros(N),1.],A_ub=T,b_ub=np.r_[-np.array(D),np.zeros(9)],bounds=(0,None),method='highs');assert res.success;wt=np.rint(-res.ineqlin.marginals[:len(D)]*1e6).astype(np.int64);load=M.T@wt;off=np.cumsum([0]+counts);cc=[int(load[a:b].max())for a,b in zip(off,off[1:])];tt=int(np.array(D)@wt);print('last zero-direct pair relaxation',step,res.fun,'exact',tt,sum(cc),flush=True)
 if tt>sum(cc):
  w=[(int(o),d,e)for o,d,e in zip(wt,D,terms)if o];(z/'leftZeroDirectPairs.json').write_text(json.dumps({'w':w,'caps':cc,'counts':counts,'total':tt,'lim':lim},separators=(',',':')));break
 active=np.flatnonzero(res.x[:N]>1e-8);w=res.x[active];M0=X[:,active].astype(np.float64);P=M0@w;K=(M0*w)@M0.T;bad=[]
 for a,b,d in Y:
  if(a,b)in seen:continue
  v=P[a]+P[b]-K[a,b]
  if v<d-1e-7:bad.append((v/d,a,b,d))
 if not bad:print('OPEN all native incompatible pair quotas fractionally feasible',flush=True);break
 for v,a,b,d in sorted(bad)[:90]:rows.append(X[a]|X[b]);D.append(d);terms.append((*C0[a],*C0[b]));seen.add((a,b))
