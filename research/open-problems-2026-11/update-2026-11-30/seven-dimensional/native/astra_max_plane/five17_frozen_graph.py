"""Native necessary resource LP/IP for a prescribed six-label cut multigraph; all normalized noncut sheets, including wedges. Successful solutions are validated by original integer equations; no unsuccessful solver status used in a proof."""
from five7_cut_frontier import gen
import numpy as np,sys,json,os
from pathlib import Path
from itertools import permutations,combinations
from collections import Counter
from functools import cache
P=Path(__file__).parent
def graph(cg,sec):
 from scipy.optimize import milp,Bounds,LinearConstraint
 A,C,H=gen();I=[int(i)for i in np.flatnonzero(C==0)];K={v:i for i,v in enumerate(H)};J=[K[(1,*[int(i in e) for i in range(6)])]for e in cg];shape=Counter(cg);L=[p for p in permutations(range(6))if Counter(tuple(sorted((p[i],p[j])))for i,j in cg)==shape];target=7-A[J].sum(axis=0);N=17-len(cg);ident=tuple(range(6));G=[set(L)];
 for p in L:
  o={ident};q=p
  while q not in o:o.add(q);q=tuple(q[j]for j in p)
  if o not in G:G.append(o)
 freq=len(cg);D=4*freq-13;ilev=np.array([min(s.bit_count(),6-s.bit_count())for s in range(1,32)]);map0={k:j for j,k in enumerate(sorted(set(shape)))};S=[]
 # Harmonic power weighted root bounds, single fold 4D: 3m+c>=55; pair disjoint/adjacent fold 3D: 3m+c>=50; etc. Direct native masks in the selected 31 basis.
 from seven19_partition_constraints import allfold
 from functools import lru_cache
 blk=[1];Fs=[]
 def rec(j):
  if j==6:
   d=len(blk)-1
   if not 1<=d<=4:return
   fold=sum(1<<(s-1)for s in range(1,32)if all((s&m)in(0,m)for m in blk));intr=sum(any(m>>i&1 and m>>j&1 for m in blk)for i,j in cg);lf=[0,7,11,13,15][d];aa,bb={1:(1,7),2:(1,21),3:(3,50),4:(3,55)}[d];Fs.append((fold,len(blk),17-lf-intr,bb-aa*(17-intr)-(len(cg)-intr),aa));return
  for k in range(len(blk)):blk[k]|=1<<j;rec(j+1);blk[k]^=1<<j
  blk.append(1<<j);rec(j+1);blk.pop()
 rec(1);native=np.array([sum(1<<int(h)for h in np.flatnonzero(A[i]))for i in I],dtype=np.uint64);rr=[];rb=[]
 for m,b,nb,rv,aa in Fs:
  z=np.bitwise_count(native&np.uint64(m));emp=z==0;nn=z==1<<(b-2);rr.extend([-emp.astype(np.int16),nn.astype(np.int16)-aa*emp]);rb.extend([-nb,rv]);
 # All 31 native demands plus complete direct fold-induced costs.
 F=np.c_[A[I],-((A[I].sum(axis=1)<12).astype(int)),np.stack(rr,axis=1)];D0=np.r_[target,-min(2*len(cg)-10,3*len(cg)-17),rb];F=F.astype(np.int16);good=np.ones(len(I),dtype=bool)
 for j in range(len(D0)):
  best=F[:,j].max();good&=F[:,j]+(N-1)*best>=D0[j]
 I=np.asarray(I)[good];F=F[good];S0={v:j for j,v in enumerate(I)}
 for aut in sorted(G,key=lambda g:-len(g)):
  rem=set(I);O=[];FV=[]
  while rem:
   k=min(rem);d,*v=H[k];o={K[(d,*[v[i]for i in p])]for p in aut};rem-=o
   if not o<=S0.keys():continue
   O.append(list(o));FV.append(F[[S0[i]for i in o]].sum(axis=0))
  aa=np.array(FV).T;sz=np.array([len(o)for o in O]);U=N//sz;# Drop always-satisfied rows and equal twinned constraints for exact IP suggestion.
  rhs=D0;keep=N*aa.min(axis=1).astype(int)<rhs*sz.max();a=aa[keep];k=rhs[keep];a=np.vstack([a,sz]);lo=np.r_[k,N];hi=np.r_[[np.inf]*len(k),N];z=milp(np.zeros(len(O)),integrality=np.ones(len(O)),bounds=Bounds(0,U),constraints=LinearConstraint(a,lo,hi),options={'threads':1,'time_limit':sec});
  if z.x is not None:
   v=np.rint(z.x).astype(int);ids=J+[k for o,n in zip(O,v)for _ in range(n)for k in o];assert len(ids)==17 and min(A[ids].sum(axis=0))>=7;rec=[H[i]for i in ids];nm='-'.join(''.join(map(str,e))for e in cg);(P/'certificate_examples'/('five17_C6_'+nm+'.json')).write_text(json.dumps(rec,separators=(',',':'))+'\n');print('NATIVE YES',nm,len(cg),len(aut),flush=True);return True
 return False
if __name__=='__main__':
 cy=[tuple(sorted((i,(i+1)%6))) for i in range(6)];c=int(sys.argv[1]);sec=float(sys.argv[2]);E=list(combinations(range(6),2));per=[p for p in permutations(range(6))if{tuple(sorted((p[i],p[j])))for i,j in cy}==set(cy)];from itertools import combinations_with_replacement as mr
 T=set()
 for gg in mr(E,c-6):
  w=tuple(sorted(min(tuple(sorted(tuple(sorted((p[i],p[j])))for i,j in gg))for p in per)));T.add(w)
 for a in sorted(T):
  print('begin',a,flush=True)
  if graph(cy+list(a),sec):break
