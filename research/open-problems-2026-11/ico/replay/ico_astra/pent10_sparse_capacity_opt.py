"""Memory-bounded two-stage row/column generation. A heuristic proposer ONLY. Each score actually reported is the rational ratio with exact sparse integer weights and the maximum taken across all source leaves."""
from pathlib import Path
import sys,json,numpy as np
from fractions import Fraction as F
from scipy.optimize import linprog
h=Path(__file__).resolve().parent;D=h/'pent10_fivefour';d='3_5_16_17_18_23_24_25_29';cells=815;raw=Path(sys.argv[1]);A=np.memmap(raw,dtype=np.uint16,mode='r').reshape(-1,cells);W=json.loads((D/'numeric'/(d+'.json')).read_text())['w'];b=np.zeros(cells,dtype=np.int64)
for i,w in W:b[i]=w
J=sorted(set(i for i,w in W));yy=A@b;I=set(np.flatnonzero(yy>=max(yy)).tolist());best=F(0)
for rd in range(320):
 ir=sorted(I);B=A[np.ix_(ir,J)].astype(float)/4096;r=linprog(-np.ones(len(J)),A_ub=B,b_ub=np.ones(len(I)),bounds=(0,1),method='highs-ds',options={'threads':1});assert r.success;rj=np.zeros(cells,dtype=np.int64)
 for i,x in zip(J,r.x):rj[i]=round(1e7*x)
 z=A@rj;q=F(4096*sum(map(int,rj)),int(max(z)))
 if q>best:
  best=q;w=[(int(i),int(rj[i]))for i in np.flatnonzero(rj)];(D/'shared_component'/(d+'_1_sparse_dual.json')).write_text(json.dumps({'w':w,'q':str(q),'max':int(max(z)),'round':rd},separators=(',',':'))+'\n');print('SPLIT_CERT',rd,'width',float(q),'dual',len(J),'active',len(I),'strict?',q>10,flush=True)
 if q>10:break
 x=z.astype(float)/(4096*1e7);f=np.argsort(x)[::-1];add=set(int(i)for i in f[:30]if x[i]>1+1e-7 and i not in I)
 if add:I.update(add);continue
 u=-r.ineqlin.marginals;price=u@A[ir,:].astype(float)/4096;f=np.argsort(price);cand=[int(i)for i in f if i not in J and price[i]<1-1e-7]
 if not cand:print('approximate two-shore LP optimized',float(q),flush=True);break
 J=sorted(set(J)|set(cand[:10]))
