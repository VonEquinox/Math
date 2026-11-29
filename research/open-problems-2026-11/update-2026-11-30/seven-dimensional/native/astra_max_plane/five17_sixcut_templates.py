"""Recover ALL normalized 5D 17-at-7 true-six-cut systems from the single orbit of quartic excesses (no invariance of the cover assumed). Uses only integer arithmetic. Determine every cut multiplicity by quadratic Fourier and separately check every point for each surviving labeled realization."""
from five17_zero_severe import E,X,pm
from five7_cut_frontier import gen
from itertools import permutations,product
from collections import Counter
from pathlib import Path
import numpy as np,json,sys
A,C,H=gen();jH={tuple(v):i for i,v in enumerate(H)};Y=1-2*X;Z=A@Y;fp=Path(sys.argv[1])if len(sys.argv)>1 else Path('/tmp/five171.json');R=json.loads(fp.read_text());assert len(R)==45;lo,odd,z,df=R[0];pts=odd+[pm[i]for i,n in enumerate(z)for t in range(n)];target=np.full(31,7,dtype=int)+np.bincount(np.array(pts)-1,minlength=31);B0=7-np.sum(Y[np.array(pts)-1],axis=0)+Z[lo];Q=[];OP=[]
for j,x in enumerate(df):
 if not x:continue
 assert x==-1;T=set(range(6))-set(E[j]);vs=[]
 for u in T:vs.append(jH[(1,*[(-1 if i==u else 1)if i in T else 0 for i in range(6)])]);
 Q.append(Z[vs]);OP.append(vs)
assert len(Q)==10;Q=np.array(Q);OP=np.array(OP);pi=np.array(list(product(range(4),repeat=5)));aa=Q[np.arange(5),pi].sum(axis=1);bb=Q[5+np.arange(5),pi].sum(axis=1);cut=[jH[(1,*[int(i in t)for i in range(6)])]for t in E];count=0;gr=Counter();rr=[]
for j,v in enumerate(aa):
 w=B0+v+bb;isok=np.all((w>=0)&(w%16==0),axis=1)
 for p in np.flatnonzero(isok):
  cv=w[p]//16;ind=OP[np.arange(10),np.r_[pi[j],pi[p]]];ids=ind.tolist()+[lo]+np.repeat(cut,cv).tolist();assert sum(cv)==6 and len(ids)==17 and np.array_equal(A[ids].sum(axis=0),target);rr.append([list(map(int,ind)),cv.tolist()]);gr[tuple(sorted((int(c)for c in cv if c),reverse=True))]+=1;count+=1
# All excesses relabel to the first; explicit verification using native folded masks.
def permpts(p):
 def a(x):
  v=sum(1<<p[i]for i in range(6)if x>>i&1);return min(v,63^v)
 return tuple(sorted(a(x)for x in pts))
P={permpts(p)for p in permutations(range(6))};assert P=={tuple(sorted(od+[pm[i]for i,n in enumerate(xx)for _ in range(n)]))for _,od,xx,_ in R};print('45 labelled excess configurations form a single S6 orbit; complete normalized templates per excess',count,'total',45*count,'cut multiplicity partitions',gr,flush=True);Path('/tmp/five17-sixcut-templates.json').write_text(json.dumps(rr,separators=(',',':')))
