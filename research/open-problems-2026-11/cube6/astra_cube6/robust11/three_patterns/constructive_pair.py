from itertools import permutations
from fractions import Fraction as F
from pathlib import Path
import sys,random,itertools as it,json
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import csc_matrix
p=Path(__file__).resolve().parent;rng=np.random.default_rng(742);q=3;V=[s for s in range(1,128)if s.bit_count()<=3];I=np.array([[int(bool(s>>j&1))for j in range(7)]for s in V]);w=np.array([(0,10,2,1)[s.bit_count()]for s in V]);sh=set()
for l in (p.parents[2]/'astra_clifton4/real_orbits6.tsv').read_text().splitlines():
 d,*a,k=map(int,l.split());sh.add((d,tuple(sorted(a+[2*d-sum(a)]))))
rr=[];ii=[]
for d,a in sorted(sh):
 if 60-int(w@(I@a==d))>25:continue
 z=sorted(set(permutations(a)));rr.extend((d,v)for v in z);ii.append(I@np.array(z).T==d)
A=np.hstack(ii).astype('int64');w=60-w@A;marks=[V.index(q)];J=[V.index(min((s^q,127^(s^q)),key=lambda a:a.bit_count())) if s!=q else -1 for s in V];w2=np.array([(0,10,2,1)[s.bit_count()] for s in V]);rrw=np.zeros(63,dtype=np.int64)
for i,j in enumerate(J):
 if j>=0:rrw[j]+=w2[i]
l2=60-rrw@A;nx=len(rr);band=[(d,tuple(sorted(v[:2])),tuple(sorted(v[2:])))for d,v in rr];rat=json.loads((p/'fractional-exact-hole-2.json').read_text());base={(v['rhs'],tuple(sorted(v['coeff'][:2])),tuple(sorted(v['coeff'][2:]))):F(v['total_on_orbit'])*11 for v in rat};N=len(V);ell=V.index(q);Y=np.full(N,11);Y[ell]=0
for mode in ['rational','double','pure','rational-extra','twoanchors','pure']:
 for run in range(5):
  if mode=='rational':js=[i for i,c in enumerate(band)if c in base]
  elif mode=='double':js=[i for i in range(nx)if w[i]==0 and l2[i]==0 and not A[ell,i]]
  elif mode=='pure':js=list(np.flatnonzero(w==0))
  elif mode=='rational-extra':
   strong=set(np.flatnonzero(w==0));extra=rng.choice(list(strong-{i for i,c in enumerate(band)if c in base}),60,replace=False);js=sorted({i for i,c in enumerate(band)if c in base}|set(extra))
  else:js=list(np.flatnonzero((w<=25)&(l2<=25)&~A[ell].astype(bool)))
  n=len(js);X=[*A[:,js],np.ones(n),w[js]+2*A[ell,js]];L=[*Y,27,0];H=[*[6 if k==ell else 27 for k in range(N)],27,25]
  if mode in('rational','double','twoanchors'):H[ell]=0
  rng.shuffle(js) if False else None
  if mode=='rational'and run<=2:
   for b,val in base.items():
    X.append(np.array([int(band[i]==b)for i in js]));L.append(max(0,int(val)-run));H.append(int(val)+1+run)
  X=np.array(X);r=milp(rng.normal(0,1e-6,n),integrality=np.ones(n),bounds=Bounds(0,27),constraints=LinearConstraint(csc_matrix(X),L,H),options={'time_limit':15.});print(mode,run,n,r.status,r.x is not None,flush=True)
  if r.x is None:continue
  x=np.rint(r.x).astype(int);assert np.all(X@x>=L)and np.all(X@x<=H);Z=[rr[j]for i,j in enumerate(js)for k in range(x[i])];assert len(Z)==27;actual=[sum(sum(a[i]for i in range(6)if s>>i&1)==d for d,a in Z)for s in range(64)];assert actual[0]==0 and all(n>=11 for s,n in enumerate(actual)if s not in(0,3));print('NATIVE',actual[3],flush=True);(p/'pair-hole-27-witness.json').write_text(json.dumps(dict(hole=3,rows=Z,hits=actual)));quit()
