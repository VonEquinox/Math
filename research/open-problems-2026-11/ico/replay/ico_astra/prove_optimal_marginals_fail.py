"""Strong separation versus the best possible independent single-cell marginal supremum of each factor face, not just a row-ratio formula. Every marginal contribution used in the primal has an explicitly supplied common integer height satisfying ALL exact Γ equalities, positive on the entire declared row face, and a realizable scalar on its column. Different cells are allowed to choose different heights only in this explicitly stated relaxation."""
from verify_original_joint_separation import *
from functools import reduce
import gzip
def readp(m):
 Q=D/'shared';cands=sorted(Q.glob(f'{m}_exact_primal1_*.json'));return min((json.load(f.open())for f in cands),key=lambda z:F(z['q']))
def make(m):
 import numpy as np
 from scipy.optimize import linprog
 L,R=rr(m);Y=readp(m);assert F(Y['q'])<11;ss=np.array([[fl(x)for x in a]for a in SS]);Q=D/'shared';ids={v:i for i,v in enumerate(E)};glo={};rows=[]
 for fid,mass in Y['y']:
  r,c=R[fid];C=[a for s,a in L if not(s&~r)];base=list(map(sum,zip(*C)));ir=[i for i in range(32)if r>>i&1];MC=np.asarray(C,dtype=int);ar=MC[:,ir].astype(float);wm=[]
  for j in range(30):
   if not(c>>j&1):continue
   for ii,i in enumerate(ir):
    o=linprog(-ar[:,ii],A_ub=ar.T,b_ub=ss[ir,j],bounds=(0,None),method='highs-ds',options={'threads':1});assert o.success;co=np.rint(np.maximum(o.x,0)*10**8).astype(np.int64);a=co@MC;u=tuple((1<<20)*int(v)+p for v,p in zip(a,base));g0=reduce(math.gcd,u);u=tuple(x//g0 for x in u);idx=glo.setdefault(u,len(glo));wm.append([ids[i,j],idx])
  rows.append((fid,mass,wm))
 with gzip.open(Q/f'{m}_achievable_marginals.json.gz','wt',compresslevel=7)as f:json.dump(dict(d=m,heights=list(glo),rows=rows),f,separators=(',',':'))
 print('Produced exact numeric input; still requires independent verification',m,len(rows),len(glo),sum(len(w)for _,_,w in rows),flush=True)
def audit(m):
 Q=D/'shared';X=json.load(gzip.open(Q/f'{m}_achievable_marginals.json.gz','rt'));Z=json.load((Q/f'{m}.json').open())['1'];L,R=rr(m);AH=[a for j,a in enumerate(A)if not(m>>j&1)];H=X['heights'];assert len({tuple(v)for v in H})==len(H)and all(len(u)==32 and min(u)>=0 and reduce(math.gcd,u)==1 and all(sum(x*y for x,y in zip(u,a))==0 for a in AH)for u in H)
 mass=0;cover=[0]*len(E);seen=set();count=0;Q0=1<<20
 for fi,y,used in X['rows']:
  assert fi not in seen and y>0;seen.add(fi);mass+=y;r,c=R[fi];assert c.bit_count()>=2 and r.bit_count()>=2
  Efr=set()
  for k,s in used:
   i,j=E[k];assert 0<=s<len(H)and k not in Efr;Efr.add(k);u=H[s];assert r==sum(1<<k for k,t in enumerate(u)if t>0)and c>>j&1 and r>>i&1;count+=1
   # scalar v_j=min_l S[l,j]/u_l; the resulting achievable (not bounded from above!) relative contribution in cell i,j is min_l (u_i/u_l)(S[l,j]/S[i,j]).
   # All other old columns in c may be given arbitrarily small positive scalars; every row in r has positive native slack on every such column.
   val=min([Q0]+[floorcap(i,l,j,u[i],x)for l,x in enumerate(u)if x]);cover[k]+=y*val
  assert len(Efr)==r.bit_count()*c.bit_count()
 pr=F(Q0*mass,min(cover));assert pr<11
 W=[(*E[i],w)for i,w in Z['w']];tree={}
 for ln in(Q/f'{m}_d1.tree').open():
  t,f,n,*other=ln.split();key=int(f),int(n);assert key not in tree and t in('C','L')and(len(other)==4 if t=='C'else not other);tree[key]=tuple(map(int,other))
 seen=set();mx=0;leaves=0
 def go(fid,n,C,r,c):
  nonlocal leaves,mx
  key=fid,n;assert key in tree and key not in seen;seen.add(key)
  if not tree[key]:leaves+=1;mx=max(mx,sum(w*v for w,v in weights(C,r,c,W)));return
  P,M=cuts(C,*tree[key]);go(fid,2*n,P,r,c);go(fid,2*n+1,M,r,c)
 for f,(r,c)in enumerate(R):go(f,1,[a for s,a in L if not s&~r],r,c)
 assert len(tree)==len(seen)and leaves==Z['nf']and mx<=Z['max'];du=F(4096*sum(w for i,j,w in W),mx);assert du>=F(Z['dual'])>11
 print('PASS TRUE PHYSICAL SINGLE-CELL ORACLE versus ONE COMMON HEIGHT: D',m,[i for i in range(30)if m>>i&1],len(L),'rays',len(R),'faces;',len(X['rows']),'positive face masses,',len(H),'distinct exact integer heights,',count,'achieved marginal witnesses,',len(E),'covered cells; narrow full-row/full-column support on every tested face. Cold exact no-LP optimal-marginal PRIMAL <=',pr,float(pr),';',len(tree)-leaves,'genuine two-sided splits,',leaves,'leaves;',len(W),'weights; cross-cell common-height DUAL >=',du,float(du),'; indeed two opposite strict sides of 11.',flush=True)
if __name__=='__main__':
 m=int(sys.argv[1])if len(sys.argv)>1 else 7166
 if '--make'in sys.argv:make(m)
 else:audit(m)
