"""Strength test only: a fractional cover using a full actually feasible height vector for each COLUMN of each potential support face. Only after exact coverage audit does an upper primal bound count. Column heights not linked to each other."""
from prove_optimal_marginals_fail import *
import numpy as np
from scipy.sparse import coo_matrix
from scipy.optimize import linprog
def run(m,mode):
 L,R=rr(m);base=readp(m);use=set(a for a,w in base['y'])
 if mode: 
  if mode==1:
   S=json.load((D/'shared'/f'{m}.json').open())['1'];Ew=[(*E[i],w)for i,w in S['w']];mx=S['max'];use|={f for f,(r,c)in enumerate(R)if sum(w*x for w,x in weights([a for s,a in L if not s&~r],r,c,Ew))*100>=mx*82}
  else:use=set(range(len(R)))
 F0=sorted(use);V={e:k for k,e in enumerate(E)};va=len(F0);na=len(E);ii=[];jj=[];vv=[];groups=[];sv=[[fl(x)for x in a]for a in SS]
 for f,fi in enumerate(F0):
  r,c=R[fi];ir=[i for i in range(32)if r>>i&1];my=[k for k,(s,a)in enumerate(L)if not s&~r]
  for j in range(30):
   if not c>>j&1:continue
   for t,i in enumerate(ir):
    ii.append(na+t);jj.append(f);vv.append(-1.)
   for pos,k in enumerate(my):
    a=L[k][1]
    for t,i in enumerate(ir):
     if a[i]:
      co=float(a[i])/sv[i][j];ii.extend([na+t,V[i,j]]);jj.extend([va+pos,va+pos]);vv.extend([co,-co])
   groups.append((f,j,my,va));va+=len(my);na+=len(ir)
 print('prospect column oracle',m,mode,len(F0),'variables',va,'constraints',na,'nnz',len(vv),flush=True)
 b=coo_matrix((vv,(ii,jj)),shape=(na,va)).tocsc();eq='--eq' in sys.argv;z=linprog(np.r_[np.ones(len(F0)),np.zeros(va-len(F0))],A_ub=b[len(E):] if eq else b,b_ub=np.zeros(na-len(E))if eq else np.r_[-np.ones(len(E)),np.zeros(na-len(E))],A_eq=b[:len(E)]if eq else None,b_eq=-np.ones(len(E))if eq else None,bounds=(0,None),method='highs-ds',options={'threads':1,'time_limit':180});print('numeric time-capped',z.status,z.message, (z.fun if z.success else '-'),flush=True)
 if not z.success or z.fun>=10.999999:return
 if eq:
  Z={str(j):[]for j in range(30)}
  for f,j,my,loc in groups:
   for a,k in enumerate(my):
    if z.x[loc+a]>1e-9:Z[str(j)].append([F0[f],k,float(z.x[loc+a])])
  (D/'shared'/f'{m}_eqcols{mode}.json').write_text(json.dumps(Z,separators=(',',':'))+'\n');return
 # Integer heights individually verified by construction. At face f choose mass ~y_f and physical achieved vector for each of its columns, then rescale a single time to cover all 840 cells.
 fac=[]
 for f,fi in enumerate(F0):
  if z.x[f]<1e-9:continue
  r,c=R[fi];a=math.ceil(z.x[f]*1e8);dats=[]
  for f1,j,my,loc in groups:
   if f1!=f:continue
   v=np.rint(np.maximum(0,z.x[loc:loc+len(my)])*1e9).astype(np.int64)
   if not any(v):continue
   u=tuple(sum(int(t)*L[k][1][i]for t,k in zip(v,my))for i in range(32));g=reduce(math.gcd,u);u=tuple(x//g for x in u);dats.append((j,u))
  fac.append((fi,a,dats))
 dest=D/'shared'/f'{m}_wholecols{mode}.json.gz'
 with gzip.open(dest,'wt')as f:json.dump(fac,f,separators=(',',':'))
 audit(m,mode)
def audit(m,mode):
 _,R=rr(m);L=json.load(gzip.open(D/'shared'/f'{m}_wholecols{mode}.json.gz','rt'));H=[a for j,a in enumerate(A)if not m>>j&1];f0=set();cov=[0]*len(E);E0={e:k for k,e in enumerate(E)};mass=0
 for fi,n,X in L:
  assert fi not in f0 and n>0;f0.add(fi);mass+=n;r,c=R[fi];seen=set()
  for j,u in X:
   assert j not in seen and c>>j&1;seen.add(j);assert len(u)==32 and min(u)>=0 and not sum(1<<i for i,w in enumerate(u)if w)&~r and all(not sum(v*w for v,w in zip(u,a))for a in H)and any(u)
   for i,x in enumerate(u):
    if x:cov[E0[i,j]]+=n*min([1<<20]+[floorcap(i,l,j,x,y)for l,y in enumerate(u)if y])
 p=F(mass*(1<<20),min(cov));print('Audited exact full-column feasible rates:',p,float(p),'strict?',p<11,flush=True)
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]))
