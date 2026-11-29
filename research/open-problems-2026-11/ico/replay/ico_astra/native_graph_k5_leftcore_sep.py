"""Fixed genuine projected-left source models. Discovery via cutting-plane LP with exact true-source maximum-load oracles. Each actual sourced rectangle is conservatively contained. An unmarked direct (height=0) label, if present, has its fixed ten-row projection in the cone on the twelve true Q vertices (zero is allowed). Numeric/float LP proposes weights; only the recomputed strictly positive integral gap is accepted."""
from native_graph_k5_cal2_fastweights import *
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from fractions import Fraction as F
import numpy as np
z=t/'cal2';name=sys.argv[1]if len(sys.argv)>1 else'leftNativeFinalModels';targets=json.load((z/(name+'.json')).open());output=z/('separate'+name);output.mkdir(exist_ok=True);QQ=json.load((z/'leftCoreProof.json').open());qmask=[sum(1<<i for i,y in zip(fixed,r)if any(F(a)for a in y))for r in QQ['vertices']];fm=sum(1<<i for i in fixed);rng=np.random.default_rng(7274)
def pool(sh,ar,bc,ar0,bc0):
 D={bc};ii=[i for i in range(24)if ar>>i&1];
 for i in ii:D.update({v&SS[i]for v in D})
 R=set()
 for y in D:
  if not y or bc0&~y:continue
  a=sum(1<<i for i in ii if not y&~SS[i]);
  if sh:
   g=a&~fm
   for v in qmask:
    if not v&~a:g|=v
   a=g
  if not a or ar0&~a:continue
  # For this narrowed row set, enlarging its allowable columns again is safe and yields fewer duplicate patterns.
  bb=bc
  for i in ii:
   if a>>i&1:bb&=SS[i]
  assert y&~bb==0;R.add((a,bb))
 assert R;return np.array(sorted(R),dtype=np.int32).T
def entry(x,y,idx):return ((x>>ix[idx]&1)*((y>>jx[idx]&1)|rs0[idx]))
def roi(v,k,e):
 a,b=v[k];x=caps=np.zeros((len(a),),dtype=e.dtype)
 for j in np.flatnonzero(e):x+=e[j]*entry(a,b,j)
 return x
for who,(n0,m0,graph,lim)in enumerate(targets):
 if len(sys.argv)>2 and who%int(sys.argv[3])!=int(sys.argv[2]):continue
 if (output/f'{who}.json').exists():continue
 groups=[pool(k>=n0+m0,*q)for k,q in enumerate(lim)];nn=len(dem);ns=9;U=np.zeros(nn+ns);U[nn:]=1;rhs=[1.];rows=[U];active=[set()for _ in groups];print('real source',who,n0,m0,[len(a)for a,b in groups],flush=True)
 for turn in range(180):
  res=linprog(np.r_[-dem,np.zeros(ns)],A_ub=csr_matrix(rows),b_ub=rhs,bounds=(0,1),method='highs');assert res.success;w=res.x[:nn];kap=res.x[nn:];ww=np.rint(w*1e6).astype(np.int64);ship=int(dem@ww);gl=[];new=0
  for k,(a,b)in enumerate(groups):
   y=roi(groups,k,w);z0=roi(groups,k,ww);gl.append(int(z0.max()));cand=np.flatnonzero(y>kap[k]+1e-7)
   if len(cand):
    n=min(6,len(cand));sel=cand[np.argpartition(-y[cand],n-1)[:n]]
    for j in sel:
     j=int(j)
     if j in active[k]:continue
     active[k].add(j);u=np.zeros(nn+ns);u[:nn]=(a[j]>>ix&1)*((b[j]>>jx&1)|rs0);u[nn+k]=-1;rows.append(u);rhs.append(0.);new+=1
  if ship>sum(gl):
   win=[(int(u),d,(i,j))for(i,j,d),u in zip(E,ww)if u];(output/f'{who}.json').write_text(json.dumps({'i':who,'n':n0,'m':m0,'graph':graph,'lim':lim,'w':win,'target':ship,'caps':gl},separators=(',',':')));print('LEFT CELL REAL strict',who,ship,'>',sum(gl),'step',turn,flush=True);break
  if not new:print('LEFT CELL OPEN',who,'fractional',-res.fun,flush=True);break
 else:print('LEFT SEP LIMIT',who,flush=True)
