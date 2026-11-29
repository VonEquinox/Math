"""Three true common-line slots, two balanced virtual slots, five failed physical pentavalents. Every surviving K5 contains the physical square K4. The four paired square heights are fixed up to their common positive factor: alternating K22 line relation forces all four edge scales equal and the literal physical square-cone is one ray. Enumerate both genuinely nonbalanced twin splits v=a+b simultaneously, relaxing independence between the two virtuals. All retained true height faces are represented (allow independent extreme choices per column only for upper capacity bounds)."""
from polar_ranktwo4L_square_split import base,split,K4,pre,dd,ref,div,sign,sub,add,mul,O,one,sumq,S,keyq,h,neg
from polar_dd_audit import dd as exterior,A as balance,I as blocks
from gale_full_vertex_space import ker
from polar_ranktwo_three_forest import maxim
from polar_ranktwo_fourline_outside import raysupport,rr
from functools import lru_cache,reduce
from operator import or_
from fractions import Fraction
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from collections import Counter
import numpy as np,json,sys,os
ALL=(1<<32)-1
def bits(x):
 while x:b=x&-x;yield b.bit_length()-1;x^=b
@lru_cache(None)
def square():
 pp,V=base();return {sum(1<<j for j,x in enumerate(K4)if p>>x&1):tuple(v)for p,v in zip(pp,V)}
@lru_cache(None)
def SPLIT(v,D):
 return split(v,D)
def run(K,idx,lo=0):
 K=tuple(K);A=K[-1];phi=S[0][0];records=next(x[3]for x in json.loads((h/'polar_r2_3line_cores5.json').read_text())if tuple(x[0])==K);P,n=records[idx];assert n==1;H=square();assert set(H)=={3,5,10,12};assert P[:3]==sorted(P[:3])and P[3:]==sorted(P[3:]);U=[]
 for m in P:
  if m&15:U.append(H[m&15]);continue
  # Fifth real leaf at the apex; it is either direct or the residual S_A*t minus the unique previously fixed square height.
  others=[p for p in P if p&16 and p&15]
  if not others:v=tuple(r[A]for r in S)
  else:
   assert len(others)==1;b=H[others[0]&15];assert all(z==O or S[i][A]!=O for i,z in enumerate(b));t=max((div(z,S[i][A])for i,z in enumerate(b)if S[i][A]!=O),key=keyq);v=tuple(sub(mul(t,S[i][A]),b[i])for i in range(30));assert all(sign(x)>=0 for x in v)
  U.append(v)
 assert len(U)==5
 E=[(i,j)for i in range(30)for j in range(32)if S[i][j]!=O and j not in K];eN=len(E);full=(1<<eN)-1;Vsets=[]
 @lru_cache(None)
 def cap(R,c,i,j):
  if not(c>>j&1):return O
  R=[r for r in R if r[i]!=O]
  if not R:return O
  L=[]
  for k in range(30):
   if any(r[k]==O for r in R):continue
   L.append(mul(S[k][j],max((div(r[i],r[k])for r in R),key=keyq)))
  assert L;return min(L,key=keyq)
 @lru_cache(None)
 def upper(R,c):
  # Safe outward rounding to avoid huge Q(phi) arrays. Every positive allowed source is in the cone of its available generating rays; bounds use each original row cap in turn. Exact even when R is not the cone's minimal ray list.
  a=[]
  for i,j in E:
   x=div(cap(R,c,i,j),S[i][j]);y=int(float(x[0])+float(x[1])*1.618033988749895);u=4096
   if x==O:a.append(0);continue
   v=min(u,max(1,int(np.ceil((float(x[0])+float(x[1])*1.618033988749895)*u))))
   while sign(sub((v,0),mul((u,0),x)))<0:v+=1
   assert v<=u;a.append(v)
  return np.asarray(a,dtype=np.int32)
 fixed=np.zeros(eN,dtype=np.int32)
 for v in U[:3]:
  r=sum(1<<i for i,x in enumerate(v)if x!=O);c=raysupport(r);fixed+=upper((v,),c)
 print('case K',K,'marked pattern',P,'independent fixed-real sum ranges',int(fixed.max()),int(np.sum(fixed>=4096)),flush=True)
 for m,v in zip(P[3:],U[3:]):
  D=tuple(j for f,j in enumerate(K)if not(m>>f&1));rv=sum(1<<i for i,x in enumerate(v)if x!=O);zlow=[r for r in rr(D)if not(r&~rv)]
  # No actual split at all unless at least one of these rays violates complete balance.
  assert zlow
  rows=[i for i in range(30)if rv>>i&1];ret={t for j in blocks if j not in D for t in blocks[j]};n0=len(rows)-len(ref([[coeff[i]for i in rows]for coeff in balance])[0]);n1=len(rows)-len(ref([[coeff[i]for i in rows]for t,coeff in enumerate(balance)if t in ret])[0]);assert n1>=n0
  if n1==n0:
   print('RESULT',K,idx,'CLOSED exact split impossibility: virtual mask',m,'has no nonbalanced height on its true golden support',rv,'dimension',n1,n0,flush=True);return
  fs=SPLIT(v,D);values={}
  for q,c,zz in fs:
   U1=upper(zz[0],c[0])+upper(zz[1],c[1]);u=U1.tobytes();values[u]=U1
  arr=list(values.values());keep=[]
  for v0 in sorted(arr,key=lambda x:-int(x.sum())):
   if all(np.any(v0>w)for w in keep):keep.append(v0)
  print('virtual',m,'twin defect allowed',D,'actual faces',len(fs),'distinct quantitative vectors',len(arr),'undominated',len(keep),flush=True);Vsets.append(keep)
 masks=[]
 for a in Vsets[0]:
  for b in Vsets[1]:
   ok=np.where(fixed+a+b>=4096)[0];M=sum(1<<int(i)for i in ok);masks.append(M)
 wm=maxim(masks);NE=[[i for i in range(eN)if not(m>>i&1)]for m in wm];print('case K',K,'i',idx,'two-twin outer-envelope count',len(masks),'maximal yield',len(wm),'unfilled',min(map(len,NE))if NE else None,flush=True)
 if not NE:raise AssertionError('vacant shape')
 Y=exterior(K,'/tmp/ico_polar_dd')[0];rc=[];cc=[];n0=0;seen=set()
 for r,c in Y:
  ids=tuple(i for i,(v,j)in enumerate(E)if r>>v&c>>j&1)
  if not ids or ids in seen:continue
  seen.add(ids);rc+= [n0]*len(ids);cc+=ids;n0+=1
 M=csr_matrix((np.ones(len(rc),dtype=np.int8),(rc,cc)),shape=(n0,eN));pend=set(range(len(wm)));du=[];weak=[];fn=h/f'polar_r2_three_line_five_{A}_{idx}.json'
 if '--replay'in sys.argv:
  data=json.loads(fn.read_text());assert data['E']==[list(z)for z in E]and set(map(int,data['wm']))==set(wm)
  for row in data['w']:
   w=np.zeros(eN,dtype=np.int64)
   for i,a in row:assert type(a)==int and 0<=a<=10**8;w[i]=a
   capv=int((M@w).max());assert capv>0;pend-={u for u in pend if int(w[NE[u]].sum())>4*capv}
  assert not pend;print('PASS independent exact square, both split envelopes, all remaining-four budget witnesses',K,idx,len(wm),flush=True);return
 while pend:
  j=min(pend);n=NE[j];M1=M[:,n];z=linprog(-np.ones(len(n)),A_ub=M1,b_ub=np.ones(n0),bounds=(0,None),method='highs');assert z.success;w=np.zeros(eN,dtype=np.int64);w[n]=np.rint(z.x*10**7).astype(np.int64);lim=int((M@w).max());assert lim>0;good={j for j in pend if int(w[NE[j]].sum())>4*lim}
  if j not in good:weak.append((j,round(-z.fun,8)));pend.remove(j)
  du.append([[i,int(x)]for i,x in enumerate(w)if x]);pend-=good;print('cert',j,'mass',int(w[n].sum()),'max-one',lim,'budget',4,'new',len(good),'remaining',len(pend),flush=True)
 fn.write_text(json.dumps({'P':P,'E':E,'wm':list(map(str,wm)),'w':du,'weak':weak},separators=(',',':'))+'\n')
 print('RESULT',K,idx,'maximal possibilities',len(wm),'unclosed',len(weak),weak[:6],flush=True)
if __name__=='__main__':run((0,2,4,6,int(sys.argv[1])),int(sys.argv[2]))
