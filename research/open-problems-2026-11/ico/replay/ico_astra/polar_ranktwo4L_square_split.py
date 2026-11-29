"""Break the unique square K22 balanced vertex into two actual positive Γ_D pieces summing to its known physical height. Enumerate exact supporting cone chambers for both pieces jointly over Q(phi). The other three square heights are fixed. At a fifth apex a new source with h_a=t S_apex-h_v may contribute outside the apex only at t=min feasible t. Force residual cells, charging remaining ordinary Γ_K labels exactly."""
from polar_coplanar_four_cones import pre,ref,ker,dd,sqshape,prlist,div,sign,sub,add,mul,O,one,sumq,S,keyq,h,neg
from polar_dd_audit import I,A,dd as menu
from functools import lru_cache,reduce
from operator import or_
from collections import Counter
from scipy.sparse import csr_matrix
from scipy.optimize import linprog
import numpy as np,json,sys,os
from polar_ranktwo_three_forest import maxim
K4=(0,2,4,6)

def base():
 _,_,ms,R=pre([]);pr=prlist(K4)[104];K,H,Z,ii,_=sqshape(pr,R,ms);r=dd(ii,len(K));assert len(K)==len(r)==1
 dot=lambda a,b:sumq(mul(x,y)for x,y in zip(a,b)if x!=O and y!=O);t=dot(Z[0],r[0]);out=[[div(dot(v,r[0]),t)for v in H[l]]for l in range(4)];assert all(sumq(out[l][i]for l in range(4)if pr[l]>>j&1)==S[i][j]for j in K4 for i in range(30));return pr,out

def split(v,D):
 r=[i for i,x in enumerate(v)if x!=O];rr=set(a for j in I if j not in D for a in I[j]);B=ker([[A[k][i]for i in r]for k in sorted(rr)]);x=list(zip(*B));m=len(B)+1;ine=set();ct=tuple(O for _ in B)+(one,);ine.add(ct)
 for a,i in zip(x,r):ine.add((*a,O));ine.add(tuple(neg(t)for t in a)+(v[i],))
 vr=dd(ine,m);assert vr;X=[]
 for t in vr:
  assert sign(t[-1])>0;H=[O]*30
  for i,b in zip(r,x):H[i]=div(sumq(mul(u,w)for u,w in zip(b,t)),t[-1]);
  X.append((H,[sub(u,w)for u,w in zip(v,H)]))
 ls=[[(sum(1<<i for i,x in enumerate(hh)if x!=O))for hh in p]for p in X];allr=(1<<len(X))-1;edges={};nonbal=sum(1<<u for u,(p,q)in enumerate(X)if any(sumq(mul(t,w)for t,w in zip(A[k],p)if t!=O and w!=O)!=O for j in D for k in I[j]));assert nonbal
 for l in (0,1):
  for j in range(32):
   z=sum(1<<i for i in range(30)if S[i][j]==O);edges[l,j]=sum(1<<t for t in range(len(X))if not(ls[t][l]&z))
 todo=[allr];seen={allr};faces=[]
 while todo:
  e=todo.pop();
  if not(e&nonbal):continue
  c=tuple(sum(1<<j for j in range(32)if not(e&~edges[l,j]))for l in (0,1));pro=[]
  for l in (0,1):
   vv={tuple(X[k][l])for k in range(len(X))if e>>k&1 and ls[k][l]};pro.append(tuple(sorted(vv)))
  if not all(pro):continue
  faces.append((e,c,pro));
  for f in set(edges.values()):
   a=e&f
   if a and a not in seen:seen.add(a);todo.append(a)
 print('split intrinsic Γ_D face linear dimension',m-1,'vertex pairs',len(vr),'joint true target-compatibility faces',len(faces),'nonbalanced reachable',nonbal.bit_count(),flush=True);return faces

def run(vi,ap):
 pr,H=base();v=H[vi];F=tuple(j for j in K4 if pr[vi]>>j&1);D=tuple(j for j in K4 if j not in F);K=tuple(sorted((*K4,ap)))if ap>=0 else K4;assert (ap<0)or(vi==1 and ap in (8,16))or(pr[vi]==17 and ap in(8,16));q=(5 if ap>=0 else 6);fixed=[hh for l,hh in enumerate(H)if l!=vi];
 if ap>=0:
  assert all(v[i]==O or S[i][ap]!=O for i in range(30));t=max((div(v[i],S[i][ap])for i in range(30)if S[i][ap]!=O),key=keyq);hv=[sub(mul(t,S[i][ap]),v[i])for i in range(30)];assert all(sign(z)>=0 for z in hv);fixed.append(hv)
 fs=split(v,D);E=[(i,j)for i in range(30)for j in range(32)if S[i][j]!=O and j not in K];Kc={};
 # Rigorous independent per-mark upper charges; sum will generally be a relaxation, not a proposed factorization.
 @lru_cache(None)
 def maxcharge(R,j,i):
  R=[r for r in R if r[i]!=O];
  if not R:return O
  # choose any original bounding row k; r_i/r_k may vary but never exceeds the ray-wise maximum in a nonnegative cone.
  L=[]
  for k in range(30):
   if any(r[k]==O for r in R):continue
   L.append(mul(S[k][j],max((div(r[i],r[k])for r in R),key=keyq)))
  assert L;return min(L,key=keyq)
 for i,j in E:Kc[i,j]=sub(S[i][j],sumq(maxcharge((tuple(r),),j,i)for r in fixed));
 vv=[];full=(1<<len(E))-1
 for k,(e,c,p)in enumerate(fs):
  used=0
  for t,(i,j)in enumerate(E):
   a=sumq(maxcharge(p[l],j,i)for l in (0,1)if c[l]>>j&1);
   if sign(sub(Kc[i,j],a))<=0:used|=1<<t
  vv.append(used)
 wm=maxim(vv);print('physical K',K,'virtual slot',vi,'exceptional D',D,'maximal numerical marked coverage sets',len(wm),'minimum forced ext',min(len(E)-a.bit_count()for a in wm),'q',q,flush=True)
 Y=menu(K,os.environ.get('ICO_EXCEPTIONAL_GAMMA','/tmp/ico_polar_dd'))[0];rr=[];cc=[];nr=0;wls=[];weak=[];need=[[t for t in range(len(E))if not(a>>t&1)]for a in wm];seen=set()
 for r,c in Y:
  a=tuple(k for k,(i,j)in enumerate(E)if r>>i&c>>j&1)
  if not a or a in seen:continue
  seen.add(a);rr.extend([nr]*len(a));cc.extend(a);nr+=1
 M=csr_matrix((np.ones(len(rr),dtype=np.int8),(rr,cc)),shape=(nr,len(E)));pend=set(range(len(wm)))
 if os.environ.get('ICO_EXCEPTIONAL_REPLAY'):
  saved=json.loads((h/f'polar_ranktwo4L_split_vi{vi}_ap{ap}.json').read_text());assert not saved['weak'] and set(map(int,saved['worst']))==set(wm)and saved['E']==[list(e)for e in E];
  for z in saved['weights']:
   w=np.zeros(len(E),dtype=np.int64);assert all(type(b)==int and 0<=b<=10**8 for k,b in z);
   for k,b in z:w[k]=b
   cap=int((M@w).max());assert cap>0;pend-={k for k in pend if int(w[need[k]].sum())>q*cap}
  assert not pend;print('PASS independent exact virtual split, fresh marginal caps, all',len(wm),'maximal cases, each strict against',nr,'physical exterior Γ_K rectangle traces, budget',q,flush=True);return
 while pend:
  ix=min(pend);n=need[ix];m=M[:,n];lp=linprog(-np.ones(len(n)),A_ub=m,b_ub=np.ones(nr),bounds=(0,None),method='highs');assert lp.success;w=np.zeros(len(E),dtype=np.int64);w[n]=np.rint(lp.x*1e7).astype(np.int64);cap=int((M@w).max());good=[k for k in pend if int(w[need[k]].sum())>q*cap];
  if ix not in good:weak.append(ix);pend.remove(ix)
  pend-=set(good);wls.append([[i,int(t)]for i,t in enumerate(w)if t]);print('case',ix,'exact exterior demand/cap',int(w[n].sum()),cap,'q',q,'good',len(good),'remaining',len(pend),flush=True)
 (h/f'polar_ranktwo4L_split_vi{vi}_ap{ap}.json').write_text(json.dumps({'K':K,'vi':vi,'ap':ap,'E':E,'worst':list(map(str,wm)),'weights':wls,'weak':weak},separators=(',',':'))+'\n');print('FINAL exact K22 gamma-D virtual split',K,D,'weak',weak,flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
