"""Conditioned ranked Layer/graph/node prices. All negative statements have an independently recomputed integer dual over the actual fixed-profile native columns."""
from seven19_layers import signatures
from pathlib import Path
from itertools import combinations,permutations
from collections import Counter
from functools import cache
from scipy.optimize import linprog
import sys,numpy as np,warnings,os
from seven19_double_fold import c5,merged
from seven19_graph_transfer import transfer as tr6,F as E6
warnings.filterwarnings('ignore');E=list(combinations(range(8),2));N=np.array([[(s>>i)&1 for i in range(8)]for s in range(1,128)]);lay=np.array([min(s.bit_count(),8-s.bit_count())for s in range(1,128)]);P=Path(__file__).parent
def params():
 H=signatures();I=[tuple(map(int,l.split()[:4]))for l in open(sys.argv[1])];return H,I
def setup(g,H,nonunit):
 fix=set(E[i]for i in range(28)if g>>i&1);p=len(fix);r=np.array([max(0,7-sum(((u>>a)^(u>>b))&1 for a,b in fix))for u in range(1,128)]);groups={pp for pp in permutations(range(8))if set(tuple(sorted((pp[a],pp[b])))for a,b in fix)==fix};pair=sorted(fix);v0=set(range(1,128));orbs=[]
 while v0:
  u=min(v0);orb={min(v:=sum(1<<i for i in range(8)if u>>pp[i]&1),255^v)for pp in groups};v0-=orb;orbs.append(tuple(sorted(orb)))
 Q=sorted(pair);Q2=list(combinations(Q,2));use5=bool(os.environ.get('SEVEN_FOLD5'));use6=bool(os.environ.get('SEVEN_GRAPHTRANS'));T6=tr6(g) if use6 else [];C6=[sum(1<<s for s in range(1,64)if ((s>>i)^(s>>j))&1)for i,j in E6];Z=[(np.array(s)-1)for s in orbs];req=np.array([sum(r[s])for s in Z]+[int(os.environ.get("SEVEN_ACTUAL_SIX_MIN",3))-(p-1)]*p+([-2]*p if nonunit else [])+([8-p]*len(Q2) if use5 else []));L=np.array([min(s[0].bit_count(),8-s[0].bit_count())-1 for s in orbs]); 
 @cache
 def get(t):
  W=[];V=[]
  for v in H[t]:
   d,*a=v;Ss=set(permutations(a))
   while Ss:
    b=min(Ss);oo={tuple(b[j]for j in pp)for pp in groups};Ss-=oo
    # True coordinate constraints below are averaged over full graph automorphisms. A plane has fixed aggregate in each native point orbit; for an edge-typed charge we average over ALL its orientations, using the common group order as integer scaling.
    k=N@b==d;raw=[int(sum(k[s]))for s in Z];full=[]
    if use6:
     bad=False
     for ee,others,fix,targets in T6:
      vals=[0]
      for j in others:vals += [a0+b[j]for a0 in vals]
      mask=sum(1<<s for s,x in enumerate(vals)if x==d);allow=int(np.bitwise_or.reduce(targets));
      if not mask or any(((mask&~c)==0)and not (allow>>j&1)for j,c in enumerate(C6)):bad=True;break
     if bad:continue
    if nonunit:
     from seven_pack_sat import charges
    for w in oo:
     true=[];cc=[]
     for i,j in Q:
      a7=sorted([w[i]+w[j]]+[w[h]for h in range(8)if h not in(i,j)])
      true.append(int(a7==[0]*5+[d,d]))
     z5=c5((d,*w),Q)if use5 else []
     if use5 and 2 not in z5 and os.environ.get("SEVEN_ACTUAL_FIVE"):z5=[int(sorted(sum(w[i]for i in b)for b in merged(e,f))==[0]*4+[d,d])for e,f in Q2]
     if 2 in z5:break
     full.append(true+([-1*(c>0)for c in charges((d,*w),Q)]if nonunit else [])+z5)
    if len(full)!=len(oo):continue
    OO=len(groups);assert OO%len(oo)==0
    W.append([x*OO for x in raw]+[int(x)*int(OO//len(oo))for x in np.sum(full,axis=0)])
  return np.array(W,dtype=int).T if W else np.empty((len(req),0),dtype=int)
 def go(y,ec):
  mats=[get(t)for t,n in y];
  if any(not mm.shape[1] for mm in mats):return []
  F=np.hstack(mats);oo=len(groups);dem=req*oo;D=len(Z);F=np.vstack([F,-F[:D]]);d=np.r_[dem,-(req[:D]+[ec[i]for i in L])*oo];R=[n for t,n in y];Id=np.zeros((len(R),F.shape[1]));a=0;k0=[]
  for i,h in enumerate(mats):n=h.shape[1];Id[i,a:a+n]=1;k0.append(slice(a,a+n));a+=n
  # native lower residual / marked true surviving cuts / per original edge charge cap / layer-specific per-orbit excess bound
  FF=F/oo;dd=d/oo;z=linprog(np.r_[np.zeros(a),1],A_ub=np.c_[-FF,-np.ones(len(F))],b_ub=-dd,A_eq=np.c_[Id,np.zeros(len(R))],b_eq=R,bounds=(0,None),options=dict(threads=1));assert z.success
  if z.fun<1e-7:return None
  for s in [1000,100000,10000000]:
   w=np.rint(-z.ineqlin.marginals*s).astype(int);assert min(w)>=0;sc=w@F;u=d@w-sum(int(sc[sl].max())*n for sl,n in zip(k0,R))
   if u>0:return list(map(int,w))
  return None
 return go
def main(non):
 H,I=params();profiles=[]
 for k,l in enumerate(open(sys.argv[2])):
  a,b=l.split('|');pr=[(I[i],n)for i,n in (map(int,v.split(':'))for v in b.split())];profiles.append((k,pr,tuple(map(int,a.split()))))
 gs=[int(l.split()[0])for l in open(sys.argv[3])if int(l.split()[1])==3]
 import json
 out={}
 for g in gs:
  f=setup(g,H,non);left=[]
  for k,pr,e in profiles:
   y=f(pr,e)
   if y is None:left.append(k)
   else:out.setdefault(str(g),{})[str(k)]=y
  print(g,'pass',len(left),'/',len(profiles),left,flush=True)
  Path(sys.argv[4]).write_text(json.dumps(out,separators=(',',':')))
if __name__=='__main__':main(int(sys.argv[5]))
