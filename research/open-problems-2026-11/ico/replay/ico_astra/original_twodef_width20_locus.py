"""Complete real locus by vertex–recession and simultaneous endpoint partitions. At a nonzero-defect sloped layer of fixed width 20, a common set of selected contact faces yields a pointed intersection cone. Intersect it with delta>=0: each positive-delta extremal ray is among the three isolated algebraic positive *generators* from the entire active facet list (not assumed isolated in the full locus); each zero-delta ray needs a balanced width20 model with both native antipodes forced direct. A common height assignment on any cone of generators has at least the joint signed-partition graph width, and if that width fits, positive combinations of the per-generator heights exhibit that cone as feasible in the abstract height model."""
from original_twodef_recession import go as rec
from original_balanced_low_endpoint import h,canon
from original_two_defect import SS,pre
from polar_threelevel_pencils import O,Q,div,neg,add,mul,sub,sign,sumq,keyq
from itertools import combinations
import json
def G0():
 D,I,*_=pre();raw=json.loads((h/'original_twodef_height_basis.json').read_text());assert [j for j,u in raw]==I;u=[[[tuple(map(Q,v))for v in row]for row in gs]for j,gs in raw];return D,I,u
def geom(beta,I,u):
 A=[{},{}];E=[];vv=[[],[]];NN=[[],[]]
 for j,R in zip(I,u):
  g=[sumq(mul(x,b)for x,b in zip(z,beta))for z in zip(*R)];xs=[div(t,rr[j])for t,rr in zip(g,SS)if rr[j]!=O];m,M=min(xs,key=keyq),max(xs,key=keyq);x=tuple(sub(t,mul(m,rr[j]))for t,rr in zip(g,SS));y=tuple(sub(mul(M,rr[j]),t)for t,rr in zip(g,SS));ee=[]
  for side,height in enumerate((x,y)):
   assert all(sign(v)>=0 for v in height);k=canon(height);a=A[side].setdefault(k,len(A[side]));ee.append(a);NN[side].append(height)
  E.append(tuple(ee))
 return E,NN
def cost(ES):
 d=[{},{}];E=[]
 for ts in zip(*ES):
  ab=[tuple(s[k]for s in ts)for k in range(2)];E.append(tuple(d[k].setdefault(t,len(d[k]))for k,t in enumerate(ab)))
 assert len(E)==28==len(set(E));n=len(d[0])+len(d[1]);J=[set()for _ in range(n)]
 for a,b in E:b+=len(d[0]);J[a].add(b);J[b].add(a)
 seen=set();w=2
 for i in range(n):
  if i in seen:continue
  R={i};q=[i]
  for i in q:a=J[i]-R;q.extend(a);R|=a
  seen|=R;w+=min(len(R),sum(len(J[j])for j in R)//2)
 return w
def go():
 D,I,u=G0();Z=[]
 for l in(h/'original_twodef_extreme.log').read_text().splitlines():
  if not l.startswith('test 20 '):continue
  t=list(map(Q,l.split()[2:10]));x=tuple(zip(t[::2],t[1::2]));x=tuple(div(s,x[-1])for s in x);Z.append(x)
 assert len(Z)==3;ZG=rec();Z += [tuple(v)+((Q(0),Q(0)),)for k in ZG for v in (k,tuple(map(neg,k)))];E=[geom(v,I,u)[0]for v in Z];fit=[]
 for m in range(1,1<<len(Z)):
  if m&7==0:continue
  s=[i for i in range(len(Z))if m>>i&1];w=cost([E[i]for i in s])
  if w<=20:assert w==20;fit.append(m)
 mx=[m for m in fit if not any(m!=a and not(m&~a)for a in fit)];print('global real delta>0 width20 candidate pos vertices',list(enumerate(Z)),'exact maximal geometric generator subsets',[(m,[i for i in range(len(Z))if m>>i&1])for m in mx],flush=True);(h/'original_twodef_width20_locus.json').write_text(json.dumps(dict(dirs=[[[str(a),str(b)]for a,b in z]for z in Z],fit=fit,maximal=mx,D=D,I=I),separators=(',',':'))+'\n');return Z,mx
if __name__=='__main__':go()
