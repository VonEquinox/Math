"""Finite exact sufficiency certificate for the four-dimensional edge-scaling cone and all its extremal rays."""
from minkowski_conjugate import *
from reflection_search import G as HG
def go():
 F0,T,P,G,A,pi,re=run();Q=[tuple(conj(div(v,F[fs[f]][1]))for v in F[fs[f]][0])for f in T];Fcs={}
 for a,b,c in combinations(range(20),3):
  nn=cross(diff(Q[b],Q[a]),diff(Q[c],Q[a]));op=dot(nn,Q[a]);sg=[sign(sub(op,dot(nn,r)))for r in Q]
  if min(sg)<0 and max(sg)>0:continue
  if min(sg)<0:nn=tuple(neg(v)for v in nn);op=neg(op)
  assert sign(op)>0;nf=tuple(div(v,op)for v in nn);act=tuple(i for i,q in enumerate(Q)if dot(nf,q)==U);assert len(act)==5;Fcs[act]=nf
 assert len(Fcs)==12
 first=next(iter(Fcs));jac={v:i for i,v in enumerate(T)};orb={tuple(sorted(jac[g[T[i]]]for i in first))for g in HG};assert orb==set(Fcs)
 adj={i:[]for i in range(30)}
 for(i,j),(p,t)in G.items():adj[i].append((j,T.index(t)));adj[j].append((i,T.index(t)))
 opp=[vs.index(tuple(neg(t)for t in v))for v in vs];types=Counter()
 for idx,(fc,n)in enumerate(sorted(Fcs.items())):
  W=[div(sub(U,dot(n,q)),(2,0))for q in Q];assert len(set(W))==4 and W.count(O)==W.count(U)==5;X={0:(O,O,O)};st=[0]
  while st:
   i=st.pop()
   for j,t in adj[i]:
    z=addvec(X[i],scale(W[t],diff(vs[j],vs[i])))
    if j in X:assert X[j]==z
    else:X[j]=z;st.append(j)
  V=sorted(set(X.values()));assert len(V)==20;assert all(diff(X[i],X[opp[i]])==vs[i]for i in range(30))
  # H simplex equivalent to checking all 400 mixes, but 32*40 exact maxima suffice; no floats.
  for f in fs:
   N,H,sl=F[f];v=[dot(N,x)for x in V];lo=hi=v[0]
   for x in v:
    if sign(sub(x,lo))<0:lo=x
    if sign(sub(x,hi))>0:hi=x
   assert sub(hi,lo)==H
  types[tuple(sorted(Counter(W).values()))]+=1
 print('VERIFIED all 12 boundary rays of nonnegative affine functions on 20 conjugate normals, each is an actual 20-point A with A-A=P; weight-level multiplicities each',dict(types),flush=True)
if __name__=='__main__':go()
