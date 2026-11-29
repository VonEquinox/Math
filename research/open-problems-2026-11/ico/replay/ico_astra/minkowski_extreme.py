"""Build the extremal, 20-point difference-body certificate. Verification is independently possible from the 20 listed coordinates only."""
from minkowski_conjugate import *
def buildX():
 fs0,T,P,G,mat,pi,re=run();q=[tuple(conj(div(v,F[fs[f]][1]))for v in F[fs[f]][0])for f in T];u=None
 for i,j,k in combinations(range(20),3):
  nn=cross(diff(q[j],q[i]),diff(q[k],q[i]));h=dot(nn,q[i]);sl=[sub(h,dot(nn,a))for a in q];ss=set(map(sign,sl))
  if ss not in ({0,1},{-1,0})or sl.count(O)!=5:continue
  if -1 in ss:nn=tuple(neg(x)for x in nn);h=neg(h)
  u=nn;break
 assert u is not None and sign(h)>0;W=[div(add(h,dot(u,v)),add(h,h))for v in q];assert W.count(O)==W.count(U)==5 and all(sign(w)>=0 and sign(sub(U,w))>=0 for w in W)
 adj={i:[]for i in range(30)}
 for(i,j),(p,t)in G.items():adj[i].append((j,T.index(t)));adj[j].append((i,T.index(t)))
 A={0:(O,O,O)};st=[0]
 while st:
  i=st.pop()
  for j,t in adj[i]:
   w=addvec(A[i],scale(W[t],diff(vs[j],vs[i])))
   if j not in A:A[j]=w;st.append(j)
   else:assert A[j]==w
 V=sorted(set(A.values()));assert len(V)==20;op=[vs.index(tuple(neg(x)for x in v))for v in vs];assert all(diff(A[i],A[op[i]])==vs[i]for i in range(30))
 for x in V:
  for y in V:
   for f in fs:
    n,H,ss=F[f];assert sign(sub(H,dot(n,diff(x,y))))>=0
 encode=lambda x:[[str(i),str(j)]for i,j in x]
 (here/'minkowski_twenty_points.json').write_text(json.dumps({'basis':'1,phi with phi^2=phi+1','V':[encode(v)for v in V]},separators=(',',':'))+'\n')
 print('direct 20-point A-A=P: all 400 differences in 32 P halfspaces; all 30 P vertices attained. λ class multiplicities',Counter(W),'5 possible zero-triangle groups; |P|=30>|A|=20. Direct archived witness minkowski_twenty_points.json.',flush=True)
if __name__=='__main__':buildX()
