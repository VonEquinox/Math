"""Exact 16-height width at balanced ordinary rank five: partition six zone generators into two triples, then take all eight signed sums in each group. This becomes an optimum only if no <=15 geometry is possible."""
from polar_balanced_grouped_twelve import *
def main():
 _,_,ms,V=pre([]);ids=[0,1,2,3,7,8,16,19,30,50,53,60];opp={i:vs.index(tuple(neg(a)for a in v))for i,v in enumerate(vs)};ps=[(i,k)for i,k in opp.items()if i<k];even=lambda a:[add(a[i],a[j])for i,j in ps];A={}
 for v in ids:A.setdefault(nor(even(V[v])),[]).append(v)
 A=list(A.values());assert len(A)==6 and all(len(z)==2 for z in A);E=[even(V[a[0]])for a in A];ss=even([r[0]for r in S]);p,rr=ref([list(z)+[y]for z,y in zip(zip(*E),ss)]);assert p==list(range(6));C=[r[-1]for r in rr[:6]];U={}
 for (a,b),c in zip(A,C):
  r=next(i for i,u in enumerate(even(V[a]))if u!=O);q=mul(c,div(even(V[a])[r],even(V[b])[r]));U[a]=[mul(c,v)for v in V[a]];U[b]=[mul(q,v)for v in V[b]];assert even(U[a])==even(U[b])
 L=[]
 for j in range(32):
  e=[]
  for pair in A:
   good=[a for a in pair if all(x==O or S[i][j]!=O for i,x in enumerate(U[a]))];assert len(good)==1;e+=good
  assert all(sumq(U[a][i]for a in e)==S[i][j]for i in range(30));L.append(set(e))
 n=0
 for pos in combinations(range(6),3):
  if pos[0]:continue
  other=sorted(set(range(6))-set(pos));Z=[];m=[]
  for side in [pos,other]:
   for t in product(*(A[k]for k in side)):
    Z.append([sumq(U[a][i]for a in t)for i in range(30)]);m.append(set(t))
  assert len(Z)==16 and len(ref(Z)[0])==5 and all(any(g<=s for s in L)for g in m)
  for j,s in enumerate(L):
   active=[Z[i]for i,g in enumerate(m)if g<=s];assert len(active)==2 and all(sumq(a[i]for a in active)==S[i][j]for i in range(30))
  # At each physical target j either a direct height or the positive/negative extreme geometric endpoint is relevant. A height hitting two geometrical targets is a ray endpoint on both.
  pts=[{},{}];edge=[]
  for j,s in enumerate(L):
   pair=[i for i,g in enumerate(m)if g<=s];assert len(pair)==2
   es=[]
   for side,k in enumerate(pair):
    v=Z[k];t=min([div(v[i],S[i][j])for i in range(30)if S[i][j]!=O],key=keyq);ray=tuple(sub(v[i],mul(t,S[i][j]))for i in range(30));assert all(sign(x)>=0 for x in ray)and any(x!=O for x in ray);ps=pts[side];ps.setdefault(ray,len(ps));es.append(ps[ray])
   edge.append(tuple(es))
  assert len(set(edge))==32;G={}
  for a,z in edge:
   u=(0,a);v=(1,z);G.setdefault(u,set()).add(v);G.setdefault(v,set()).add(u)
  Vset=set(G);best=0;cc=[]
  while Vset:
   root=min(Vset);ss={root};seen=[root];Vset.remove(root)
   while seen:
    u=seen.pop();t=G[u]&Vset;ss|=t;seen.extend(t);Vset-=t
   ne=sum(len(G[u])for u in ss)//2;best+=min(ne,len(ss));cc.append((ne,len(ss)))
  if best==15:
   import json
   from pathlib import Path
   allr=[*pts[0],*pts[1]];assert len(allr)==15 and len(ref(allr)[0])==5
   weights=[[O for _ in range(32)]for t in allr]
   for j,(a,b)in enumerate(edge):
    b+=len(pts[0]);u=[add(x,y)for x,y in zip(allr[a],allr[b])];ii=next(i for i in range(30)if S[i][j]!=O);scale=div(S[ii][j],u[ii]);assert sign(scale)>0 and all(mul(scale,u[i])==S[i][j]for i in range(30));weights[a][j]=weights[b][j]=scale
   conv=lambda a:[[[str(y)for y in pair]for pair in row]for row in a]
   Path('polar_balanced15_'+''.join(map(str,pos))+'.json').write_text(json.dumps({'positive_generator_ids':pos,'U':conv(list(map(list,zip(*allr)))),'V':conv(weights),'edge_index':edge},separators=(',',':'))+'\n')
  print('exact signed real direction',pos,'positive/negative clusters',len(pts[0]),len(pts[1]),'components edges,vertices',cc,'exact direction-specific optimum',best,flush=True);n+=1
 assert n==10;print('PASS ten 3+3 generator partitions, all with sixteen distinct true balanced heights of ordinary rank FIVE, each fills every one of the 32 polar slacks exactly by two signed triple-sum labels.',flush=True)
if __name__=='__main__':main()
