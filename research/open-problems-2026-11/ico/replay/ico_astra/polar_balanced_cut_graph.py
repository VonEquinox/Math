"""For any fixed cut of the six zone generators, compute both true canonical balanced height endpoints of the physical target columns. The fixed-slope optimum of allowable width is exactly sum_C min(|edges(C)|,|vertices(C)|): a removed endpoint set R forces all incident edges to pay direct; in each connected component containing a retained point, a rooted spanning tree injects R into its incident edges."""
from polar_balanced_grouped_twelve import *
from pathlib import Path
from collections import Counter
import json

def data():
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
  assert all(sumq(U[a][i]for a in e)==S[i][j]for i in range(30));L.append(e)
 return A,U,L

def graph(pos,A,U,L):
 P=[{},{}];edge=[];Cc=[]
 for j,e in enumerate(L):
  ids=[];hh=[]
  for s in range(2):
   z=[sumq(U[e[k]][i]for k in range(6)if(k not in pos)==s)for i in range(30)];t=min((div(z[i],S[i][j])for i in range(30)if S[i][j]!=O),key=keyq);u=tuple(sub(z[i],mul(t,S[i][j]))for i in range(30));assert all(sign(v)>=0 for v in u);P[s].setdefault(u,len(P[s]));ids.append(P[s][u]);hh.append(u)
  ids=tuple(ids);edge.append(ids);a=next(i for i in range(30)if S[i][j]!=O);cc=div(S[a][j],add(hh[0][a],hh[1][a]));assert sign(cc)>0 and all(mul(cc,add(hh[0][i],hh[1][i]))==S[i][j]for i in range(30));Cc.append(cc)
 left,right=[len(v)for v in P];E=[(u,left+v)for u,v in edge];assert len(set(E))==32;N=left+right;G=[set()for i in range(N)]
 for u,v in E:G[u].add(v);G[v].add(u)
 rem=set(range(N));cc=[]
 while rem:
  a=next(iter(rem));comp={a};todo=[a];rem.remove(a)
  while todo:
   u=todo.pop();z=G[u]&rem;rem-=z;todo.extend(z);comp|=z
  cc.append((len(comp),sum(len(G[u])for u in comp)//2))
 best=sum(min(z)for z in cc);print('cut',pos,'signed endpoints',left,right,'components (vertices,edges)',cc,'minimum',best,'deg',dict(Counter(map(len,G))),flush=True)
 if best>16:return
 # Removing any canonical nodes forces direct labels at distinct incident targets. List all inclusion-maximal omitted sets whose budget <=16; singleton-use labels are treated as direct only for costing purposes and never assumed to equal S_j.
 admiss=[];nint=0
 def dfs(rem,r,c):
  nonlocal nint
  if rem==N:
   if (N-r.bit_count()+c.bit_count())<=16:admiss.append(r)
   return
  # Safe lower bound: ignoring all remaining vertices, uncovered crossing edges will only grow.
  if rem-r.bit_count()+c.bit_count()>16:return
  dfs(rem+1,r,c);b=sum(1<<j for j,e in enumerate(E)if rem in e);dfs(rem+1,r|1<<rem,c|b)
 dfs(0,0,0);mx=[]
 for a in sorted(set(admiss),key=lambda x:(x.bit_count(),x),reverse=True):
  if all(a&~v for v in mx):mx.append(a)
 print('all <=16 sets after replacing singly-active heights by a unit-cost direct slot:',len(admiss),'maximally omitted sets',len(mx),'max omitted endpoints',max(map(int.bit_count,mx)),flush=True)
 raw=[*P[0],*P[1]];conv=lambda x:[[[str(a),str(b)]for a,b in u]for u in x];Path(f'polar_cutgraph_{len(pos)}.json').write_text(json.dumps({'cut':pos,'heights':conv(raw),'edges':E,'coeff':[[str(a),str(b)]for a,b in Cc],'components':cc,'width':best,'omitted':mx},separators=(',',':'))+'\n')
if __name__=='__main__':
 a,u,l=data()
 for k in (1,2,3):graph(tuple(range(k)),a,u,l)
