"""Exhaust all possible 3×k distinct extreme-vertex grids imposed by repeated-ray normalized homogeneous additivity; only necessary projective tests (may overcount)."""
from collections import defaultdict,Counter
from itertools import combinations,permutations
from pathlib import Path
import sys
def go(n):
 d=list(combinations(range(n),2));ix={q:i for i,q in enumerate(d)};idx=lambda a,b:ix[tuple(sorted((a,b)))]
 size=len(d);T=[{}for i in d];E=defaultdict(set)
 for line in Path(f'/tmp/ico_chords{n}.dat').read_text().splitlines()[1:]:
  a,b,k=map(int,line.split());T[a][b]=T[b][a]=k
  if k<0:E[k].update([a,b])
 E={k:e for k,e in E.items()if len(e)>=3}
 M={k:{a:b for e in es for u,v in [d[e]]for a,b in [(u,v),(v,u)]}for k,es in E.items()}
 R=defaultdict(list)
 for k,es in E.items():
  assert len(M[k])==2*len(es)
  for e in es:R[e].append(k)
 count=Counter();maxk=0;eg=None;grids=set()
 def good(u,v):
  if len(set(u+v))!=6:return False
  for i,j in combinations(range(3),2):
   if T[idx(u[i],v[j])].get(idx(u[j],v[i]),0)<=0:return False
  ds=[idx(i,j)for i,j in zip(u,v)];t=T[ds[0]].get(ds[1],0)
  return t<0 and T[ds[0]].get(ds[2],0)==t
 for kp,kq in combinations(M,2):
  mp,mq=M[kp],M[kq];V=defaultdict(list)
  for i in mp.keys()&mq.keys():
   a,b=mp[i],mq[i]
   if a!=b:
    for kr in R[idx(a,b)]:
     if kr not in (kp,kq):V[kr].append((i,a,b))
  for kr,vs in V.items():
   if len(vs)<3:continue
   # Each row order counted here with its first figure vertex; overcount is harmless for max.
   A=[sum(1<<j for j in range(i+1,len(vs))if good(u,vs[j]))for i,u in enumerate(vs)]
   for i,nb in enumerate(A):
    for j in range(i+1,len(vs)):
     if not(nb>>j&1):continue
     st=[((i,j),nb&A[j])]
     while st:
      S,v=st.pop()
      if len(S)>=3:
       k=len(S);count[k]+=1;grids.add(norm(tuple(vs[h] for h in S)))
       if k>maxk:maxk=k;eg=[vs[h]for h in S]
      while v:
       t=(v&-v).bit_length()-1;v&=v-1;st.append((S+(t,),v&A[t]))
 print(n,'projective true-additive 3×k grid NECESSARY survivors (ordered rows):',dict(sorted(count.items())),'maximum',maxk,'example columns',eg,flush=True)
 out=classify(n,grids);print(n,'exact row/column-relabelled and H3 orbit counts by (k,positive-scalable)',dict(sorted(out.items())),flush=True)
 P=Path(__file__).parent/f'gale_affine_grids{n}.json'
 import json
 P.write_text(json.dumps(RESULTS,indent=1)+'\n')
def norm(cs):
 return min(tuple(sorted(tuple(v[i]for i in p)for v in cs))for p in permutations(range(3)))
RESULTS=[]
def classify(n,S):
 from gale_joint_witness import O,load
 from construct_ico import U,neg,mul,sub,add,sign
 from residual_screen import div
 from reflection_search import G,vs,fs,F
 from functools import lru_cache
 V=vs if n==30 else [tuple(div(x,F[f][1])for x in F[f][0])for f in fs]
 V=[tuple(p)+(U,)for p in V]
 @lru_cache(None)
 def quad(a,b,c,d):
  W=[[V[x][h] if k==0 else neg(V[x][h])for k,x in enumerate((d,b,c,a))]for h in range(4)]
  # Matrix [d,-b,-c]; RHS -a, since a+d=b+c.
  for i in range(3):
   t=next(j for j in range(i,4)if W[j][i]!=O);W[i],W[t]=W[t],W[i];t=W[i][i];W[i]=[div(x,t)for x in W[i]]
   for j in range(4):
    if i!=j and W[j][i]!=O:
     t=W[j][i];W[j]=[sub(x,mul(t,y))for x,y in zip(W[j],W[i])]
  assert W[3]==[O]*4
  L=tuple(W[j][3]for j in range(3));assert all(sign(x)>0 for x in L);return L
 out=Counter();S=set(S);group=[g[32:]if n==30 else g[:32]for g in G]
 while S:
  cs=min(S);orb={norm(tuple(tuple(g[v]for v in u)for u in cs))for g in group};assert orb<=S;S-=orb;k=len(cs);L={cs[0][0]:U};good=True
  for i in range(1,3):
   for j in range(1,k):
    a,b,c,d=cs[0][0],cs[j][0],cs[0][i],cs[j][i]
    for v,h in zip((d,b,c),quad(a,b,c,d)):
     if v in L and L[v]!=h:good=False
     L[v]=h
  out[k,good]+=1
  if good:
   for i in range(1,3):
    for j in range(1,k):
     for h in range(4):assert add(mul(L[cs[0][0]],V[cs[0][0]][h]),mul(L[cs[j][i]],V[cs[j][i]][h]))==add(mul(L[cs[j][0]],V[cs[j][0]][h]),mul(L[cs[0][i]],V[cs[0][i]][h]))
  RESULTS.append({'n':n,'k':k,'homogeneous_additive':good,'orbit_size':len(orb),'representative':cs,'scales':{v:[str(h[0]),str(h[1])]for v,h in L.items()}if good else None})
 return out
if __name__=='__main__':go(int(sys.argv[1]))
