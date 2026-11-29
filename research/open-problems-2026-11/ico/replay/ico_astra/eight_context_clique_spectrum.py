"""Independent physically directed common-context graph. A node is an ORDERED t-tuple of genuine physical vertices, one per chosen source context. Two nodes can denote two distinct same-ray source slots only if corresponding chords share a single exterior center and preserve the near/far order. Then every tentative m-slot array gives an m-clique. Compute the maximum in this NECESSARY projective relaxation, not an actual width-11 construction."""
from eight_physical_mirror_pencils import h,build,dot,sub,add,div,mul,O,U,sign
from construct_ico import diff,cross
from itertools import combinations,permutations
from pathlib import Path
from collections import defaultdict,Counter
def main():
 V,F=build();R=dot(V[0],V[0]);ch=list(combinations(range(30),2));D=defaultdict(set)
 for l in Path('/tmp/ico_chords30.dat').read_text().splitlines()[1:]:
  i,j,k=map(int,l.split())
  if k<0:D[k].update([i,j])
 assert Counter(map(len,D.values()))=={2:1980,3:140,4:30,5:72,13:15}
 E=[]
 for p,z in D.items():
  es=[ch[q]for q in sorted(z)];(a,b),(c,d)=es[:2];u,v,t=diff(V[b],V[a]),diff(V[d],V[c]),diff(V[c],V[a]);n=cross(u,v)
  if all(x==O for x in n):sg=[sign(dot(q,u))for q in V]
  else:
   i=next(i for i,z in enumerate(n)if z!=O);t0=div(cross(t,v)[i],n[i]);X=tuple(add(x,mul(t0,dx))for x,dx in zip(V[a],u));sg=[sign(sub(dot(q,X),R))for q in V]
  pairs=[(v,w)if sg[v]>0 else(w,v)for v,w in es];assert all(sg[v]>0 and sg[w]<0 for v,w in pairs);E.append(pairs)
 for t0 in(2,3,4):
  H=defaultdict(set);nedge=0
  for edges in E:
   for ee in permutations(edges,t0):
    l=tuple(e[0]for e in ee);u=tuple(e[1]for e in ee);assert u not in H[l];H[l].add(u);H[u].add(l);nedge+=1
  # A simple exact clique recursion in degeneracy order; all clique sizes counted. Intersections avoid revisiting any unordered clique, while context rows remain labelled.
  v=sorted(H,key=lambda z:(len(H[z]),z));ix={p:i for i,p in enumerate(v)};succ=[{ix[q]for q in H[p]if ix[q]>i}for i,p in enumerate(v)];cnt=Counter({1:len(v)});best=[]
  def rec(sel,opts):
   nonlocal best
   if len(sel)>len(best):best=sel
   for p in opts:
    cnt[len(sel)+1]+=1;rec(sel+[p],opts&succ[p])
  for i,adj in enumerate(succ):rec([i],adj)
  assert cnt[2]==nedge;print('PASS true exterior source-swap context graph t=',t0,'all nonisolated nodes',len(v),'clique counts',sorted(cnt.items()),'maximum',len(best),'physical witness [source slot : ordered true targets]',[v[i]for i in best],flush=True)
if __name__=='__main__':main()
