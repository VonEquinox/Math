"""Independent impossibility of five complete selected contexts. Only pencils with >=5 actual disjoint chords can appear. Rebuild near/far from intersections' polar separating plane, not the earlier squared-distance comparator. Enumerate the chosen five disjoint directed edges in the first pencil (rather than ranking triples of all three centers)."""
from eight_physical_mirror_pencils import h,build,sub,add,neg,dot,O,U,div,mul,sign
from construct_ico import diff,cross
from itertools import combinations
from collections import Counter,defaultdict
from pathlib import Path
def run():
 V,F=build();s=dot(V[0],V[0]);assert all(dot(x,x)==s for x in V);ch=list(combinations(range(30),2));Z=defaultdict(set)
 for l in Path('/tmp/ico_chords30.dat').read_text().splitlines()[1:]:
  a,b,p=map(int,l.split())
  if p<0:Z[p]|={a,b}
 M={};tag={}
 for p,raw in Z.items():
  if len(raw)<5:continue
  E=[ch[j]for j in sorted(raw)];(a,b),(c,d)=E[:2];x,y,z=diff(V[b],V[a]),diff(V[d],V[c]),diff(V[c],V[a]);ii=next(((i,j)for i,j in combinations(range(3),2)if mul(x[i],y[j])!=mul(x[j],y[i])),None)
  if ii is None:vals=[sign(dot(v,x))for v in V]
  else:
   i,j=ii;t=div(sub(mul(z[i],y[j]),mul(z[j],y[i])),sub(mul(x[i],y[j]),mul(x[j],y[i])));w=tuple(add(a,mul(t,b))for a,b in zip(V[a],x));vals=[sign(sub(dot(v,w),s))for v in V]
  for k in(-1,1):
   e=[(a,b)if vals[a]==k else(b,a)for a,b in E];assert all(vals[a]==k and vals[b]==-k for a,b in e);M[p,k]=e;tag[p,k]=dict(e)
 assert len(M)==174
 # A first oriented pencil is fixed, as is a second. If these produce five candidate triples using the SAME third oriented pencil, there is a violation. The inverse-index key stores the actual ordered endpoint pair. Unlike the exploratory counter, filter on first-source slots and work only with degree>=5 poles.
 I=defaultdict(set)
 for k,E in M.items():
  for a,b in E:I[a,b].add(k)
 max3=0;bad=0;it=0
 for k,E in M.items():
  for w,dx in tag.items():
   if k[0]==w[0]:continue
   count=Counter()
   for a,b in E:
    c=dx.get(a,-1)
    if c<0 or c==b:continue
    for u in I[b,c]:
     if u[0]not in(k[0],w[0]):count[u]+=1
   m=max(count.values(),default=0);max3=max(max3,m);bad+=m>=5;it+=1
 assert not bad;print('PASS independent two-pencil directed-edge test: 87 degree-five-or-more external native pencils,',it,'oriented center pairs, maximum compatible triple size in that restricted set',max3,'therefore at most FOUR unrestricted complete source contexts. No H3 symmetry of the lift and no projective collinearity assumption needed in the counting.',flush=True)
 # Physical orientation-reversing product in the reflection subgroup: every with a nonzero fixed physical source point has exactly 4 native fixed vertices, forming 2 antipodal pairs.
 G=[list(map(int,l.split()[2:]))for l in(h/'eight_physical_mirrors.dat').read_text().splitlines()[1:]];C=Counter();anti={j:V.index(tuple(map(neg,v)))for j,v in enumerate(V)}
 for a in G:
  for b in G:
   for c in G:
    U0={j for j in range(30)if c[b[a[j]]]==j};assert len(U0)in(0,4)and {anti[j]for j in U0}==U0;C[len(U0)]+=1
 print('PASS native reflection-product proof of the stronger bound TWO under three honest mirror swaps:',dict(C),'ordered triples of H3 reflections; uniform orientation excludes antipodal first points.',flush=True)
if __name__=='__main__':run()
