"""Verify physical capacities using vertex-subset matching recursion rather than edge-induction, and an independent selection-count maximization over how many complete triples can be assigned to shorts. For proving this necessary bound drop even center collinearity (all >=3 compatible point configurations are kept)."""
from eight_triple_context_capacity import *
from functools import lru_cache
from itertools import combinations
def main():
 V,F=build();half=tuple(((1<<30)-1)^int(v)for l in(h/'eight_physical_mirrors.dat').read_text().splitlines()[1:]for v in l.split()[:2]);s=dot(V[0],V[0]);C,_,D,Z=run();qset={k:v for k,v in D.items()if len(v)>=3};A=defaultdict(set);ch=list(combinations(range(30),2))
 for l in Path('/tmp/ico_chords30.dat').read_text().splitlines()[1:]:
  i,j,p=map(int,l.split())
  if p in Z:A[p].update((i,j))
 ps=set()
 for k,tt in qset.items():
  P=k[:3];sgn=k[3:];sets=[]
  for j,(p,t)in enumerate(zip(P,sgn)):
   w=Z[p];fin=w[3]!=O;cap=[0,0]
   for v,y in enumerate(V):
    e=diff(y,w[:3])if fin else w[:3];d=[sign(dot(co[0],e))for face,co in F.items()if v in face]
    if max(d)<=0:cap[0]|=1<<v
    if min(d)>=0:cap[1]|=1<<v
   sets.append(cap[::t])
  allow=[sets[0][0]&sets[1][0],sets[0][1]&sets[2][0],sets[1][1]&sets[2][1]];tot=allow[0]|allow[1]|allow[2];adj=[0]*30
  if any(sum(not(x&h)for x in allow)>=2 for h in half):continue
  for p,(a,b)in zip(P,[(0,1),(0,2),(1,2)]):
   for j in A[p]:
    i,k=ch[j]
    if (allow[a]>>i&1 and allow[b]>>k&1)or(allow[a]>>k&1 and allow[b]>>i&1):adj[i]|=1<<k;adj[k]|=1<<i
  @lru_cache(None)
  def match(mask):
   while mask:
    i=(mask&-mask).bit_length()-1;mask^=1<<i;nb=adj[i]&mask
    if nb:
     q=match(mask)
     while nb:k=nb&-nb;nb^=k;q=max(q,1+match(mask^k))
     return q
   return 0
  for t in range(3,len(tt)+1):
   for use in combinations(tt,t):
    used=sum(1<<v for w in use for v in w);assert used&~tot==0;rem=tot^used;ps.add((t,rem.bit_count(),match(rem)))
 assert sorted(ps)==[(3,4,0),(3,7,2),(3,12,4),(3,13,3),(4,4,1),(4,10,2)]
 expected={int(v[0]):(int(v[1]),int(v[2]))for l in(h/'eight_triple_tangent_status.dat').open()if(v:=l.split())};saw=set();cut=0;cnt=0
 for l in (h/'eight_reduced_30.dat').open():
  s=l.split();i,z=int(s[0]),int(s[2]);n,g=map(int,s[4:6]);R=list(map(int,s[6:]));slot=z;bad=easy=0;profile=0
  for c in s[3]:
   p=ord(c)-97
   if p>=3:
    X=[u for u in R if u>>slot&1];m=len(X);k=sum(w.bit_count()<=3 for w in X);low=max(m-(n-30),k-(g-10))
    if low>=3:
     profile+=1;easy|=low>=5;good=False
     for t,A,q in ps:
      if not(low<=t<=m):continue
      def mx(M):return min(M*2,A,M+q)
      if n-3*m+3*t+mx(m-t)<30:continue
      if g-3*k+max(3*ts+mx(k-ts)for ts in range(min(t,k)+1))>=10:good=True;break
     bad|=not good
   slot+=p
  if profile:saw.add(i);assert expected[i]==(bad,easy);cut+=bad;cnt+=easy
 assert saw==set(expected) and len(saw)==29589 and cut==27478 and cnt==20031
 print('PASS independent exterior-polar matching, 6 achievable true tangent resource triples, 29,589 dictionaries; rigorous combined finite/triple-motif exclusions 27,478, beyond the pure no-five test 7,447.',flush=True)
if __name__=='__main__':main()
