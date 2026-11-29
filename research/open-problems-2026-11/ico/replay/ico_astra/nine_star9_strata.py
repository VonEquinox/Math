"""Select coarse native incidence types in complete intersecting-true-direction sign supercatalog; accepted set conservative even for nonrealizable oriented charts."""
from itertools import combinations
from collections import Counter
from pathlib import Path
h=Path(__file__).resolve().parent;D=h/'nine_intersect';O=h/'nine_star9';O.mkdir(exist_ok=True)
def main():
 p8=list(combinations(range(8),2));tri=list(combinations(range(9),3));t8=list(combinations(range(8),3));idx={p:i for i,p in enumerate(tri)};ids=[idx[p]for p in t8];new=[idx[(*e,8)]for e in p8];C={}
 for l in(D/'eight_all.dat').open():
  w=list(map(int,l.split()));base=w[4:];assert len(base)==56;S=[0]*84
  for x,i in zip(base,ids):S[i]=x
  C[w[0]]=S
 pair={k:[e for e in combinations(k,2)]for k in tri};R=Counter();V=Counter();counts=Counter()
 with (O/'charts.dat').open('w')as out:
  n=0
  for l in(D/'all_canonical.dat').open():
   ix,j,k,nz,de=map(int,l.split());v=C[j][:]
   for i in new:v[i],k=k%3-1,k//3
   Z=[p for p,y in zip(tri,v)if not y];assert len(Z)==nz
   inc={}
   for p in Z:
    for e in pair[p]:inc[e]=inc.get(e,0)|sum(1<<t for t in p)
   L=sorted(set(inc.values()));s=tuple(sorted((t.bit_count()for t in L),reverse=True));V[(s[0],len(s))]+=1;counts[s]+=1
   if len(s)>=3 and s[0]<=5 and any(all(v>>j&1 for v in L)for j in range(9)):out.write(' '.join(map(str,[n,ix,nz,len(s),*v]))+'\n');n+=1;R[s]+=1
 print('all distinct signed intersection charts by (max-plane,total rich lines):',sorted(V.items()),flush=True)
 print('PASS at least three rich lines, all pass through same actual direction, max of each line five, complete 5487-base charts including exceptional zero/one old triples:',n,sorted(R.items()),flush=True)
if __name__=='__main__':main()
