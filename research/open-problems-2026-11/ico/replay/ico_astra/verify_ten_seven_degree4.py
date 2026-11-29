"""Fresh native extremal endpoint geometry, reverse DD intersection-rank order, and a paired-edge instead of anchor-expansion enumeration."""
from ten_seven_native_gamma import *
from itertools import groupby
def alt():
 gp=[tuple(g[i+32]for i in range(30))for g in GS];rr=set()
 for k in ('0_6_9','0_8_20','0_18_21'):
  D=tuple(map(int,k.split('_')));raw=json.loads((h/f'original_small_{k}_basis.json').read_text());I=[j for j,B in raw];U=[[[tuple(map(Q,t))for t in row]for row in B]for j,B in raw]
  for l in (h/f'original_small_{k}.log').read_text().splitlines():
   if not l.startswith('test 20 '):continue
   a=list(map(Q,l.split()[2:10]));e,_=geom(tuple(zip(a[::2],a[1::2])),I,U)
   for i in (0,1):
    p={}
    for j0,j1 in combinations(range(len(e)),2):
     v,w=e[j0],e[j1]
     if v[1-i]!=w[1-i]:continue
     z=tuple(sorted((v[i],w[i])));assert z[0]!=z[1];p.setdefault(z,[]).append((j0,j1))
    for (x,y),P in p.items():
     def mark(J):
      F=(*D,*(I[j]for j in sorted(J)));rr.add(min(tuple(sorted(g[z]for z in F))for g in gp))
     for Q0 in combinations(P,3):
      J={j for pair in Q0 for j in pair}
      for j,v in enumerate(e):
       if j not in J and v[i]in(x,y):mark(J|{j})
     for Q0 in combinations(P,4):mark({j for pair in Q0 for j in pair})
 assert rr==set(list0());print('PASS alternate physically labelled three/four parallel two-arm pairs and orphan endpoint expansion all',Counter(map(len,rr)),flush=True)
def run():alt();close(1)
if __name__=='__main__':run()
