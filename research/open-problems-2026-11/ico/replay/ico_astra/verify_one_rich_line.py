"""Two collinear projective triples are necessary in a 6D original P section, using source count + actual stress support.
Assumptions: ≥7 distinct nonzero directions, ≤1 zero, every quotient plane ≤6 slots, ≥9 failed target equations, residual rank≥2."""
from itertools import combinations,product
from pathlib import Path
def scan():
 gold={}
 for m in range(7,12):
  maximum=0;rest=set();many=0
  for z in (0,1):
   for div in combinations(range(1,11-z),m-1):
    e=(0,)+div+(11-z,);n=tuple(b-a for a,b in zip(e,e[1:]))
    if n[:3]!=tuple(sorted(n[:3]))or n[3:]!=tuple(sorted(n[3:]))or z+sum(n[:3])>6:continue
    for p in product(*(range(v+1)for v in n)):
     q=[v-u for v,u in zip(n,p)];small=z+sum(a*b for a,b in zip(p,q));trip=p[0]*p[1]*p[2]+q[0]*q[1]*q[2];s=small+trip;maximum=max(maximum,s);many=max(many,s if small>=2 else 0)
     if s>=9:rest.add((z,n,small,trip))
  gold[m]=maximum,many;print(m,'direction maximal shorts',maximum,'with at least two nontriple shorts',many,'all >=9 cases',sorted(rest))
  if m==7:assert rest=={(0,(2,2,2,1,1,1,2),1,8)}
  else:assert not rest
 assert [gold[m][0]for m in gold]==[9,8,4,2,1]
 from gale_partial_deformation import info
 K=info()[3];assert len(K)==30 and all(any(x!=(0,0)for x in r)for r in K)
 print('PASS every 6D eleven-vertex outer P section would require at least two distinct collinear triples in its projective quotient; the sole counting equality has only one possible outlying stress row, contrary to rank≥2.')
if __name__=='__main__':scan()
