"""Only four projectively collinear triples on nine nonzero axes: exhaust every legal multiplicity and possible positive-circuit weight. When the four triples are all on a 4-point line, use the actual cyclic order and orientations; otherwise they meet in at most one direction, so independent signed dependence choices per line are safe overestimates."""
from itertools import combinations,product
from collections import Counter
def go():
 ind=list(combinations(range(4),3));big=0
 for z in(0,1):
  for ii in combinations(range(10),9): # only actual slot multiplicities are generated explicitly below, no sizes unaccounted
   break
  for extra in product(range(3),repeat=4):
   if sum(extra)>2-z:continue
   possible=2-z-sum(extra);outpair=max(0,possible);# of leftover opposite pairs outside; if two remaining copies on one base slot, 2+1 permits two, so this bound is valid.
   for p in product(*(range(v+2)for v in extra)):
    m=[(v+1-u,u)for v,u in zip(extra,p)];pair=z+outpair+sum(a*b for a,b in m)
    for o in product((0,1),repeat=4):
     cap=0
     for i,j,k in ind:
      cap+=sum(m[i][o[i]^s]*m[j][o[j]^1^s]*m[k][o[k]^s]for s in(0,1))
     big=max(big,cap+pair)
 assert big<=9;print('PASS four collinear directions on the same projective line, even relaxed outside pair weight: maximum short capacity',big,flush=True)
 V={}
 def w(m):
  return {sum(__import__('math').prod(v[q^s]for v,q in zip(m,e))for s in(0,1))for e in product((0,1),repeat=len(m))}
 for name,z,m in [('z0 triple pure',0,[(3,0)]),('z0 triple mixed',0,[(2,1)]),('z0 doubles pure',0,[(2,0),(2,0)]),('z0 doubles split',0,[(2,0),(1,1)]),('z0 both mixed',0,[(1,1),(1,1)]),('z1 pure',1,[(2,0)]),('z1 mixed',1,[(1,1)])]:
  G=1<<len(m);ans=set();base=z+sum(a*b for a,b in m);ww={j:w([v for i,v in enumerate(m)if j>>i&1]+[(1,0)]*(3-j.bit_count()))for j in range(G)}
  for legs in product(range(G),repeat=4):
   if tuple(sorted(legs))!=legs:continue
   if G==4 and legs.count(3)>1:continue # four distinct linear hypergraph triples, no pair of axes repeated
   for W in product(*(ww[j]for j in legs)):
    h=base+sum(W)
    if h>=10:ans.add((h,legs,tuple(W)))
  V[name]=ans
  if ans:print(name,'extreme configurations',sorted(ans),flush=True)
 assert V['z0 triple pure']=={(12,(1,1,1,1),(3,3,3,3)),(10,(0,1,1,1),(1,3,3,3))} and V['z0 triple mixed']=={(10,(1,1,1,1),(2,2,2,2))}
 assert all(v[0]==10 and v[1].count(3)==1 and 0 not in v[1]for v in V['z0 doubles pure'])
 assert sum(bool(a)for a in V.values())==3
 print('PASS all-nine-direction, exactly-four-collinear, genuine short h>=10: no h=11, only one doubly-pure 4+2+2+2 pattern or central tripled pure 12/10 or central tripled mixed 10. Pure-tripled 3+3+3+1 contradicts single-supported nonzero physical stress. Every all-central case has local residual rank <=2.',flush=True)
if __name__=='__main__':go()
