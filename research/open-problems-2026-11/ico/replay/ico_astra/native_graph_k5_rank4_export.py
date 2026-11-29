from native_graph_k5_rank4_hull import *
from itertools import combinations
q=[]
for j in range(30):
 if j in extset:continue
 a,b=sorted(set.intersection(*(set(F)&extset for F in fac if j in F)));w=coord([list(zip(*Y))[a],list(zip(*Y))[b]],list(zip(*Y))[j]);assert all(sign(x)>0 for x in w);q.append((j,a,b,w))
def enc(a):
 assert all(Q(y).denominator==1 for y in a);return list(map(int,a))
def fr(x):return list(map(str,x))
rows=[i for i in range(24)if i not in H];fn=lambda s:sum(1<<u for u in s);out={'axes':H,'Xrows':rows,'truecols':V,'order':X['columns'],'hinge_rows':[[i,k,fr(b),fr(c)]for i,k,b,c in res],'matrix':[[enc(row[j])for j in V]for row in Y],'Zmask':[fn(f)for f in Z],'edge_incidences':E,'reconstruct_10':[[j,a,b,[fr(v)for v in w]]for j,a,b,w in q]};(t/'K5rank4_poly.json').write_text(json.dumps(out,separators=(',',':')));print('SAVED intrinsic 22×20 exact integer Q(phi) affine-normalized residual and ten exact positive edge-interpolations; therefore its xc≤9 iff the rank4 branch can realize original width11',flush=True)
