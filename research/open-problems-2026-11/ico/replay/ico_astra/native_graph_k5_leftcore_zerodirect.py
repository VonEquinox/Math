from native_graph_k5_leftcore_additive_pinning import *
from functools import cmp_to_key
from itertools import product
levels=[];r0=[];left=[];E=Q;TT=P
for a in(2,3):
 c=next(j for j in range(4)if g[4*a+j]>=0);e=Q[g[4*a+c]];D=[[sub(y,x)for y,x in zip(X[j],X[c])]for j in range(4)];lo=max([O]+[div(neg(q),v)for row in D for q,v in zip(row,e)if v!=O],key=cmp_to_key(lambda x,y:sign(sub(x,y))));assert sign(lo)>0;A=[[[add(mul(sc,v),u)for v,u in zip(e,row)]for row in D]for sc in (lo,add(lo,U))];assert all(all(sign(tv)>=0 for tv in q)for ss in A for q in ss);levels.append(lo);r0.append(A);left.append([j for j in range(4)if j!=c]);print('true dangling min scale',a,lo,'three additional pairs',left[-1],flush=True)
for ca,cb in product(range(2),repeat=2):
 pos=([r0[0][ca][j]for j in left[0]]+[r0[1][cb][j]for j in left[1]]);cover={j for w in pos for j,v in enumerate(w)if v==O};print('zero projected final label: cap boundary status',ca,cb,'true potentially coverable of ten target faces',sorted(cover),'MISSING',sorted(set(range(10))-cover),flush=True)
