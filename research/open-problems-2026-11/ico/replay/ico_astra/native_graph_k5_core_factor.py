"""Middle ten fixed rows alone cannot close the 9-label question. Construct exact nonnegative factors by genuine target reflection, verifying every entry and all scalings. This does not assert the 9-label residual is feasible."""
from native_graph_k5_core_outer import *
H3=[list(map(int,l.split()))for l in(p/'eleven_native/H3target.dat').open()];J=Z['columns'];m=Z['m'];W=[norm(r)for r in X];best=None
for g in H3:
 if sum(1<<g[j]for j in range(30)if m>>j&1)!=m:continue
 c=[J.index(g[j])for j in J]
 if any(c[c[j]]!=j for j in range(30)):continue
 pp=[W.index(tuple(r[j]for j in c))for r in W];D0=[[sub(a,r[c[j]])for j,a in enumerate(r)]for r in W]
 if matrix_rank(D0)!=1:continue
 i0,j0=next((i,j)for i,r in enumerate(D0)for j,z in enumerate(r)if z!=O);a=[r[j0]for r in D0];b=[div(s,D0[i0][j0])for s in D0[i0]];assert all(mul(u,v)==D0[i][j]for i,u in enumerate(a)for j,v in enumerate(b));pos=lambda a:a if sign(a)>0 else O
 ir=[pp[i]if sign(a[i])<0 else i for i in range(10)];jc=[c[j]if sign(b[j])>0 else j for j in range(30)];ri=sorted(set(ir));uv=[]
 for k in ri:uv.append(([(1,0)if j==k else O for j in ir],[W[k][j]for j in jc]))
 uv+=[([pos(x)for x in a],[pos(x)for x in b]),([pos(neg(x))for x in a],[pos(neg(x))for x in b])]
 assert all(s0==summ(mul(u[i],v[j])for u,v in uv)for i,r in enumerate(W)for j,s0 in enumerate(r))and all(sign(x)>=0 for u,v in uv for x in(*u,*v))
 if best is None or len(uv)<len(best[0]):best=(uv,c,pp)
assert best;uv,c,pp=best;print('PASS exact reflection-factor width',len(uv),'for the unaltered 10×30 mandatory core. Hence a prospective nine-label impossibility for the full residual must involve the other parameterized rows.',flush=True)
def dump(z):return [str(a)for a in z]
(D/'K5coreUpper.json').write_text(json.dumps({'U':[[dump(mul(summ(X[i]),u[i]))for u,v in uv]for i in range(10)],'V':[[dump(x)for x in v]for u,v in uv],'rperm':pp,'cperm':c},separators=(',',':')))
