"""Exact endpoint formulas in the actual three-dimensional slope space;
never take one numerical point as representative of a moving W26 wall cell."""
from replay_common import *
import json
S,G=data0()
AT=[(E,Z)for E,Z,p in json.loads((FROZEN/'rank5_all_real_graph_zeros.json').read_text())if p[0][-1]==26]
def affine(E,Z):
    rules={};eq=set()
    for j,jj in enumerate(E):
        s=[v[j]for v in S]
        for k,i in enumerate(jj):
            r=next(v for v in bits(Z[i])if s[v]!=O)
            w=list(zip(*(tuple(sub(t[q],mul(div(t[r],s[r]),s[q]))for q in range(32))for t in G[j])))
            if k:w=[tuple(neg(x)for x in s)for s in w]
            if i in rules:
                for p,q in zip(rules[i],w):eq.add(tuple(sub(a,b)for a,b in zip(p,q)))
            else:rules[i]=w
            eq.update(w[q]for q in bits(Z[i]))
    eq.discard((O,O,O))
    V=ker(tuple(eq)or ((O,O,O),))
    return V,rules
if __name__=='__main__':
    ct=Counter();P0=[]
    for j,(E,Z)in enumerate(AT):
        B,U=affine(E,Z)
        ct[len(B)]+=1
        P0.append((j,len(B),len(Z)))
    print('all W26 exact homogeneous support family dimensions in real slope space',dict(ct),flush=True)
    print(P0)
