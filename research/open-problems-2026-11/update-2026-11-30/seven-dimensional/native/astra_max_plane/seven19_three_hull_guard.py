"""Use exact 3D 13/14/15 cut graph atlases in dense arbitrary folds."""
from functools import lru_cache,reduce
from operator import or_
from itertools import combinations
from collections import Counter
from pathlib import Path
import sys,json,numpy as np
from seven19_saturated_folds import A,D,orig,empties,verify
from seven19_seed_price_replay import E,CUT
from seven19_grid_twofold_checker import blocks
from threeD_sevenfold_cut_atlas import admits,atlas

@lru_cache(None)
def local(d):
    R=[p[0]for p in blocks(d)];assert len(R)==4
    C=[d&CUT[e]for e in combinations(R,2)];assert all(t.bit_count()==4 for t in C)
    return C

@lru_cache(None)
def smallest_templates(d):
    R=[p[0]for p in blocks(d)];C=local(d)
    singles=[sum(1<<s for s in range(1,128) if d>>s&1 and ((sum(((s>>i)&1) for i in R)==1 and s>>w&1) or (sum(((s>>i)&1) for i in R)==3 and not s>>w&1))) for w in R]
    assert all(t.bit_count()==1 for t in singles) and len(set(singles))==4
    out=[]
    for k,(i,j) in enumerate(combinations(range(4),2)):
        z=Counter({c:2-int(l==k)for l,c in enumerate(C)})
        for w in range(4):
            if w not in (i,j):z[singles[i]|singles[j]|singles[w]]+=1
        out.append(z)
    assert all(sum(z.values())==13 for z in out)
    return out

def guard(g,S,cold=False):
    v=orig(g).copy()
    for h in S:v+=empties(h)
    B=[CUT[e]for i,e in enumerate(E)if g>>i&1]+list(S)
    F=set()
    for j in np.flatnonzero((D==4)&(v>=4)):
        d=A[j][0];m=19-int(v[j])
        if m<13:return ('too many literal 3D losses',d,m),F
        H=[h&d for h in B];C=local(d);L=tuple(H.count(q)for q in C)
        if cold:
            verify(d,4)
            assert m==19-H.count(0)
        if m==13:
            k=Counter(h for h in H if h)
            allowed=[(z-k)for z in smallest_templates(d)if not k-z]
            if not allowed:return ('exact 13-row 3D trace atlas contradictory',d,m,L),F
            if any(allowed):
                # All unknown physical rows must hit within the union of the remaining local options.
                F.add(reduce(or_,(q for z in allowed for q in z),0))
        if not admits(L,m):
            return ('3D cut graph atlas contradictory',d,m,L),F
        if m==13 or not admits(L,m-1):
            F.add(d)
        for i,c in enumerate(C):
            U=tuple(v+int(i==j)for j,v in enumerate(L))
            if not admits(U,m):
                F.add(d^c)
    return None,F

if __name__=='__main__':
    for p in sys.argv[1:]:
        C=Counter()
        for f in sorted(Path(p).glob('*.json'))[:64]:
            o=json.loads(f.read_text());r,F=guard(o['g'],[int(h)for h in o['H']],True)
            C['sample']+=1;C['new masks']+=len(F);C['contradictions']+=bool(r)
        for n in (13,14,15):
            z=atlas(n)
            print(n,len(z),'exact graph counts by c',dict(sorted(Counter(map(int,z.sum(axis=1))).items())),flush=True)
        print(p,dict(C),flush=True)
