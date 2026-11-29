"""Independent analytic cuts-response audit via singleton/pair allocations."""
from itertools import combinations,product
from collections import Counter
import numpy as np
from threeD_sevenfold_cut_atlas import atlas
E=list(combinations(range(4),2))
J=[(0,1),(0,2),(0,3)]

def criterion(k,m,v):
    N=m-sum(v)
    if N<0:return False
    S=[max(0,k-sum(q for e,q in zip(E,v)if i in e))for i in range(4)]
    D=[max(0,k-sum(q for e,q in zip(E,v)if (e[0] in t)!=(e[1] in t)))for t in J]
    for b in range(N+1):
        # b rows cover all three binary splits. M pure mixed rows for remaining balanced deficits.
        M=sum(max(0,d-b)for d in D);ell=N-b-M
        if ell<0:continue
        if max(sum(max(0,x-ell)for x in S), sum(S)-3*ell)<=M:return True
    return False

if __name__=='__main__':
    for m in (13,14,15):
        W={tuple(v)for v in atlas(m).tolist()}
        Z={v for v in product(range(m-10),repeat=6)if criterion(7,m,v)}
        assert W==Z,(m,W-Z,Z-W)
        print(m,len(Z),dict(sorted(Counter(map(sum,Z)).items())),flush=True)
    from seven19_three_hull_guard import smallest_templates,D,A
    for j in np.flatnonzero(D==4):
        d=A[j][0];X=smallest_templates(d)
        assert len(X)==6
        for z in X:
            loads=[sum(q for h,q in z.items()if h>>s&1)for s in range(1,128)if d>>s&1]
            assert sorted(loads)==[7]*6+[8]
    print('PASS 1701 labelled dimension-three folds, six tight true templates each')
