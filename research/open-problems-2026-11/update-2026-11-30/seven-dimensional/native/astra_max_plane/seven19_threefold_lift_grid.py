"""Three split parameters: complete lift of a genuine 4D cut to a maximal 7D face.

A 3x3 matrix with entries -1,0,1 has determinant bounded by 4 (rechecked
below).  Each integer Cramer numerator has same bound.  The second generator
intersects all independent labelled incidence planes exactly, for cold replay.
Only actual *maximal* lifts are enumerated by the cold equal-set audit.
"""
from functools import lru_cache
from itertools import combinations, product
import numpy as np
from seven19_grid_twofold_checker import blocks, maskclass, X
from seven19_seed_price_replay import CUT, cube
from seven19_expand_twofold import extreme

def det(m):
    a, b, c = m
    return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])

def cramer_bound():
    return max(abs(det((p[:3],p[3:6],p[6:]))) for p in product((-1,0,1), repeat=9))

@lru_cache(None)
def coordinates(d):
    assert d.bit_count()==15
    b = blocks(d)
    assert len(b)==5
    R = [q[0] for q in b]
    J = [(j,q[0]) for q in b for j in q[1:]]
    assert len(J)==3
    return R,J

@lru_cache(None)
def grid(d):
    R,J=coordinates(d)
    vals = np.array([(p,q,r,k) for k in range(1,5) for p,q,r in product(range(-4,5), repeat=3)],
                    dtype='i2')
    Z = np.zeros((len(vals),8),dtype='i2')
    for k,(i,j) in enumerate(J):
        Z[:,i] += vals[:,k]
        Z[:,j] -= vals[:,k]
    H=set()
    for a,b in combinations(R,2):
        V=Z.copy(); V[:,a]+=vals[:,3]; V[:,b]+=vals[:,3]
        W=np.packbits(V@X.T==vals[:,3,None],axis=1,bitorder='little').copy().view('<u8')
        H.update(int(p)+(int(q)<<64) for p,q in W)
    C=maskclass(d)
    assert all((h&d) in C for h in H)
    return frozenset(h for h in H if extreme(h))

@lru_cache(None)
def arrangement(d):
    R,J=coordinates(d)
    Y=X.astype('i8')
    A=np.column_stack([Y[:,i]-Y[:,j] for i,j in J])
    H=set()
    for p,q in combinations(R,2):
        B=1-Y[:,p]-Y[:,q]
        rows={tuple(map(int,a))+ (int(b),) for a,b in zip(A,B) if np.any(a)}
        rows={v if next(z for z in v[:3] if z)>0 else tuple(-z for z in v) for v in rows}
        Q=set()
        for rr in combinations(rows,3):
            c=det(rr)
            if not c:
                continue
            p0=det(tuple((q[3],q[1],q[2]) for q in rr))
            q0=det(tuple((q[0],q[3],q[2]) for q in rr))
            r0=det(tuple((q[0],q[1],q[3]) for q in rr))
            z=(p0,q0,r0,c)
            if c<0:z=tuple(-v for v in z)
            assert max(map(abs,z))<=4
            Q.add(z)
        if Q:
            V=np.array(sorted(Q),dtype='i8')
            W=np.packbits(V[:,:3]@A.T == V[:,3,None]*B,axis=1,bitorder='little').copy().view('<u8')
            H.update(int(p)+(int(q)<<64) for p,q in W)
    assert all(extreme(h) and (h&d) in maskclass(d) for h in H)
    return frozenset(H)

@lru_cache(None)
def folds(G):
    out=set()
    for ee in combinations(G,3):
        d=cube
        for e in ee:d&=cube^CUT[e]
        assert d.bit_count()==15
        out.add(d)
    return sorted(out)

def budget(G,B,extra=()):
    out={}
    for d in sorted(set(folds(tuple(G)))|set(extra)):
        cm=maskclass(d);r=[h&d for h in B];q=max(0,7+3*(r.count(0)-3)-sum(h in cm for h in r))
        assert r.count(0) in (3,4)
        if q:out[d]=q
    return out

if __name__=='__main__':
    assert cramer_bound()==4
    D=set()
    from seven19_partition_constraints import allfold
    for d,mask,cap,n in allfold():
        if n!=5:continue
        s=tuple(sorted(map(len,blocks(d))))
        if s in D:continue
        D.add(s)
        n=len(grid(d));assert grid(d)==arrangement(d)
        print('3-fold exact rank-7 grids agree',s,n,flush=True)
    assert len(D)==3
