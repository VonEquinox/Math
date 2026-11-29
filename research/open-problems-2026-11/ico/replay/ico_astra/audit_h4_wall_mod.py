"""Independent modular lower bound on H4 middle-weight face wall ranks."""
from itertools import chain

def run(p, a, special=2):
    C=((2,-1,0,0),(-1,2,-1,0),(0,-1,2,-a),(0,0,-a,2))
    assert (a*a-a-1)%p==0
    I=((1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1))
    def refcol(M,i):
        return tuple((-sum(C[k][i]*M[k][j] for k in range(4) if k!=i)-M[i][j])%p for j in range(4))
    def ref(M,i):
        return M[:i]+(refcol(M,i),)+M[i+1:]
    seen={I}; stack=[I]
    while stack:
        M=stack.pop()
        for i in range(4):
            N=ref(M,i)
            if N not in seen:
                seen.add(N); stack.append(N)
    assert len(seen)==14400
    orbits=[{M[i] for M in seen} for i in range(4)]
    idx={v:i for i,v in enumerate(sorted(set(chain.from_iterable(orbits))))}
    assert sum(map(len,orbits))==len(idx)
    print('p,phi,orbits,ncols',p,a,list(map(len,orbits)),len(idx),flush=True)
    wall=set()
    for M in seen:
        for i in range(4):
            if i==special:continue
            x=[(idx[M[i]],1),(idx[refcol(M,i)],1)]
            x.extend((idx[M[j]],C[j][i]%p) for j in range(4) if i!=j and C[j][i])
            wall.add(tuple(sorted(x)))
    print('distinct active rows',len(wall),flush=True)
    # Sparse row elimination, starting with the least densely present columns.
    weights={j:0 for j in range(len(idx))}
    for x in wall:
        for k,c in x:weights[k]+=1
    order={j:i for i,j in enumerate(sorted(weights,key=lambda j:(weights[j],j)))}
    basis={}
    for w in sorted(wall,key=lambda w:(len(w),w)):
        x={order[i]:v for i,v in w}
        while x:
            i=min(x); c=x[i]
            if i not in basis:
                s=pow(c,-1,p)
                basis[i]={j:(d*s)%p for j,d in x.items() if i!=j}
                break
            del x[i]
            for j,d in basis[i].items():
                u=(x.get(j,0)-c*d)%p
                if u:x[j]=u
                elif j in x:del x[j]
    print('rank lower bound',len(basis),'nullity upper bound',len(idx)-len(basis),flush=True)

if __name__=='__main__':
    run(1009,383)
    run(1019,494)
