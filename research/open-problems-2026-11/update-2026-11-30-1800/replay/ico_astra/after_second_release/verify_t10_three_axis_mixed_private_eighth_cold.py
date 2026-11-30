"""Mixed triple common axis, native 8 from 6 true shared + one private form.
Check the two fully known signed pair-lines, then the remaining private shape
on a second geometry line belonging to its only true target."""
from replay_common import *
import json
p=(R/'t10_concurrent_large_m3_saturations.py').read_text()
exec(p[:p.index('p=(R/')])
p=(R/'t10_four_singleton_w20_saturated.py').read_text()
g={**globals()};exec(p[p.index('P=set()'):p.index('def canon')],g)
known=g['sets']
def hcan(F,h):
    C,B=profiles(F)
    return all((x&h).bit_count()!=1 for x in C) and all((x&h).bit_count()==1 for x in B)
@lru_cache(None)
def small(F4,F5):
    F=F4|F5;out=[]
    U=[i for i in range(30)if not F>>i&1]
    for p in U:
        h=K[p]
        if not hcan(F4,h)or not hcan(F5,h):continue
        for q,r in combinations((i for i in U if i!=p),2):
            if K[q]^K[r]!=h:continue
            m=0
            for j in (*bits(F),p,q,r):m|=K[j]
            if m==63:out.append((p,q,r))
    return tuple(out)
def square(f,E,b,j):
    for I in combinations(bits(f),4):
        if j in I:continue
        C=Counter(k for i in I for k in bits(E[i]))
        if len(C)!=4 or set(C.values())!={2}or b not in C:continue
        extra=f^mask(I)
        if extra and E[next(bits(extra))]>>b&1:return True
    return False
def matchings(X):
    if not X:yield ()
    else:
        for j in X[1:]:
            for r in matchings(tuple(i for i in X[1:]if i!=j)):yield ((X[0],j),*r)
def conjunction(B):
    # A0 before nonnegativity: projective signed relation between two pairs.
    r=len(ref(B)[0])
    if r==4:return False
    if r<=2:return None
    q=ker(list(zip(*B)))[0]
    if sign(mul(q[0],q[1]))>=0 or sign(mul(q[2],q[3]))>=0:return False
    D=add(scale(B[0],q[0]),scale(B[1],q[1]))
    assert any(x!=O for x in D)
    return D
def affine_test(X,D,P,S):
    # Homogeneous line intersection instead of an augmented affine system.
    # In a 1D intersection require its target multiplier, then real signs.
    C=[X,D,tuple(neg(x)for x in S)]
    if P is not None:C.append(tuple(neg(x)for x in P))
    K=ker(list(zip(*C)))
    if not K:return False
    if len(K)>1:return True
    v=K[0]
    if v[2]==O or v[1]==O or sign(mul(v[0],v[2]))<=0:return False
    if P is None:return True
    if sign(mul(v[3],v[2]))>0:return False
    Q=add(S,scale(P,div(v[3],v[2])))
    return any(t!=O for t in Q)and all(sign(t)>=0 for t in Q)
ct=Counter();out=[]
for w,beta,U,E0,Z in models((20,22)):
    E=tuple(mask(e)for e in E0)
    V=sorted(k for k,v in Counter(x for e in E0 for x in e).items()if v>=2)
    # The common difference test uses full 32 coordinates. Cached pair
    # intersections are reused for their two different placements and b.
    @lru_cache(None)
    def rd(p,q):
        k=(*p,*q)
        return conjunction([U[i]for i in k])
    @lru_cache(None)
    def proj(p,q,u,j,v):
        D=rd(p,q)
        if D is None:return True # relaxed coincident line, not discarded.
        if D is False:return False
        return affine_test(U[u],D,U[v]if v>=0 else None,S[j])
    for J in combinations(V,6):
        W=mask(J);Q=mask(i for i,e in enumerate(E)if e&W==e)
        if Q.bit_count()!=7:continue
        ct[w,'six shared points with7 covered']+=1
        for b in J:
            bb=1<<b;F0=tuple(i for i in J if i!=b)
            for pairs in matchings((-1,*F0)):
                assert len(pairs)==3 and pairs[0][0]==-1
                u=pairs[0][1];p,q=pairs[1:]
                d=rd(p,q)
                if d is False:continue
                ct[w,'known lines maybe meet']+=1
                P=tuple(mask(x for x in p if x>=0)for p in pairs)
                for c in range(3):
                    a0=P[c]|P[(c+1)%3]|bb;d0=P[c]|P[(c+2)%3]|bb
                    A=mask(j for j in bits(Q)if E[j]&a0==E[j])
                    B=mask(j for j in bits(Q)if E[j]&d0==E[j])
                    if A|B!=Q:continue
                    ct[w,'both selected ranges cover seven']+=1
                    allow=(0 in (c,(c+1)%3),0 in (c,(c+2)%3))
                    for j in range(30):
                        if Q>>j&1:continue
                        N=E[j]&W
                        assert N.bit_count()<=1
                        for i,isok in enumerate(allow):
                            if not isok:continue
                            aa=A|((1<<j)if not i else 0);bb0=B|((1<<j)if i else 0)
                            if not proj(p,q,u,j,next(bits(N))if N and N&(d0 if i else a0) else -1):continue
                            ct[w,'numerically possible private shape']+=1
                            for k in (3,4,5):
                              if aa.bit_count()<k or bb0.bit_count()<8-k:continue
                              for x0 in combinations(bits(aa),k):
                                x=mask(x0);y=(Q|(1<<j))^x
                                if y&~bb0 or x not in known or y not in known:continue
                                if k==5 and not square(x,E,b,j):continue
                                if k==3 and not square(y,E,b,j):continue
                                Y=small(x,y)
                                if Y:
                                  ct[w,'remaining full necessary family']+=1
                                  out.append((w,str(beta),J,b,pairs,c,j,x,y,Y))
print('mixed triple-axis six shared plus one private',dict(sorted(ct.items())),'remaining',len(out),flush=True)
(R/'t10_three_axis_mixed_private_eighth_cold_survivors.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
