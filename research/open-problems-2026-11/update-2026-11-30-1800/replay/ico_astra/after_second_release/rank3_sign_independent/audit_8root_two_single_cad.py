"""Ancillary distinct CAD replay for the two-single stratum of 8 root slots."""
from pathlib import Path
from itertools import combinations, combinations_with_replacement, product
p=Path(__file__).resolve().parent
A={'__file__':str(p/'audit_7root_cad.py')}
exec((p/'audit_7root_cad.py').read_text().split('\ncode=(BASE/',1)[0],A)
P={'__file__':str(p.parent/'t10_s3_four_singleton_8root.py')}
exec((p.parent/'t10_s3_four_singleton_8root.py').read_text().split('\nB=set()\n',1)[0],P)
u,v=A['u'],A['v']; S=A['S']; R=A['R'];det=A['det'];sg=A['sgn'];cross=A['cross'];dot=A['dot']
def key(x,y):
    return (tuple(sg(det(x,a,b)) for a,b in combinations(R,2))
           +tuple(sg(det(y,a,b)) for a,b in combinations(R,2))
           +tuple(sg(det(x,y,a)) for a in R)
           +(sg(dot(x,y)) if not any(cross(x,y)) else 0,))
n=0;m=0
for i,j in combinations_with_replacement(range(4),2):
    X=A['chord'](i,u);Y=A['chord'](j,v)
    pol=[u,u+1,v,v+1,*(det(*z) for z in combinations(R+(X,Y),3))]
    if i==j:pol.append(v-u)
    P2=A['allfactor'](pol,(u,v))
    P1=A['project'](P2,v,(u,))
    root=A['exact_roots'](P1,u,{})
    sig=set()
    for x in A['exact_section'](root):
        if x in (0,-1):continue
        for y in A['exact_section'](A['exact_roots'](P2,v,{u:S.Rational(x)})):
            if y in (0,-1):continue
            a=A['chord'](i,x);b=A['chord'](j,y)
            for s,t in product((1,-1),repeat=2):
                sig.add(key(tuple(s*e for e in a),tuple(t*e for e in b)))
    prod=P['samples4'](i,j)
    assert sig==set(prod),(i,j,len(sig),len(prod),len(sig-set(prod)))
    for w in prod.values():m=max(m,*map(abs,w))
    n+=len(sig)
    print('two kernels',i,j,'critical first chart parameters',sorted(root),'matched',len(sig))
print('PASS two-single CAD equals exact pair sweep; panels',n,'maximum abs main coordinate',m)
