"""Exact verification of the 175 all-noncut binary normal lines.
Prerequisites for applying it to f(6,10): every maximalized 25-plane candidate has 10..13
distinct true cuts, and either only unit columns or just one of the five allowable
exceptions. Those are earlier, separate results. No solver, filesystem input or floating
point is used here. The script directly checks both weighted 15-point capacities for every labelled line.
"""
import itertools as it
import numpy as np
from collections import Counter, defaultdict

SHAPES=[
(-4,1,1,1,1,1,1),(-3,0,1,1,1,1,1),(-2,-1,1,1,1,1,1),
(-2,0,0,1,1,1,1),(-1,-1,0,1,1,1,1),(-1,0,0,0,1,1,1),
(-3,-1,1,1,1,1,2),(-2,-2,1,1,1,1,2),(-3,-2,1,1,1,1,3),
(-2,-1,0,1,1,1,2),(-1,-1,-1,1,1,1,2)]
def make():
    atoms=[]
    for j,k in it.combinations(range(7),2):
        row=[0]*7
        row[j]=row[k]=1
        atoms.append(row)
    for s in SHAPES:
        atoms.extend(sorted(set(it.permutations(s))))
    ats=np.array(atoms,dtype=np.int16)
    assert ats.shape==(1967,7) and np.all(ats.sum(1)==2)
    return ats
atoms=make()
def geometry(g):
    x=[i for i in range(1,64) if not ((i&g).bit_count()%2)]
    ss=np.array([i if i.bit_count()<=3 else 127^i for i in x],dtype=np.int16)
    sv=((ss[:,None]>>np.arange(7))&1).astype(np.int16)
    hits=(atoms@sv.T==1).astype(np.int16)
    keys=[((int(s)&g).bit_count(),(int(s)&~g).bit_count())for s in ss]
    return x,keys,hits
# This check is independent of both one-direction Fourier searches.
dirs=[z for z in range(1,128)if z.bit_count()%2==0]
lines={tuple(sorted((u,v,u^v)))for u,v in it.combinations(dirs,2)}
assert len(lines)==651
V=[v for v in range(1,128)if v.bit_count()<=3]
Z=np.array([[(v>>i)&1 for i in range(7)]for v in V],np.int16)
H=(atoms@Z.T==1).astype(np.int16)
seen=Counter();maxes={}
for L in sorted(lines):
    shape=tuple(sorted(a.bit_count()for a in L))
    if shape[0]==2:continue
    assert shape in ((4,4,4),(4,4,6))
    u,v,t=L
    ids=[i for i,x in enumerate(V)if not((x&u).bit_count()%2)and not((x&v).bit_count()%2)]
    assert len(ids)==15
    if shape==(4,4,4):
        single=127^(u|v|t)
        assert single.bit_count()==1
        # One isolated singleton, three whole pairs, eight triples with one per pair,
        # and three isolated-singleton + whole-pair triples.
        w=np.array([5 if V[i].bit_count()<3 else (4 if V[i]&single else 3)for i in ids],np.int16)
        assert sorted(w.tolist())==[3]*8+[4]*3+[5]*4
        expect=(56,30,24)
    else:
        w=np.ones(15,np.int16)
        expect=(15,8,6)
    sc=H[:,ids]@w
    result=int(w.sum()),int(sc[:21].max()),int(sc[21:].max())
    assert result==expect
    W,C,N=result
    assert all(q*C+(20-q)*N <10*W for q in range(0,14))
    seen[shape]+=1;maxes[shape]=result
for k in sorted(seen):
    print("PASS shape",k,"actual labelled lines",seen[k],"weight/cut/noncut",maxes[k])
print("All-noncut binary lines hold at most four normals in total.")

