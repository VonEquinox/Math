"""Exact 31-point certificate for the multiplicity of a six-position parity support.
Prerequisites for applying it to f(6,10): every maximalized 25-plane candidate has 10..13
distinct true cuts, and either only unit columns or just one of the five allowable
exceptions. Those are earlier, separate results. No solver, filesystem input or floating
point is used here. The enumeration recovers all 540 actual local controls before proving none extends.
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
# Independent proof for weight six. An S7 relabeling puts gamma on the first six positions.
g=63
base,keys,H=geometry(g)
X=[0]+base
chars=list(range(32)) # the quotient representatives: f and f xor 63 coincide on even x
Walsh=np.array([[1-2*((f&x).bit_count()%2)for x in X]for f in chars],dtype=np.int16)
assert np.array_equal(Walsh@Walsh.T,32*np.eye(32,dtype=np.int16))
F=H@Walsh[:,1:].T
size=H.sum(1)
assert set(size[:21])=={16} and max(size[21:])==12
assert all(16*p+12*(22-p)<310 for p in (10,11))
assert np.array_equal(F[:21,0],16*np.ones(21,dtype=np.int16))
cutcoef=-F[:21,1:]//16
assert np.all((cutcoef==0)|(cutcoef==1)) and np.all(cutcoef.sum(1)==1)
maxcut=cutcoef.sum(0)
assert np.max(maxcut)==1
absent=1+np.flatnonzero(maxcut==0)
assert len(absent)==10
# Of the 140 real 12-point noncuts, each either gives no coefficient on these
# ten characters, or gives exactly one value -12 with the rest zero.
normal=np.flatnonzero((np.arange(len(H))>=21)&(size==12))
P=F[normal][:,absent]
assert P.shape==(140,10) and np.all((P==-12)|(P==0)) and np.all(P.sum(1)>=-12)
pools=[normal[P[:,j]==-12]for j in range(10)]
assert all(len(a)==8 for a in pools) and np.all(F[normal]%4==0)
def distinct(k):
    rows={}
    for j in np.flatnonzero((np.arange(len(H))>=21)&(size==k)):
        rows.setdefault(tuple(H[j]),int(j))
    return list(rows.values())
small={k:distinct(k)for k in (10,8,7,6)}
assert (len(small[10]),len(small[8]),len(small[7]),len(small[6]))==(96,120,720,15)
assert all(k==12 or k in (10,8,7,6)or k<6 for k in size[21:])
def templates(p):
    B=4*p-46
    specs=[("none",0,[()]),("one10",2,it.combinations_with_replacement(small[10],1)),
       ("two10",4,it.combinations_with_replacement(small[10],2)),("one8",4,it.combinations_with_replacement(small[8],1)),
       ("three10",6,it.combinations_with_replacement(small[10],3)),("eight-ten",6,it.product(small[8],small[10])),
       ("one7",5,it.combinations_with_replacement(small[7],1)),("one6",6,it.combinations_with_replacement(small[6],1))]
    keep=[]
    for name,cost,S in specs:
        if cost>B:continue
        E=B-cost
        num=0
        for sp in S:
            q=22-p-len(sp)
            w=F[list(sp)][:,absent].sum(0)if sp else np.zeros(10,np.int16)
            # f_e ranges from -E to E. b_j counts 12-point noncuts occupying
            # absent-character bin j; each real column occupies at most one.
            low=np.maximum(0,(10+w-E+11)//12)
            up=(10+w+E)//12
            num+=1
            if np.all(low<=up)and low.sum()<=q:keep.append((name,sp,low,up))
        print("examined",p,name,num)
    return keep
assert templates(13)==[]
k=templates(12)
assert len(k)==1 and k[0][0]=="none" and np.all(k[0][2]==1)and np.all(k[0][3]==1)
# Under 12 cuts, all 10 noncuts have 12-point traces, and occupy the ten bins
# once each. There are two units of surplus; all ten characters see them at -2.
# Hence both are forced at the one point having negative sign in every bin.
pt=np.flatnonzero(np.all(Walsh[absent,1:]==-1,axis=0))
assert len(pt)==1
y=np.full(31,10,np.int16)
y[pt[0]]+=2
want=Walsh[:,1:]@y
assert np.all(want%4==0)
want=want//4
def half(pools):
    z=np.array(list(it.product(*pools)),dtype=np.int16)
    assert z.shape==(8**5,5)
    vals=(F[z]//4).sum(1).astype(np.int16)
    return z,vals
def mod4word(v):return (v%4).astype(np.uint8).tobytes()
left,lv=half(pools[:5])
right,rv=half(pools[5:])
M=defaultdict(list)
for i,z in enumerate(lv):
    M[mod4word(z)].append(i)
# All 32 leftover original points must still be covered. We recheck the complete
# 63 points directly on every triple. No symmetry claims or perfect hashing.
v=[i for i in range(1,128)if i.bit_count()<=3]
b=np.array([[(s>>i)&1 for i in range(7)]for s in v],dtype=np.int16)
native=(atoms@b.T==1).astype(np.int16)
outer=np.array([(s&63).bit_count()%2==1 for s in v])
assert sum(outer)==32
van=np.flatnonzero(size==0)
assert len(van)==108 and np.all(van>=21)
count=Counter()
cover_sets=set()
for i,z in enumerate(rv):
    for j in M.get(mod4word(want-z),[]):
        count["mod16"]+=1
        a=lv[j]+z-want
        assert np.all(a%4==0)
        cut=a[1:]//4
        if np.any(cut<0)or np.any(cut>maxcut):continue
        assert sum(cut)==12
        cutids=[int(np.flatnonzero(cutcoef[:,u])[0])for u in np.flatnonzero(cut)]
        ids=cutids+list(map(int,left[j]))+list(map(int,right[i]))
        assert np.array_equal(H[ids].sum(0),y)
        key=tuple(sorted(ids))
        assert key not in cover_sets
        cover_sets.add(key)
        count["restricted"]+=1
        lower=10-native[ids].sum(0)
        if np.any(lower>3):continue
        need=lower==3
        allowed=[j0 for j0 in van if np.all(native[j0,need]==1)]
        assert len(allowed)==1
        for x0,x1,x2 in it.combinations_with_replacement(allowed,3):
            # Deliberately relax the one-exception limit here: even three
            # exceptions could not lift these 540 exact local covers.
            count["triples"]+=1
            if np.all(native[x0]+native[x1]+native[x2]>=lower):
                raise AssertionError(("literal 25-plane witness",ids,x0,x1,x2))
assert count["restricted"]==540 and count["mod16"]==768
print("PASS",dict(count),"from 32768 x 32768 raw half covers.")
print("Every parity support of size 6 occurs at most twice in any maximalized 25-plane candidate.")

