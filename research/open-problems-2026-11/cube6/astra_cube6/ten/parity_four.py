"""Exact 31-point certificate for the multiplicity of a four-position parity support.
Prerequisites for applying it to f(6,10): every maximalized 25-plane candidate has 10..13
distinct true cuts, and either only unit columns or just one of the five allowable
exceptions. Those are earlier, separate results. No solver, filesystem input or floating
point is used here. The controls exercise planted positive incidence targets.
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
for g in range(1,128):
    r=g.bit_count()
    if r not in (4,6): continue
    X,keys,hit=geometry(g)
    wt={(2,0):6,(0,1):12,(2,1):2,(0,2):3} if r==4 else {(2,0):5,(0,1):13,(2,1):1}
    w=np.array([wt.get(k,0)for k in keys],dtype=np.int16)
    assert (w.sum(),(hit@w).max())==((117,54)if r==4 else(103,48))
    assert np.all(hit[:21].sum(1)==16) and hit[21:].sum(1).max()==12
    # The selected normal parity is precisely the only disappearing character.
    vanished=(hit.sum(1)==0)
    target=(1<<np.arange(7,dtype=np.int16))
    assert np.array_equal(vanished,(atoms%2)@target==g)
print("PASS all 42 binary parity slice budgets and cardinality bounds")
X,keys,hit=geometry(15)
w=np.array([{(0,1):3,(0,2):1,(2,0):2,(2,1):1}.get(k,0)for k in keys])
assert w.sum()==42 and sum(w==0)==1
zero=int(np.flatnonzero(w==0)[0])
cw=hit@w
assert set(cw[:21])=={20} and cw[21:].max()==18
hs=[i for i in range(21,len(hit))if cw[i]==18]
assert len(hs)==88 and np.all(hit[hs].sum(1)==12)
def words(weight):
    return list(dict.fromkeys(tuple(int(c) for c in a)for a in hit[np.arange(len(hit))>=21][cw[21:]==weight]))
low1,low2=words(17),words(16)
assert (len(low1),len(low2))==(12,39)
X=[0]+X
Q=[i for i in range(64)if i<(i^15)]
assert len(Q)==32 and Q[0]==0
wal=np.array([[1-2*((f&x).bit_count()%2)for x in X]for f in Q],dtype=np.int16)
assert np.array_equal(wal@wal.T,32*np.eye(32,dtype=np.int16))
T=hit@wal[:,1:].T
assert np.all(T[hs]%4==0)
def mask_odd(vector):
    return sum(1<<j for j,a in enumerate(vector)if a%2)
groups=defaultdict(list)
for j in hs:
    groups[mask_odd(T[j]//4)].append(j)
assert len(groups)==22 and all(len(v)==4 for v in groups.values())
sigs=list(groups)
minv=np.stack([(T[ids,1:]//4).min(0)for ids in groups.values()])
maxv=np.stack([(T[ids,1:]//4).max(0)for ids in groups.values()])
cu=-T[:21,1:]//16
assert np.all((cu==0)|(cu==1)) and np.all(cu.sum(1)==1)
cm=cu.sum(0)
# Exhaust all 2^22 parity subsets directly; independent of the Gaussian/basis search.
N=1<<22
image=np.zeros(N,dtype=np.uint32)
for j,s in enumerate(sigs):
    h=1<<j
    image[h:2*h]=image[:h]^np.uint32(s)
cache={}
def freq(m,par):
    key=(m,par)
    if key not in cache:
        out=[]
        for z0 in np.flatnonzero(image==par):
            z=int(z0)
            n=m-z.bit_count()
            if n<0 or n%2:continue
            base=[(z>>j)&1 for j in range(22)]
            for vi in it.combinations_with_replacement(range(22),n//2):
                a=base.copy()
                for i in vi:a[i]+=2
                out.append(a)
        arr=np.array(out,dtype=np.int16).reshape((-1,22))
        cache[key]=(arr@minv,arr@maxv)
    return cache[key]
def check(m,y):
    ts=wal[:,1:]@np.asarray(y,dtype=np.int16)
    if np.any(ts%4):return 0,0
    tt=ts//4;lo,hi=freq(m,mask_odd(tt))
    # For each nonzero restricted character, all real cut contributions lie between
    # -16*cm and 0: cm is the number of distinct available true cuts in that direction.
    keep=(hi>=tt[None,1:]).all(1)&(lo<=tt[None,1:]+4*cm).all(1)
    return len(lo),int(keep.sum())
for p in (12,13):
    n=22-p
    for seed in (5,12):
        actual=[hs[(i*seed+2)%len(hs)]for i in range(n)]
        cuts=list(range(p))
        y=hit[cuts+actual].sum(0)
        assert check(n,y)[1]>0
    print("PASS two planted original-incidence targets",p)
def cases(p):
    n=22-p
    budget=2*(p-12)
    for deficit,arr in [(0,[()]),(1,((x,)for x in low1)),
                        (2,it.combinations_with_replacement(low1,2)),(2,((x,)for x in low2))]:
        if deficit>budget:continue
        sw=budget-deficit
        for special in arr:
            sp=sum((np.array(z,dtype=np.int16)for z in special),start=np.zeros(31,dtype=np.int16))
            h=n-len(special)
            unused=16*p+12*h+int(sp.sum())-310
            if sw==0:supports=[()]
            elif sw==1:supports=[(int(i),)for i in np.flatnonzero(w==1)]
            else:supports=[(int(i),)for i in np.flatnonzero(w==2)]+list(it.combinations_with_replacement(map(int,np.flatnonzero(w==1)),2))
            for pos in supports:
                if len(pos)>unused:continue
                ex=np.zeros(31,dtype=np.int16)
                for i in pos:ex[i]+=1
                ex[zero]=unused-len(pos)
                assert ex@w==sw
                yield h,10+ex-sp
for p in (12,13):
    ctr=Counter()
    for n,y in cases(p):
        ctr["raw"]+=1
        k,v=check(n,y)
        ctr["freq"]+=k
        ctr["open"]+=v
    assert ctr["raw"]=={12:1,13:606}[p] and ctr["open"]==0,ctr
    print("PASS all raw targets, without symmetry reduction:",p,dict(ctr))
print("If there are 25 planes, every noncut odd support of weight 4 occurs at most twice.")

