"""All exact, integer-only. Python 3 + NumPy. Columns are primitive signed physical coefficients.
Usage from this directory: python3 verify_ten_eight_two_raw.py
"""
from itertools import product, combinations_with_replacement
from functools import reduce
from math import comb, gcd
from collections import Counter
import numpy as np

def limiting_profiles(n):
    n0,*counts=n
    types=[(1,0),(0,1),(1,1)]
    aggs=[]
    for t in product(*(range(v+1) for v in counts)):
        d=tuple(v-2*i for v,i in zip(counts,t))
        h=((t[0]+t[2])%2,(t[1]+t[2])%2)
        w=(1<<n0)*reduce(lambda a,b:a*b,(comb(v,i) for v,i in zip(counts,t)),1)
        aggs.append((d,h,w))
    mx=[128,128]
    for idx in (0,1):
        allowed=[(range(t[idx],23,2) if sz else (0,)) for sz,t in zip(counts,types)]
        for mm in product(*allowed):
            if reduce(gcd,mm)!=1 or (all(counts) and 2*max(mm)!=sum(mm)):continue
            hits=Counter(); ok=set()
            for d,h,w in aggs:
                zz=sum(a*b for a,b in zip(mm,d))
                if zz==0:hits[h]+=w
                if zz%4==2:ok.add((1-h[0],1-h[1]))
            for h,total in hits.items():
                if h in ok:mx[idx]=max(mx[idx],total//2)
    return mx

def walsh(n, mx):
    n0,n1,n2,n3=n; counts=n[1:]
    A=((1<<n1)-1)<<n0|((1<<n3)-1)<<(n0+n1+n2)
    B=((1<<n2)-1)<<(n0+n1)|((1<<n3)-1)<<(n0+n1+n2)
    U=range(1024);x0=next(x for x in U if (x&A).bit_count()%2 and (x&B).bit_count()%2);Y=[0]
    for v in U:
        if (v&A).bit_count()%2 or (v&B).bit_count()%2 or v in Y:continue
        Y+=[v^u for u in Y]
    assert len(Y)==256;X=np.array(Y)^x0
    Q=np.array([(-1)**((x&j).bit_count()%2) for x in range(256) for j in range(256)],dtype=np.int16).reshape(256,256)
    Z=np.array([1-2*((x>>j)&1) for x in U for j in range(11)],np.int16).reshape(1024,11)
    L=[]
    for idx in (0,1):
        V={};seen=set();allowed=[(range(((j+1)>>idx)&1,23,2) if size else (0,)) for j,size in enumerate(counts)]
        for mm in product(*allowed):
            if reduce(gcd,mm)!=1 or (all(counts) and 2*max(mm)!=sum(mm)):continue
            ab=np.array([0]*n0+sum(([z]*m for z,m in zip(mm,counts)),[]),dtype=np.int16);c=Z@ab;zz=(c==0)
            if zz.sum()<mx[idx]:continue
            ys=np.flatnonzero(c%4==2)
            # Both zero set and which sign-flips have 2 mod4 determine every possible D trace.
            key=(zz.tobytes(),ys.tobytes())
            if key in seen:continue
            seen.add(key)
            mats=zz[ys[:,None]^X[None,:]]
            for hh in mats[mats.sum(axis=1)==mx[idx]]:V[np.packbits(hh).tobytes()]=hh
        L.append([ (Q@h.astype(np.int16))[1:] for h in V.values()])
    return L

# Binding R at cost 2/3/4/5/6 dimensions leaves respectively a real 8/7/6/5/4 cube.
cap={2:1,3:2,4:3,5:5,6:6}
nsets=0;sample=[];before=[];trials=0
for s in range(4,12,2):
 for t in range(s,12,2):
  for ix in range(max(0,s+t-11),s+1):
   if ix==s==t:continue
   n=(11-s-t+ix,s-ix,t-ix,ix); mx=limiting_profiles(n);nsets+=1
   live=[(p,q) for p in range(cap[s//2]+1) for q in range(cap[t//2]+1)
         if p+q<=cap[(s+t-ix+1)//2] and p*(mx[0]-128)+q*(mx[1]-128)>=128]
   if not live:continue
   before.append((s,t,ix));F=walsh(n,mx)
   for p,q in live:
    assert p*(mx[0]-128)+q*(mx[1]-128)==128
    # No extra (merely non-high) good of raw A/B can coexist once these high counts occur.
    assert (p==cap[s//2] or p+q==cap[(s+t-ix+1)//2]) and (q==cap[t//2] or p+q==cap[(s+t-ix+1)//2])
    def sums(f,r):return [sum((f[k] for k in sel),np.zeros(255,dtype=np.int16)) for sel in combinations_with_replacement(range(len(f)),r)]
    V,W=sums(F[0],p),sums(F[1],q);trials+=len(V)*len(W)
    num=sum(not np.any((v+w)%128) for v,w in product(V,W))
    if num:sample.append((s,t,ix,p,q,num))
assert before==[(4,4,i) for i in range(4)]+[(4,6,i) for i in range(5)]+[(6,6,i) for i in (1,2,3)]
assert sample==[(4,4,3,1,1,16),(4,6,4,0,2,10),(4,6,4,1,1,16)]
print("geometry orbits",nsets,"capacity equality orbits",len(before),"exact tuples",trials,"Walsh survivors",sample,"PASS")
