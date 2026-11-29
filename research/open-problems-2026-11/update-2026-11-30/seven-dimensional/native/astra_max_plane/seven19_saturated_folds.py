"""Exact loss budget on every augmented-label partition, not merely cut chains.

Every legitimate partition gives an origin-containing Boolean subcube.
If its integer hidden-sheet budget is spent by already fixed actual
hyperplanes, every remaining original row must hit it.
"""
from functools import lru_cache
from itertools import combinations
from collections import Counter
from pathlib import Path
import sys,json
import numpy as np
from seven19_partition_constraints import allfold,f
from seven19_seed_price_replay import E,CUT
from seven19_grid_twofold_checker import blocks

A=tuple(allfold())
U=(1<<64)-1
L=np.array([a&U for a,_,_,_ in A],dtype='u8')
R=np.array([a>>64 for a,_,_,_ in A],dtype='u8')
M=np.array([m for _,m,_,_ in A],dtype='u4')
C=np.array([c for _,_,c,_ in A],dtype='i2')
D=np.array([b for _,_,_,b in A],dtype='i2')

@lru_cache(maxsize=6000)
def empties(h):
    return ((np.uint64(h&U)&L)==0)&((np.uint64(h>>64)&R)==0)

@lru_cache(None)
def orig(g):
    return np.bitwise_count(M&np.uint32(g)).astype('i2')

def verify(d,b):
    P=blocks(d);assert len(P)==b
    label=[sum(1<<i for i in p)for p in P];J=[h for h in label if not h>>7&1]
    Z=[0]
    for w in J: Z += [s|w for s in Z]
    assert d==sum(1<<s for s in Z if s)

def pending(g,S,L):
    v=orig(g).copy()
    for h in S:v+=empties(h)
    left=C-v
    return [(A[k][0],int(left[k]))for k in np.flatnonzero((left>0)&(left<L))]

def guard(g,S,cold=False):
    v=orig(g).copy()
    for h in S:v+=empties(h)
    left=C-v
    if cold:B=[CUT[e]for i,e in enumerate(E)if g>>i&1]+list(S)
    if int(left.min())<0:
        k=int(left.argmin());a,p,cap,b=A[k]
        if cold:
            verify(a,b);assert sum(not h&a for h in B)==v[k] and v[k]>19-f[b-1]
        return ('arbitrary Boolean partition loses too many real sheets',str(a),b,int(v[k])),set(),[],[]
    F=set();Q4=[];Q5=[]
    for k in np.flatnonzero((left==0)|((D==5)&(v>=3))|((D==6)&(v==2))):
        a,p,cap,b=A[k]
        if cold:
            verify(a,b);assert sum(not h&a for h in B)==v[k] and cap==19-f[b-1]
        if not left[k]:F.add(a)
        if b==5 and v[k]>=3:Q4.append((a,int(v[k])))
        if b==6 and v[k]==2:Q5.append(a)
    FF=[]
    for a in sorted(F,key=lambda z:(z.bit_count(),z)):
        if not any(a&b==b for b in FF):FF.append(a)
    return None,set(FF),Q4,Q5

if __name__=='__main__':
    from seven19_seed_price_replay import oracle
    for p in sys.argv[1:]:
        Q=Counter()
        for f0 in sorted(Path(p).glob('*.json'))[:120]:
            o=json.loads(f0.read_text());g=o['g'];S=list(map(int,o['H']));G=[e for j,e in enumerate(E)if g>>j&1];B=[CUT[e]for e in G]+S
            why,S0,U4,U5=guard(g,S,True)
            Q['total']+=1
            if why:
                Q['direct']=Q['direct']+1
                continue
            source=oracle(B,G)
            Q['native bans']+=len(S0-source);Q['fourD']+=len(U4);Q['fiveD']+=len(U5)
        print(Path(p).name,dict(Q),flush=True)
