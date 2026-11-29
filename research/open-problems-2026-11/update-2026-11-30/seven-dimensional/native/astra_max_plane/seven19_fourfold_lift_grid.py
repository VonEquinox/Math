"""All maximal original rows whose restriction is a complete real 3D cut.

Four affine split parameters; exact Cramer arrangement and independent
global primitive orbit scan, compared for each of the five block shapes.
"""
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from tempfile import TemporaryDirectory
import subprocess
import numpy as np
from seven19_grid_twofold_checker import blocks,maskclass,X,wedges
from seven19_seed_price_replay import CUT
from seven19_expand_twofold import extreme
from seven19_partition_constraints import allfold
P=Path(__file__).resolve().parent

def compile(dir):
    z=Path(dir);z.mkdir(parents=True,exist_ok=True)
    for x in ('arrangement','native'):
        exe=z/x
        src=P/f'seven19_fourfold_lift_{x}.cpp'
        if not exe.is_file():
            subprocess.run(['c++','-std=c++17','-O3',src,'-o',exe],check=True)
    return z

def pointmask(d,exe):
    R=[q[0]for q in blocks(d)]
    J=[(j,q[0])for q in blocks(d)for j in q[1:]]
    assert len(R)==len(J)==4
    A=np.column_stack([X[:,i]-X[:,j]for i,j in J])
    buf=['6']
    for a,b in combinations(R,2):
        B=1-X[:,a]-X[:,b]
        buf.extend(' '.join(map(str,row))for row in np.column_stack([A,B]))
    H=unpack(exe,'\n'.join(buf)+'\n')
    C=maskclass(d)
    assert all((h&d) in C and extreme(h)for h in H)
    return H

def native(d,exe):
    o=[tuple(map(int,l.split()[:9]))for l in (P/'seven_augmented_orbits.tsv').read_text().splitlines()[1:]]
    o=[t for t in o if t!=(1,0,0,0,0,0,0,1,1)]+[(2,0,0,0,0,0,1,1,2)]
    assert len(set(o))==5235
    B=[next(j for j,q in enumerate(blocks(d))if i in q)for i in range(8)]
    d0=' '.join(map(str,B))+'\n'+str(len(o))+'\n'+'\n'.join(' '.join(map(str,t))for t in o)+'\n'
    return unpack(exe,d0)

def unpack(exe,data):
    p=subprocess.run([str(exe)],input=data,text=True,stdout=subprocess.PIPE,check=True)
    return frozenset(int(a)+(int(b)<<64)for a,b in map(str.split,p.stdout.splitlines()))

def audit(dir):
    z=compile(dir)
    S=set()
    for d,_,_,b in allfold():
        if b!=4:continue
        shape=tuple(sorted(map(len,blocks(d))))
        if shape in S:continue
        S.add(shape)
        h=pointmask(d,z/'arrangement');n=native(d,z/'native')
        C={v for v in CUT.values() if (v&d) in maskclass(d)}
        W={v for v in wedges() if (v&d) in maskclass(d)}
        tag=''.join(map(str,shape))
        (z/f'diff-{tag}.txt').write_text(f'{d} {shape}\n'+'AMBIENT ONLY\n'+'\n'.join(map(str,sorted(n-h)))+'\nARRANGEMENT ONLY\n'+'\n'.join(map(str,sorted(h-n)))+'\n')
        assert h-n==C and n-h==W and not any(extreme(x)for x in W),(shape,len(h),len(n),len(h-n),len(n-h))
        print('four-fold exact physical lift sets agree',shape,len(h&n),'maximal noncuts;',len(C),'true cut masks only in arrangement;',len(W),'standard wedges only in ambient',flush=True)
    assert len(S)==5
if __name__=='__main__':
    import sys
    if len(sys.argv)>1:audit(sys.argv[1])
    else:
        with TemporaryDirectory() as w:audit(Path(w))

@lru_cache(None)
def representatives():
    out={}
    for d,_,_,b in allfold():
        if b==4:
            out.setdefault(tuple(sorted(map(len,blocks(d)))),d)
    assert len(out)==5
    return out

_cache_dir=None

@lru_cache(maxsize=6)
def canonical_tables(d):
    global _cache_dir
    if _cache_dir is None:
        _cache_dir=TemporaryDirectory(prefix='euler-fourfold-')
    z=compile(_cache_dir.name)
    h=pointmask(d,z/'arrangement')
    n=native(d,z/'native')
    C={v for v in CUT.values()if (v&d) in maskclass(d)}
    W={v for v in wedges()if (v&d) in maskclass(d)}
    assert h-n==C and n-h==W
    return h-C

@lru_cache(maxsize=128)
def sources(d):
    T=sorted(blocks(d),key=lambda s:(len(s),s));shape=tuple(map(len,T))
    t=representatives()[shape]
    R=sorted(blocks(t),key=lambda s:(len(s),s))
    assert len(T)==4
    p=[0]*8
    for a,b in zip(R,T):
        for i,j in zip(a,b):p[i]=j
    V=[0]
    for j in p[:7]:V.extend((v|1<<j)for v in tuple(V))
    W=[min(v,255^v)for v in V]
    assert set(W)==set(range(128))
    Z=canonical_tables(t)
    def convert(h):
        q=0
        while h:
            j=(h&-h).bit_length()-1
            q|=1<<W[j];h&=h-1
        return q
    H=frozenset(convert(h)for h in Z)
    assert len(H)==len(Z) and all((h&d) in maskclass(d)for h in H)
    return H

def budget(g,S):
    from seven19_saturated_folds import A,D,orig,empties
    from seven19_seed_price_replay import E
    V=orig(g).copy()
    for h in S:V+=empties(h)
    B=[CUT[e]for i,e in enumerate(E)if g>>i&1]+list(S)
    O={}
    for j in np.flatnonzero((D==4)&(V>=4)):
        d=A[j][0];z=int(V[j]);assert z<=6
        m=maskclass(d);c=sum((h&d) in m for h in B)
        q=5+3*(z-4)-c
        if q>0:O[d]=q
    return O
