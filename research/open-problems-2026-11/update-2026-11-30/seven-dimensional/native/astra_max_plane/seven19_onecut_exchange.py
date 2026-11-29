"""One true cut + arbitrary true support instead of two existing noncuts."""
from pathlib import Path
from functools import lru_cache
import subprocess,ctypes,json,sys
from tempfile import TemporaryDirectory
from itertools import combinations
import numpy as np
from seven19_seed_price_replay import E,CUT
from seven19_promotion_tree import orbit

U=(1<<64)-1
P=Path(__file__).resolve().parent
@lru_cache(None)
def blocked(g,other7):
    assert g.bit_count()in(6,7)
    if g.bit_count()==7:return (1<<28)-1
    valid=set().union(*(orbit(g0)for g0 in other7))
    return sum(1<<i for i in range(28)if g>>i&1 or (g|1<<i) not in valid)

class Check:
    def __init__(self,work):
        w=Path(work);w.mkdir(exist_ok=True,parents=True);p=w/'native-onecut-exchange.so'
        if not p.exists():
            subprocess.run(['c++','-std=c++17','-O3','-fPIC','-shared',P/'seven19_onecut_exchange.cpp','-o',p],check=True)
        self.lib=ctypes.CDLL(str(p.resolve()))
        U64=np.ctypeslib.ndpointer(dtype=np.uint64,flags='C_CONTIGUOUS')
        I32=np.ctypeslib.ndpointer(dtype=np.int32,flags='C_CONTIGUOUS')
        self.lib.check_pairs.argtypes=[ctypes.c_int,U64,ctypes.c_int,U64,ctypes.c_uint,I32]
        self.lib.check_pairs.restype=None

    def go(self,S,V,ban):
        p=lambda v:np.array([[h&U,h>>64]for h in v],dtype='u8')
        r=np.empty(len(V),dtype='i4')
        self.lib.check_pairs(len(S),p(S),len(V),p(V),ban,r)
        return r

def independent(h,k,e,p=257):
    C=CUT[E[e]];I=h&k
    if I&~C:return False
    R=((h|k)&~C)|I;B={}
    while R:
        q=R&-R;R^=q
        v=q.bit_length()-1;a=[v>>j&1 for j in range(7)]+[1]
        for j in range(7):
            if not a[j]:continue
            if j not in B:
                z=pow(a[j],-1,p);B[j]=[z*x%p for x in a];break
            z=a[j];a=[(x-z*y)%p for x,y in zip(a,B[j])]
        else:
            if a[-1]:return False
    return True

if __name__=='__main__':
    from collections import Counter
    from seven19_adaptive_first import system
    from seven19_seed_price_replay import oracle,cube
    from seven19_harmonic_budget import minimum
    with TemporaryDirectory()as w:
        ck=Check(w)
        for p in sys.argv[1:]:
            Q=Counter();ff=sorted(Path(p).glob('*.json'))[:48]
            for f in ff:
                a=json.loads(f.read_text());g=a['g'];S=[int(q)for q in a['H']]
                if g.bit_count()!=7:continue
                mask=blocked(g,());G=[e for i,e in enumerate(E)if g>>i&1];B=[CUT[e]for e in G]+S
                F=oracle(B,G)|{cube^v for v in CUT.values()};V=system(g,S,'grid',F,minimum(S),False,True)
                r0=ck.go(S[:-1],S[-1:],mask) if len(S)>=2 else []
                if len(r0)and r0[0]>=0:
                    i,e=divmod(int(r0[0]),28);assert independent(S[i],S[-1],e)
                    Q['contradiction existing pairs']+=1
                if not V:continue
                C=V[3];r=ck.go(S,C,mask);Q['candidate before']+=len(C)
                Q['candidate cut exchange']+=sum(r>=0)
                for k,n in zip(C,r):
                    if n>=0:
                        i,e=divmod(int(n),28);assert independent(S[i],k,e)
                if any(r>=0):Q['nodes helped']+=1
            print(Path(p).name,len(ff),dict(Q),flush=True)
