"""Independent terminal inventory: literal graph labels, GF(2) matroid ranks
instead of reachability, and direct partition order opposed to source run."""
from replay_common import *
import json
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
K=[(1<<x)^(1<<y) for x,y in K]
def rank(v):
    B=[0]*6
    for x in v:
        while x:
            j=x.bit_length()-1
            if B[j]:x^=B[j]
            else:B[j]=x;break
    return sum(x!=0 for x in B)
@lru_cache(None)
def noncoloops(fs):
    T=tuple(bits(fs));r=rank(K[i]for i in T)
    return all(rank(K[i]for i in T if i!=e)==r for e in T)

d=Counter()
for E,Z,Fs in json.loads((FROZEN/'rank5_all_real_graph_zeros.json').read_text()):
    w=Fs[0][-1]
    if w not in (20,22):continue
    M=Counter(v for e in E for v in e)
    V=tuple(v for v,n in M.items()if n>1)
    E0=[mask(e)for e in E]
    Sm=mask(V)
    allind={}
    for k in range(len(V)+1):
        for u in combinations(V,k):
            X=mask(u);T=mask(i for i,e in enumerate(E0)if e&X==e)
            allind[X]=T
    assert min(x.bit_count()+30-y.bit_count()for x,y in allind.items())==w
    if w==22:assert [x for x,y in allind.items()if x.bit_count()+30-y.bit_count()==22]==[Sm]
    for m,n in [(6,7)]+([(8,11),(7,9)]if w==20 else []):
        supp=[]
        for x,y in allind.items():
            k=x.bit_count()
            if k>m or y.bit_count()+m-k<n:continue
            assert k==m and y.bit_count()==n
            supp.append((x,y))
        d[w,m,'exact saturation']+=len(supp)
        if m==7:continue # concurrent dense 7-source local cap, not whole N19 proof.
        for X,T in supp:
            if m==6 and not noncoloops(T):continue
            d[w,m,'structural']+=1
            assert w!=20 or m!=6
            for four in combinations(bits(T),4):
                D4=mask(four);V4=0
                for v in four:V4|=E0[v]
                if V4.bit_count()!=4:continue
                assert all(sum(bool(E0[v]>>j&1)for v in four)==2 for j in bits(V4))
                if m==8:
                    T1=T^D4
                    for u in combinations(bits(T1),3):
                        D3=mask(u);U=T1^D3
                        if not noncoloops(D3|D4):continue
                        i=min(bits(U))
                        for j in bits(U^(1<<i)):
                            s1=(1<<i)|(1<<j);s2=U^s1
                            if all(noncoloops(a|b)for a,b in combinations((D3,D4,s1,s2),2)):
                                raise RuntimeError('unexpected W20 eight-shape solution')
                else:
                    D3=T^D4
                    for b in bits(V4):
                        edgeG=[(E0[i]if E0[i]&Sm==E0[i]else (1<<(len(Z)+i)))&~(1<<b)for i in range(30)]
                        d[w,m,'root squares plus b']+=1
                        U=[i for i in range(30)if not T>>i&1]
                        X0=[]
                        for i,j in combinations(U,2):
                            if (edgeG[i]|edgeG[j]).bit_count()>2:continue
                            f=(1<<i)|(1<<j)
                            if noncoloops(f|D3)and noncoloops(f|D4):X0.append(f)
                        for f,g in combinations(X0,2):
                            if not f&g and noncoloops(f|g):raise RuntimeError('unexpected W22 six-shape solution')
print('all literal independent incidence-rank saturation checks',dict(sorted(d.items())))
