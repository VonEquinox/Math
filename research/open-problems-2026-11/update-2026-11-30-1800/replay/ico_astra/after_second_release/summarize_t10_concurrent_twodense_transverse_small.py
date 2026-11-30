"""Continuation of the two-concurrent-dense chart cut. True other sizes
C in {1,2}, T=2 independent reverse; canonical same vs mixed edge support."""
from replay_common import *
import argparse,json
from itertools import product,permutations
g={**globals()}
s=(R/'t10_concurrent_large_m3_canonical.py').read_text();exec(s[s.index('def bits'):s.index('X0=[]')],g)
cli=argparse.ArgumentParser();cli.add_argument('--axis',type=int,choices=[2,3],required=True)
v=cli.parse_args();m=v.axis
q=json.loads((R/f't10_concurrent_twodense_transverse_small_relax_m{m}.json').read_text())
rawcount=len(q)
L=set()
for t,n,W1,W2,W3,W4,*C in q:
    a=tuple(sum(1<<j for j,w in enumerate((W1,W2,W3,W4))if w>>i&1)for i in range(10))
    b=min(g['encode'](C,a,p)for p in (False,True))
    L.add((t,n,*b))
allAtlas=json.loads((FROZEN/'rank5_all_real_graph_zeros.json').read_text())
caps=defaultdict(lambda:defaultdict(int))
for E,M,Y in allAtlas:
    w=Y[0][-1]
    X=[j for j,v in Counter(j for e in E for j in e).items()if v>=2];Z=[mask(e)for e in E]
    Y=[]
    for k in range(len(X)+1):
        p=max(sum(z&i==z for z in Z)for i in map(mask,combinations(X,k)))
        Y.append(p)
    for k in range(1,28):
        caps[w][k]=max(caps[w][k],min(30,max(y+k-j for j,y in enumerate(Y[:k+1]))))
s0=Counter();R0=[];T0=Counter()
for t,n,a,C in sorted(L):
    h=[]
    for mm in C:
        q=15
        for i in bits(mm):q&=a[i]
        h.append(q)
    sh=[sum(bool(q>>i&1)for q in h)for i in range(4)]
    kind=int(any((q&7)==7 for q in h))
    # Both large classes need all local roots, only their union potential.
    # At a true 6-shape W20 saturation the union of two large classes would
    # have a bridge irrespective of which third class they share with.
    ab=1+sum(bool(q&3)for q in h)
    entire=1+sum(bool(q)for q in h)
    good=[]
    for w,c in caps.items():
        if w>n+1:continue
        if c[ab]<9-t or c[entire]<11:continue
        if w==20 and ab==6:continue
        if m==3 and kind==0 and w!=20:
            # Only add such a guard once the data proves the raw ceiling.
            raise RuntimeError('same-sign m3 exceeds N20 or extra slope')
        good.append(w)
        T0[kind,t,n,w]+=1
    if good:
        R0.append((kind,t,n,a,C,h,sh,good));s0[kind,t,n]+=1
print('raw',rawcount,'role-equivalence',len(L),'after true capacity',len(R0),flush=True)
print('by sign,small count,N',dict(sorted(s0.items())),flush=True)
print('scoped widths',dict(sorted(T0.items())),flush=True)
(R/f't10_concurrent_twodense_transverse_small_m{m}_stage0.json').write_text(json.dumps(R0,separators=(',',':'))+'\n')
