"""Use all A/D support marks, not just their net count, in ambient Walsh bounds."""
from pathlib import Path
from itertools import accumulate
from collections import Counter
import sys
import numpy as np
from seven19_layers import signatures
from verify_seven17_nocut import A0,D0,ft,f8

def go(inroot,outroot):
    p=Path(inroot);o=Path(outroot);o.mkdir(exist_ok=True,parents=True)
    H=signatures()
    assert H[A0]==[(1,-1,0,0,0,0,1,1,1)]
    assert H[D0]==[(2,0,0,0,0,1,1,1,1)]
    T=[tuple(map(int,l.split()[:4]))for l in(p/'tab').read_text().splitlines()]
    assert set(T)==set(H) and len(T)==len(H)
    aa,dd=T.index(A0),T.index(D0)
    P=[];M=[]
    for v in T:
        cur=[ft(row[1:])for row in H[v]]
        zz=[list(accumulate(sorted(t,reverse=True)))for t in cur]
        z2=[list(accumulate(sorted((-x for x in t),reverse=True)))for t in cur]
        P.append(np.max(zz,axis=0));M.append(np.max(z2,axis=0))
    P=np.array(P,dtype='i4');M=np.array(M,dtype='i4')
    assert np.array_equal(P,np.array([list(map(int,l.split()[9:79]))for l in(p/'tab').read_text().splitlines()]))
    K=np.arange(1,71)
    for k in range(6,9):
        fi=p/f'P{k}.tsv';f=(o/f'P{k}.tsv').open('w');cnt=Counter();freq=Counter()
        for line in fi.read_text().splitlines():
            if '|' not in line:raise ValueError('incomplete original profile table')
            l,r=line.split('|');e=tuple(map(int,l.split()));E=sum(e)
            q=[tuple(map(int,t.split(':')))for t in r.split()]
            ss=dict(q);a,d=ss.get(aa,0),ss.get(dd,0)
            assert sum(ss.values())==19-k
            cnt['input']+=1
            idx=[i for i,n in q if i not in (aa,dd)]
            mm=np.array([ss[i]for i in idx],dtype='i4')
            if a:
                cap=mm@P[idx];u=K[(cap>=K*(41-E)) & (cap+K*(7+E)>=48*a)]
                if not len(u):cnt['A absent']+=1;continue
            else:u=[0]
            if d:
                cap=mm@M[idx];v=K[(cap>=K*(55-E)) & (cap+K*(E-7)>=48*d)]
                if not len(v):cnt['D absent']+=1;continue
            else:v=[0]
            if min(u)+min(v)>70:
                cnt['disjoint placement absent']+=1
                continue
            cnt['remaining']+=1;freq[(a,d)]+=1
            f.write(line+'\n')
        f.close()
        print(k,dict(cnt),'A/D multiplicity remaining',sorted(freq.items()),flush=True)

if __name__=='__main__':
    go(*sys.argv[1:])
