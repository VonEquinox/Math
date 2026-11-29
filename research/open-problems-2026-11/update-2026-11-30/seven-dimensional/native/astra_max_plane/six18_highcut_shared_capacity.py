"""7-label native truth for the p=11/12 high-cut source hull used by 7D.

Permuting labels that fix the initial cut graph only compresses inequalities:
each original row contributes its full incidence counts on the vertex orbits.
Geometric lift safety depends on the eight-label use, not on symmetry of an
unknown 18-sheet six-dimensional cover.
"""
from pathlib import Path
from collections import defaultdict
from itertools import combinations,permutations
import sys,numpy as np
from scipy.optimize import linprog
P=Path(__file__).resolve().parent.parent/'astra_cube6/small/classes.txt'
E=list(combinations(range(7),2))
X=np.array([[(s>>i)&1 for i in range(7)] for s in range(1,64)],dtype='i2')

def orbits(g):
    G={e for i,e in enumerate(E)if g>>i&1}
    pm=[p for p in permutations(range(7))if {tuple(sorted((p[i],p[j]))) for i,j in G}==G]
    remain=set(range(1,64)); Q=[]
    while remain:
        s=min(remain)
        vals={sum(1<<p[i] for i in range(6) if s>>i&1) for p in pm}
        vals={min(v,127^v)for v in vals}
        assert vals<=remain
        remain-=vals; Q.append(sorted(vals))
    d=[max(0,7-sum((s>>i^s>>j)&1 for i,j in G)) for s in range(1,64)]
    Q=[q for q in Q if d[q[0]-1]>0]
    D=np.array([sum(d[s-1]for s in q)for q in Q],dtype='i4')
    print('G',g,'auto',len(pm),'edges',sorted(G),'positive point orbits',[(len(q),q[0],d[q[0]-1])for q in Q],flush=True)
    return pm,Q,D

def run(g):
    pm,Q,D=orbits(g)
    rows={}
    for ln in P.read_text().splitlines():
        d,w,*a=map(int,ln.split())
        if a==[0]*5+[d,d]:continue
        A=set(permutations(a))
        while A:
            b=A.pop()
            A.difference_update(tuple(b[i]for i in p)for p in pm)
            native=X@np.array(b,dtype='i2')==d
            q=tuple(sum(int(native[s-1])for s in z)for z in Q)
            rows[q]=(d,b)
    V=np.array(sorted(rows),dtype='i4')
    L=18-g.bit_count()
    r=linprog(np.r_[-D,L],np.c_[V,-np.ones(len(V),dtype='i4')],np.zeros(len(V)),
                A_eq=[np.r_[np.ones(len(D)),0]],b_eq=[1],bounds=(0,None),method='highs')
    print('joint orbit signatures',len(rows),'demand',D.tolist(),'cost gap',r.fun,flush=True)
    if r.success and r.fun<-1e-8:
        y=np.rint(r.x[:-1]*7200).astype('i4');print('CERT',y.tolist(),int(D@y),L*int(np.max(V@y)),flush=True)
    else:
        A=np.r_[V.T,np.ones((1,len(V)),dtype='i4')]
        lo=np.r_[D,L];hi=np.r_[np.full(len(D),np.inf),L]
        from scipy.optimize import milp,LinearConstraint,Bounds
        m=milp(np.zeros(len(V)),integrality=np.ones(len(V)),bounds=Bounds(0,np.inf),
               constraints=LinearConstraint(A,lo,hi),options={'time_limit':20})
        print('integer quotient result',m.status,flush=True)
        if m.x is not None:
            z=np.rint(m.x).astype('i4');assert np.all(A@z>=lo)and z.sum()==L
            print('example signature multiset',[(v,int(k),rows[v])for v,k in zip(sorted(rows),z)if k],flush=True)

if __name__=='__main__':
    for g in sys.argv[1:]:run(int(g))
