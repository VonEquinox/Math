"""Try actual 7D 19-cover constructions by lifting known 5D C6 templates.

This is constructive only: failure on the archived templates says nothing
about the completeness of the 5D template list or impossibility of the graph.
"""
from pathlib import Path
from itertools import product
from collections import Counter
import sys,json,numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from seven19_seed_price_replay import E,CUT,cube,oracle
from seven19_harmonic_budget import mass
from seven19_ad_disjoint import catalogue
A=Path(__file__).resolve().parent/'certificate_examples'
G=206598145
E0=[e for i,e in enumerate(E)if G>>i&1]
BASE=[CUT[e]for e in E0]
CY=[7,6,3,2,4,5]
BASECO=[(1,*[int(i in e) for i in range(8)]) for e in E0]
S=np.array([[s>>i&1 for i in range(8)]for s in range(1,128)],dtype='i8')

def lifts(normal,order,F):
    d,*a=map(int,normal);assert len(a)==6 and sum(a)==2*d and d>0
    c=[0]*8
    for v,r in zip(a,order):c[r]=v
    y=d-S@np.array(c);Y=sorted(set(int(k)for k,b in zip(y,S)if b[0]==1 and b[1]==0))
    Q=set(product(Y,Y))|{(r,s-r)for r,s in product(Y,Y)}|{(s-r,r)for r,s in product(Y,Y)}
    R={}
    for p,q in Q:
        z=c[:];z[0]+=p;z[1]+=q;z[7]-=p+q
        b=(S@np.array(z))==d
        h=sum(1<<(i+1)for i in np.flatnonzero(b).tolist())
        if h not in CUT.values() and mass(h)>=63 and all(h&v for v in F):
            R[h]=(d,*z)
    return sorted(R.items())

def run(output,sec=5):
    O=Path(output);O.mkdir(exist_ok=True,parents=True);sec=float(sec)
    F=oracle(BASE,E0)|{cube^h for h in CUT.values()};deficit=np.array([7-sum(h>>s&1 for h in BASE)for s in range(1,128)])
    AA,DD,_=catalogue()
    for name in ('five_C6_c7_native.json','five17_sixcycle.json'):
        P=json.loads((A/name).read_text());assert len(P)==17
        for a in range(6):
            L=CY[a:]+CY[:a]
            H=[lifts(z,L,F)for z in P[6:]]
            for i,n in enumerate(H):
                if not n:break
            else:i=-1
            if i>=0:
                print(name,a,'empty exact lift menu',i,flush=True)
                continue
            V=[(j,h,z)for j,rows in enumerate(H)for h,z in rows]
            X=np.array([[h>>s&1 for s in range(1,128)]+[int(i==j)for i in range(len(H))]
                          for j,h,z in V],dtype='i2').T
            extra=[]
            for t in set(v for _,h,_ in V if h in AA for v in [AA[h]])&set(w for _,h,_ in V if h in DD for w in [DD[h]]):
                for (j,h,z),(k,r,s) in product(V,V):
                    if j==k or AA.get(h)!=t or DD.get(r)!=t:continue
                    x=np.array([int((t0==j and m==h) or (t0==k and m==r))for t0,m,c in V],dtype='i2')
                    extra.append(x)
            lo=np.r_[deficit,np.ones(11),-np.inf*np.ones(len(extra))];hi=np.r_[[np.inf]*127,np.ones(11),np.ones(len(extra))]
            X=np.vstack([X,extra]) if extra else X
            m=milp(np.zeros(len(V)),integrality=np.ones(len(V)),bounds=Bounds(0,1),
                   constraints=LinearConstraint(X,lo,hi),options={'time_limit':sec})
            print(name,a,'original menus',list(map(len,H)),'status',m.status,flush=True)
            if m.x is not None:
                r=np.rint(m.x).astype('i2');assert min(X@r-lo)>=0 and min(hi-X@r)>=0
                z=BASECO+[v[2]for j,v in zip(r,V)if j];q=np.array(z);cover=(S@q[:,1:].T==q[:,0]).sum(axis=1)
                assert len(z)==19 and min(cover)>=7
                (O/'TRUE19.json').write_text(json.dumps(dict(g=G,normal_augmented=z,native_height=cover.tolist()),separators=(',',':'))+'\n')
                print('TRUE 19-plane 7-fold witness',dict(Counter(cover.tolist())),flush=True)
                return

if __name__=='__main__':
    run(*sys.argv[1:])
