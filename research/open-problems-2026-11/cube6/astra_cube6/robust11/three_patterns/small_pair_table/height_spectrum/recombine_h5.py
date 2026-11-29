"""Constructive only: release bounded subdecks in all marked-label images of actual h=5 optimum; positive results verified and written. No NO claim."""
from pathlib import Path
from itertools import permutations,combinations_with_replacement
from collections import Counter
import numpy as np,random,json,sys,warnings
from scipy.optimize import milp,Bounds,LinearConstraint
warnings.filterwarnings('ignore');p=Path(__file__).resolve().parent;G=[x+y for x in permutations(range(2))for y in permutations(range(2,7))];C=[tuple(1-u.count(i)for i in range(7))for u in combinations_with_replacement(range(7),5)];cid={c:i for i,c in enumerate(C)};h5=[tuple(map(int,s.split()[1:]))for s in (p/'h5.txt').read_text().splitlines()[1:]];A0=np.array([cid[c]for c in h5]);assert len(A0)==32;H=np.array([[int(sum(c[i]for i in range(6)if v>>i&1)==1)for c in C]for v in range(64)],int);tar=np.array([0]+[6 if s==3 else 13 for s in range(1,64)]);v0=H[:,A0].sum(1);sng=[1,2,4,8,16,32,63];assert v0[3]==5 and min(v0[s]for s in range(1,64)if s!=3)>=13
r=random.Random(int(sys.argv[1])if len(sys.argv)>1 else 35234);D=[np.array([cid[tuple(c[i]for i in g)]for c in h5])for g in G];base=set(x for d in D for x in d);newpool=set(range(462))-base;alltypes=Counter(tuple(sorted(c))for c in h5);seedtype={x for x,c in enumerate(C)if tuple(sorted(c))in alltypes};num=int(sys.argv[2]) if len(sys.argv)>2 else 600;print('known group orbit',len(D),'union rows',len(base),len(seedtype),flush=True)
for i in range(num):
 W=D[r.randrange(240)]
 if i in (0,1,2):R=list(range(32))
 else:R=r.sample(range(32),r.choice([7,8,9,10,12,14,16,18,22,25,27,32]))
 K=np.delete(A0,R);q=len(R);tar0=tar-H[:,K].sum(axis=1);kind=i%8
 candidates=set(A0)|set(W)
 if i<3:candidates=[base,seedtype,set(range(462))][i]
 elif kind==1:candidates|=set(D[r.randrange(240)])
 elif kind==2:candidates|=base
 elif kind==3:candidates|=base|set(r.sample(sorted(newpool),20))
 elif kind==4:candidates|=set(r.sample(range(462),65))
 elif kind==5:candidates|=seedtype
 elif kind==6:candidates|=set(r.sample([j for j in range(462)if H[3,j]],min(30,sum(H[3]))))
 elif kind==7:candidates|=set(range(462))
 Z=list(sorted(candidates));B=H[:,Z];Hlo=max(0,int(tar0[3]));T=np.vstack((B[1:],np.ones(len(Z),int),B[sng].sum(0),10*B[sng].sum(0)+2*B[3]));L=np.array(list(tar0[1:])+[q,91-v0[sng].sum()+H[sng][:,A0[R]].sum(),910-10*H[sng][:,K].sum()-2*H[3,K].sum()]);U=np.array([32]*63+[q,93-H[sng][:,K].sum(),945-10*H[sng][:,K].sum()-2*H[3,K].sum()]);ub=np.full(len(Z),q)
 # fixed-cardinality makes an objective only a construction heuristic
 cost=np.array([r.random()*.001-(.3 if j in set(W)else 0)-.04*H[3,j]for j in Z]);opt=milp(cost,integrality=np.ones(len(Z)),bounds=Bounds(0,ub),constraints=LinearConstraint(T,L,U),options={'threads':1,'time_limit':8 if i<3 else r.choice([.3,.5,.9,1.4,2.7]),'mip_heuristic_effort':.6,'mip_rel_gap':1})
 if opt.x is not None:
  z=np.rint(opt.x).astype(int);S=list(K)+[j for j,n in zip(Z,z)for _ in range(n)];vv=H[:,S].sum(1);assert len(S)==32 and all(vv>=tar) and vv[0]==0
  out=p/f'recombine-atleast6-h{vv[3]}.json';out.write_text(json.dumps(dict(k=13,m=32,actual_h=int(vv[3]),hits=list(map(int,vv)),planes=[[1,C[j]]for j in S],iteration=i),separators=(',',':')));print('VERIFIED',out,Counter(vv),flush=True);break
 if i<5 or i%25==0:print('attempt',i,q,len(Z),opt.status,flush=True)
