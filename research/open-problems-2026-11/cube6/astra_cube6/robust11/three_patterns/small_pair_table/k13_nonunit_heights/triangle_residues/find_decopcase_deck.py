from pathlib import Path
from itertools import combinations,combinations_with_replacement,permutations
from collections import Counter
import sys,numpy as np,warnings,json
from scipy.optimize import milp,Bounds,LinearConstraint
warnings.filterwarnings('ignore');P=Path(__file__).resolve().parent;I=tuple(range(7));q=(0,1);S=[(i,)for i in I]+list(combinations(I,2))+list(combinations(I,3));types=[(5,),(4,1),(3,2),(3,1,1),(2,2,1),(2,1,1,1),(1,)*5]
rty=lambda a:types.index(tuple(sorted([1-x for x in a if x!=1],reverse=True)))
R={tuple(1-a.count(i)for i in I)for a in combinations_with_replacement(I,5)}
for gn in ['s2s5','s5','s2c5','c5','v4','c3','c2']:
 if gn=='s2s5':G=[a+b for a in permutations(q)for b in permutations(I[2:])]
 if gn=='s5':G=[q+b for b in permutations(I[2:])]
 if gn=='c5':G=[q+tuple(2+(i+k)%5 for i in range(5))for k in range(5)]
 if gn=='s2c5':G=[a+tuple(2+(i+k)%5 for i in range(5))for k in range(5)for a in permutations(q)]
 if gn=='v4':G=[a+b+(4,5,6)for a in permutations(q)for b in permutations((2,3))]
 if gn=='c3':G=[q+tuple(2+(i+k)%3 for i in range(3))+(5,6)for k in range(3)]
 if gn=='c2':G=[a+(2,3,4,5,6)for a in permutations(q)]
 pool=R.copy();rows=[]
 while pool:
  v=min(pool);o={tuple(v[g[i]]for i in I)for g in G};pool-=o;rows.append(sorted(o))
 C=np.array([[sum(sum(v[i]for i in t)==1 for v in o)for o in rows]+[-1]for t in S]);J=len(rows)+1;w=np.array([len(o)for o in rows]+[0]);y=np.array([len(o)*(rty(o[0])==5)for o in rows]+[0]);E=np.array([len(o)*(rty(o[0])in(0,2,3,4))for o in rows]+[0]);period=np.array([int(all(rty(v)==6 for v in o))*len(o)for o in rows]+[0]);dc=np.array([len(o)*(rty(o[0])==3)for o in rows]+[0]);ec=np.array([len(o)*(rty(o[0])==4)for o in rows]+[0]);M=np.vstack([C,y,E,dc,ec]);lo=[-5 if t==q else 0 for t in S]+[0,0,1,1];up=[99 if len(t)==3 else -5 if t==q else 0 for t in S]+[15,20,5,5];cost=w*0.01+E*0.33+np.eye(1,J,J-1).ravel();Z=milp(cost,integrality=np.ones(J),bounds=Bounds(0,np.array([45]*(J-1)+[80])),constraints=LinearConstraint(M,lo,up),options={'threads':1,'time_limit':10,'mip_rel_gap':.05})
 print('bounded positive-only C5 control search',gn,Z.message,flush=True)
 if Z.x is None:continue
 x=np.rint(Z.x).astype(int);H=[r for v,o in zip(x,rows)for _ in range(v)for r in o];k=x[-1];t=lambda h:sum(sum(r[i]for i in h)==1 for r in H);assert all(t(v)==k if len(v)==1 or len(v)==2 and v!=q else t(v)==k-5 if v==q else t(v)>=k for v in S)
 V=[k,k-5,*[sum(rty(r)==i for r in H)for i in range(7)]];W=[t(g)-k+sum(rty(r)in(3,4)and all(r[i]<=0 for i in g)for r in H)for g in S if len(g)==3]
 print('REAL P=0 δ=5, parameters',V,'minimal searched upper only',len(H),'W',sum(W),flush=True);(P/'plant-p0delta5de.native').write_text(''.join(' '.join(map(str,h))+'\n'for h in H));(P/'plant-p0delta5de.jobs').write_text('p0delta5 '+' '.join(map(str,V))+'\n');(P/'plant-p0delta5de.fullstate').write_text('leaf '+str(sum(W))+' orbit 1 signal '+' '.join(str(t[0]*100+t[1]*10+t[2])+':'+str(v)for t,v in zip(S[28:],W)if v)+'\n');break

