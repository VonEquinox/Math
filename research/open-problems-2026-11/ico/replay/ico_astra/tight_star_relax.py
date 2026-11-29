'''Actual rank-one min-ratio stars on every H3-orbit of maximal support rectangles. A rigorous fractional feasible upper <=11 would be a barrier for ANY one-factor-tight 0.5/1 weighted LP bound even if all higher private circuits included.'''
from aggregate_orbits import *
from fractions import Fraction as Q
from functools import cmp_to_key
from residual_screen import div
import scipy.sparse as sp
def produce():
 S=load(False);vals=sorted(set(v for r in S for v in r if v!=O));rat=sorted({div(x,y)for x in vals for y in vals},key=cmp_to_key(lambda x,y:sign(sub(x,y))));idx={x:i for i,x in enumerate(rat)};L=len(vals);M=[[idx[div(x,y)]for y in vals]for x in vals];v={x:i for i,x in enumerate(vals)};X={p:k for k,(_,_,A)in enumerate(orbs)for p in A};data=np.load(RFILE);rr=data['reps'];D=[]
 with open('/tmp/ico_stars.dat','w')as f:
  print(len(rr),file=f);print(*(v.get(q,-1)for r in S for q in r),file=f);print(*(X.get((i,j),-1)for i in range(32)for j in range(30)),file=f);print(*(a for r in M for a in r),file=f)
  for i,(b,c,sz)in enumerate(rr):print(int(b),int(c),file=f)
def solve():
 d=np.load(RFILE)['sizes'].astype(float);raw=np.fromfile('/tmp/ico_starcounts.bin',dtype=np.int16).reshape(-1,10);A,idx=np.unique(raw,axis=0,return_index=True);print('actual achievable candidate tight stars, all',len(raw),'distinct contribution vectors',len(A),flush=True)
 S=set(np.argmax(A,axis=0).tolist());B=np.array(list(sorted(S)))
 for it in range(80):
  z=linprog(-2*d,A_ub=A[B],b_ub=np.ones(len(B)),bounds=(0,None),method='highs');assert z.success;load=A@z.x;peak=max(load);lo=-z.fun/peak
  print('round',it,'active',len(B),'dual-lower/upper against these actual stars only',lo,-z.fun,flush=True)
  if peak<1+1e-9 or -z.fun<11-1e-7:break
  ords=np.argsort(-load);add0=[k for k in ords[:120]if load[k]>1+1e-9 and k not in S];assert add0;S.update(add0);B=np.array(sorted(S))
 pr=-z.ineqlin.marginals;xx=[(int(B[i]),Q(float(a)).limit_denominator(10**7))for i,a in enumerate(pr)if a>1e-9]
 # Normalize by the worst exact deficit if rational reconstruction is approximate. Feasible upper even on degeneracy.
 scale=max(Q(2*int(d[i]),1)/sum(t*int(A[k,i])for k,t in xx)for i in range(10));cost=sum(t for k,t in xx)*scale
 o={'total':[str(cost.numerator),str(cost.denominator)],'patterns':[{'raw_index':int(idx[k]),'weight':str(t*scale),'counts':list(map(int,A[k]))}for k,t in xx]}
 (here/'tight_star_primal.json').write_text(json.dumps(o,indent=1)+'\n');print('Constructed exact H3-averaged fractional feasible solution weight',cost,float(cost),'active',len(xx),flush=True)
if __name__=='__main__':
 if len(sys.argv)==1 or sys.argv[1]=='prep':produce()
 else:solve()
