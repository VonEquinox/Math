"""Strip child 10-covers from signed, separately verified larger six-cube covers."""
from pathlib import Path
import numpy as np,scipy.optimize as so,itertools,json,sys,os
from concurrent.futures import ThreadPoolExecutor
P=Path(__file__).resolve().parent;V=[x for x in range(1,128) if x.bit_count()<=3];B=[tuple(map(int,k)) for k in sorted(''.join(str(s.count(i))for i in range(7))for s in itertools.combinations_with_replacement(range(7),5))];A=np.array([[sum(1-b[i] for i in range(7)if v>>i&1)==1 for b in B]for v in V],np.int16);idx={''.join(map(str,b)):i for i,b in enumerate(B)};DD={}
for p in list(P.glob('upper*weight1.json'))+list(P.parent.glob('cover*.json'))+[P.parent/'cert-51-0.json']+list((P.parents[1]/'astra_max_plane').glob('*.json')):
 try:
  h=json.loads(p.read_text());x=np.zeros(462,int)
  for b,n in h.items():x[idx[b]]=n
  if x.sum()>25 and min(A@x)>=10:DD[x.tobytes()]=p
 except (ValueError,TypeError,KeyError):pass
def tryit(d):
 k,p=d;x=np.frombuffer(k,dtype=int);I=np.where(x>0)[0];U=x[I];T=A[:,I];cons=so.LinearConstraint(np.vstack((T,np.ones(len(I)))),np.r_[[10]*63,25],np.r_[[np.inf]*63,25]);lp=so.linprog(np.zeros(len(I)),A_ub=-T,b_ub=np.full(63,-10),A_eq=np.ones((1,len(I))),b_eq=[25],bounds=list(zip(np.zeros(len(I)),U)),method='highs')
 if not lp.success:print(p.name,'fractional unavailable',flush=True);return
 sol=so.milp(np.zeros(len(I)),integrality=np.ones(len(I)),bounds=so.Bounds(0,U),constraints=cons,options={'time_limit':15.,'mip_rel_gap':0.,'threads':1,'random_seed':319});print(p.name,'t',sum(x),'support',len(I),'LP yes','integer status',sol.status,flush=True)
 if sol.x is not None:
  y=np.rint(sol.x).astype(int)
  if y.sum()==25 and min(T@y)>=10 and np.all(y<=U) and min(y)>=0:
   json.dump({''.join(map(str,B[j])):int(v)for j,v in zip(I,y)if v},open(P/'upper-10-25-subcover.json','w'));print('PASS! 25 subset',p,flush=True)
with ThreadPoolExecutor(3) as ex:list(ex.map(tryit,DD.items()))
