"""A positive-only search in target space. Start from the genuine h=5 native vector, not its W lift or its ordered sheets. Root raw coefficients are checked on 128 points before saving."""
from pathlib import Path
from itertools import combinations,combinations_with_replacement,permutations
from collections import Counter,defaultdict
import sys,json,random,numpy as np,warnings,itertools
from scipy.optimize import milp,Bounds,LinearConstraint
warnings.filterwarnings('ignore');p=Path(__file__).resolve().parent;rr=random.Random(8965);I=range(7);EE=list(combinations(I,2));TT=list(combinations(I,3));SS=[(i,)for i in I]+EE+TT;q=(0,1);h0=5;k=13
H=[tuple(map(int,l.split()[1:]))for l in(p.parent.parent/'height_spectrum/h5.txt').read_text().splitlines()[1:]];ty=[(5,),(4,1),(3,2),(3,1,1),(2,2,1),(2,1,1,1),(1,)*5];R=[tuple(1-v.count(i)for i in I)for v in combinations_with_replacement(I,5)];tu=lambda r:ty.index(tuple(sorted([1-x for x in r if x!=1],reverse=True)));ind=np.array([tu(r)for r in R]);A=np.array([[sum(r[i]for i in t)==1 for r in R]for t in SS],int);cols=np.array([R.index(r)for r in H]);orig=A[:,cols].sum(1);assert orig[7]==5 and min(orig[8:])>=13 and all(orig[:7]==13);pe=orig[7:28]-13;pe[0]=0;t=orig[28:]-13;P=int(sum(pe));T=int(sum(t));J=json.loads((p/'surplus-h6-h7-ordered.json').read_text());OUT=defaultdict(list)
for _,name,pars,indices,pc,tr in J:
 _,kk,h,a,b,c,d,e,y,z=pars
 if name.endswith('_0')and pc==P and tr==T-2*(h-h0):OUT[h].append(tuple(pars[3:]))
K=np.array([[int(i in e)for e in EE]for i in I]);M=np.array([[int(i in e)for e in TT]for i in I]);deg=K@pe;occ=np.array([sum(r==h for h in H)for r in R]);cA=np.vstack((A,np.array([(ind==i).astype(int)for i in range(7)])))
vR=range(len(R));special=np.array([r.index(-4)if tu(r)==0 else r.index(0)if tu(r)in(1,4)else -1 for r in R]);uR=np.array([r.index(-2)if tu(r)==2 else -1 for r in R]);vR0=np.array([r.index(-1)if tu(r)==2 else -1 for r in R])
def acc(U,e,c,b):
 neg=sum(max(0,-v)for v in U)
 if neg>c:return False
 return sum(max(0,(v+c)//2)for v in U)>=e and all(v<=b+2*e+c and v>=-c for v in U)
V=defaultdict(list);tot=0
for h in [6,7]:
 s=h-5;pool=[j for j in range(35)for n in range(t[j])];ch=list(set(combinations(pool,2*s)));rr.shuffle(ch)
 # Low perturbation of one ordinary pair via a move on labelled marked edges keeps P unchanged; separate whole searches.
 changes=[None]+[(i,j) for i in range(1,21)if pe[i] for j in range(1,21)if i!=j]
 for xi,X in enumerate(changes):
  px=pe.copy()
  if X:px[X[0]]-=1;px[X[1]]+=1
  pdeg=K@px
  for sub in ch[:(99999 if xi==0 else(135 if h==6 else 80))]:
   tb=t.copy()
   for j in sub:tb[j]-=1
   assert min(tb)>=0;td=M@tb
   for sh in OUT[h]:
    a,b,c,d,e,y,z=sh;C=130-a-5*c-6*e-3*y-6*z;K0=pdeg-td-np.array([13-h if i in q else 0 for i in I])-C;AA=K0%5
    if sum(AA)>a or(a-sum(AA))%5:continue
    for ad in combinations_with_replacement(I,int(a-sum(AA))//5):
     ac=AA.copy()
     for i in ad:ac[i]+=5
     assert sum(ac)==a;U=(K0-ac)//5
     if not acc(U,e,c,b):continue
     key=(h,sh,tuple(ac),tuple(U),tuple(tb),tuple(px));prio=(xi!=0)*1.4+rr.random()*5+0.13*(a+b+c+d+e)+sum(abs(v)for v in U)*0.025
     V[h].append((prio,key))
print('unfiltered lower targets P,T_orig',P,T,'shape families',{h:len(g)for h,g in OUT.items()},'exact linear local-compatible candidates',{h:len(g)for h,g in V.items()},flush=True)
stats=Counter();seen=set();G=sorted(V[6]+V[7]);full=[]
for _,key in G:
 h,sh,ac,U,tb,px=key
 if key in seen:continue
 seen.add(key);a,b,c,d,e,y,z=sh;Htar=list(orig[:7])+[h if i==0 else 13+px[i]for i in range(21)]+[13+v for v in tb]+list(sh);bound=np.array([sh[i]for i in ind]);lb=np.zeros(462)
 for r in range(462):
  j=ind[r]
  if j==0:lb[r]=bound[r]=ac[special[r]]
  if j==1:bound[r]=min(b,max(0,U[special[r]]+c))
  if j==4:bound[r]=min(e,max(0,(U[special[r]]+c)//2))
  if j==2 and (U[uR[r]]<1-(c-1) or U[vR0[r]]>b+2*e+c-2+1):pass
 # Lazy measureable positive heuristic, no false impossibility claim. Bound only truly necessary capacity.
 per=1.5 if len(seen)<60 else .75;cost=np.array([(.02+rr.random()*.1)-(1 if occ[i] else 0)for i in range(462)]);op=milp(cost,integrality=np.ones(462),bounds=Bounds(lb,bound),constraints=LinearConstraint(cA,Htar,Htar),options={'threads':1,'time_limit':per,'mip_rel_gap':.1})
 stats[op.status]+=1
 if op.x is not None:
  pz=np.rint(op.x).astype(int);sol=[v for r,n in enumerate(pz)for v in [R[r]]*int(n)];assert len(sol)==32 and list(cA@pz)==Htar and all(sum(z)==2 for z in sol);calc=lambda s:sum(sum(z[i]for i in I if s>>i&1)==1 for z in sol);assert all(calc(s)==0 if s in(0,127)else calc(s)==h if s in(3,124)else calc(s)>=13 for s in range(128));(p/'construct-localmark-true.rows').write_text('TRUE 13 32 native k=13 mark=3 h='+str(h)+'\n'+''.join(' '.join(map(str,v))+'\n'for v in sol));print('VERIFIED height',h,'at',len(seen),flush=True);break
 if len(seen)%25==0:print('selected-mip-probe',len(seen),stats,'positive-only',flush=True)
 if len(seen)>=1500:break

