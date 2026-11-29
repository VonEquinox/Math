'''Rank drop from nonfull vertex circuits and exact target antipodes. Whole family of all-full proofs extends unchanged whenever the omitted local constraints were redundant.'''
from gale_full_vertex_space import *
from positive_orbits import vs
from construct_ico import neg
from collections import defaultdict
from fractions import Fraction
def info(n=30):
 S=load(False);m=len(S);B=[];A=[]
 for j in range(n):
  J=[i for i in range(m)if S[i][j]==O];B.append(sum(1<<i for i in J));K=ker(list(zip(*[S[i]for i in J])));assert len(K)==1
  w=[O]*m
  for i,x in zip(J,K[0]):w[i]=x
  A.append(w)
 K=list(zip(*ker(list(zip(*A)))));assert len(K[0])==5;return S,B,A,K
def go():
 S,B,A,K=info();p=65521;phi=6009
 def vf(y):a,b=map(Fraction,y);return(a.numerator*pow(a.denominator,-1,p)+phi*b.numerator*pow(b.denominator,-1,p))%p
 H=[[vf(y)for y in k]for k in K];idx={};reps=[]
 for j,r in enumerate(H):
  v=pow(next(x for x in r if x),-1,p);t=tuple(x*v%p for x in r)
  if t not in idx:idx[t]=j;reps.append(j)
  else:assert vs[idx[t]]==tuple(neg(x)for x in vs[j]);assert len(ref([K[idx[t]],K[j]])[0])==1
 assert len(reps)==15;D=defaultdict(list);small=[]
 for l in range(3,7):
  for c in combinations(reps,l):
   if any(set(w)<=set(c) for w in small):continue
   ff=np.array([H[s]for s in c],dtype=np.int64);rr=0
   for h in range(5):
    t=next((v for v in range(rr,l)if ff[v,h]),None)
    if t is None:continue
    ff[[rr,t]]=ff[[t,rr]];a=ff[rr].copy()*pow(int(ff[rr,h]),-1,p)%p;ff[rr+1:]=(ff[rr+1:]-ff[rr+1:,h,None]*a)%p;rr+=1
   if rr<l:
    q=len(ref([K[s]for s in c])[0]);assert q==rr;D[l].append(c)
  small+=D[l]
 print('local relation matrix rank 25, dual stress rows rank 5; projective classes 15 precisely the 15 antipodal pairs. Minimal dependences without antipodes:',{l:len(v)for l,v in D.items()},'examples',{l:v[0]for l,v in D.items()if v},flush=True);(here/'gale_partial_stress_circuits.json').write_text(json.dumps(D,separators=(',',':'))+'\n')
if __name__=='__main__':go()
