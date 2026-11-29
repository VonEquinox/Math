"""Positive native search in subgroups of the two-hole stabilizer, including interchange of the two forbidden projective vertices; failed or interrupted MILPs have no negative meaning."""
from pathlib import Path
from itertools import permutations,product
from functools import reduce
from math import gcd
from collections import Counter
import json,sys,numpy as np,random,warnings
from scipy.optimize import milp,LinearConstraint,Bounds
warnings.filterwarnings('ignore');D=Path(__file__).resolve().parent;P=D.parent;F=P/'positive_real_spectrum';k,m,ts=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]);R=60*m-145*k;fn=F/f'strict-k{k}-m{m}.json'
G0=list(map(lambda L:[tuple(v)for v in L],json.loads((D/'marked-groups.json').read_text())));ident=tuple(range(7));V=[v for v in range(1,64)if v!=3];ss=[1,2,4,8,16,32,63];dq=np.zeros((64,7),int)
for s in range(64):dq[s]=[(s>>i)&1 for i in range(7)]
w0=np.array([0 if i==0 else(0,10,2,1)[min(i.bit_count(),7-i.bit_count())]for i in range(64)],int);w1=w0[np.arange(64)^3]
qset=set()
for line in Path(sys.argv[4]).read_text().splitlines():
 v=list(map(int,line.split()));dd=v[0];cc=tuple(sorted(v[1:7]+[2*dd-sum(v[1:7])]));qset.add((dd,cc))
rows=[];losses=[]
for d,c in sorted(qset):
 wh=60-(dq@c==d)@w0
 if wh>R:continue
 for t in set(permutations(c)):
  if sum(t[:2])==d:continue
  vv=(dq@t==d);lq=60-vv@w1
  if lq<=R:rows.append((d,t));losses.append((wh,lq))
idx={r:i for i,r in enumerate(rows)};B=(dq@np.array([c for d,c in rows]).T==np.array([d for d,c in rows])).astype('i1');loss=np.array(losses);print('strict true pool',len(rows),'double-unit',int((loss.sum(1)==0).sum()),flush=True)
def sw(d,c):
 d-=c[0]+c[1];u=(-c[0],-c[1])+c[2:];v=gcd(d,reduce(gcd,u));v*=1 if d>0 else-1
 return(d//v,tuple(x//v for x in u))
tau=[idx[sw(*r)]for r in rows];assert all(tau[tau[j]]==j for j in range(len(rows)))and (B[:,tau]==B[np.arange(64)^3]).all()
def mu(a,b):return tuple(a[i]for i in b)
def closure(gens):
 q={ident:0};Q=[ident];out=True
 for u in Q:
  for h,b in gens:
   n=mu(u,h);t=q[u]^b
   if n not in q:q[n]=t;Q.append(n)
   elif q[n]!=t:out=False
 return q,out
def lifts(G): 
 gen=[];q={ident:0}
 for g in G:
  if g not in q:gen.append(g);q,_=closure(list(zip(gen,[0]*len(gen))))
 assert set(q)==set(G)
 yield [(g,t)for g in G for t in(0,1)],'full'
 for a in product((0,1),repeat=len(gen)):
  if not any(a):continue
  q,y=closure(list(zip(gen,a)))
  if y:yield list(q.items()),''.join(map(str,a))
def move(s,g,t):
 if t:s^=3
 v=sum(1<<g.index(i)for i in range(6)if s>>i&1);return min(v,127^v)
def att(v):return int((v[0],v[1])==(0,0))
def calc(I,G,nm):
 seen=set();O=[]
 for j,(d,c)in enumerate(rows):
  if j in seen:continue
  T={idx[d,tuple(c[v]for v in g)]for g,h in G if not h};T.update(tau[idx[d,tuple(c[v]for v in g)]]for g,h in G if h);seen.update(T)
  if len(T)<=m and max(loss[list(T)].sum(0))<=R:O.append(sorted(T))
 ok=[];seen=set()
 for s in V:
  if s in seen:continue
  ok.append(s);seen.update(move(s,g,t)for g,t in G)
 L=np.array([len(o)for o in O]);W=np.array([B[:,o].sum(1)for o in O],int).T;LL=np.array([loss[o].sum(0)for o in O]).T;ss1=[v^3 for v in ss]
 assert max(abs(W[3]))==0 and max(abs(W[0]))==0
 T=np.vstack((W[ok],L,LL,W[ss].sum(0),W[ss1].sum(0),10*W[ss].sum(0)+LL[0],10*W[ss1].sum(0)+LL[1]))
 low=[k]*len(ok)+[m,0,0,7*k,7*k,70*k,70*k];high=[m]*len(ok)+[m,R,R,7*k+R//10,7*k+R//10,70*k+R,70*k+R]
 good=0
 for mod in [(None,None)] + ([(la,la)for la in(0,10,12,20)]if I in (49,47,32,40,7)and len(O)<550 else[]):
  lb=low.copy();hb=high.copy()
  if mod[0]!=None:lb[-6]=hb[-6]=lb[-5]=hb[-5]=mod[0]
  ax=milp(np.random.default_rng(I+len(O)).random(len(O))*1e-8,integrality=np.ones(len(L)),bounds=Bounds(0,m//L),constraints=LinearConstraint(T,lb,hb),options={'threads':1,'time_limit':ts,'mip_rel_gap':0,'mip_heuristic_effort':.5})
  if ax.x is not None:
   z=np.rint(ax.x).astype(int);Q=[rows[j]for c,o in zip(z,O)for _ in range(c)for j in o];v=[sum(sum(c[i]for i in range(6)if s>>i&1)==d for d,c in Q)for s in range(64)];assert len(Q)==m and v[0]==v[3]==0 and min(v[i]for i in V)>=k;fn.write_text(json.dumps(dict(k=k,m=m,actual_h=0,planes=Q,hits=v,group=f'forbidden pair interchange, subgroup {I}/{nm}'),separators=(',',':')));print('TRUE',I,nm,Counter(v[i]for i in V),flush=True);sys.exit()
  if ax.status==2:good+=1;break
 print('G',I,nm,len(G),len(O),len(ok),good,flush=True)
def post(i):
 g=G0[i];li=list(lifts(g));return sorted(li,key=lambda a:-len(a[0]))
order=list(map(int,sys.argv[5].split(','))) if len(sys.argv)>5 else [56,49,47,48,42,43,46,51,52,53,54,55]+[i for i in range(56)if i not in {49,47,48,42,43,46,51,52,53,54,55}]
for i in order:
 for g,n in post(i):
  if fn.exists():sys.exit()
  calc(i,g,n)
