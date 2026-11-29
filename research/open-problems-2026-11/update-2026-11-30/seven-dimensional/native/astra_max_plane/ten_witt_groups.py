"""Genuine 10-dimensional cutless uniform witnesses on 11 labels via highly transitive permutation groups.
Construction only. All reported positive solutions must also pass 1023 independent point tests."""
import sys,json,random,itertools,collections,numpy as np,warnings
from pathlib import Path
from scipy.optimize import milp,linprog,Bounds,LinearConstraint
from math import comb,gcd
warnings.filterwarnings('ignore');P=Path(__file__).parent
I=tuple(range(11));C=tuple((i+1)%11 for i in I)
def perm(*cycles):
 p=list(I)
 for t in cycles:
  for i,j in zip(t,t[1:]+t[:1]):p[i]=j
 return tuple(p)
def prod(a,b):return tuple(a[i]for i in b)
def group(G):
 S={I};U=[I]
 for p in U:
  for q in G:
   u=prod(p,q)
   if u not in S:S.add(u);U.append(u)
 return U
A=perm((2,6,10,7),(3,9,4,5));
def gens(name):
 if name=='witt':return(C,A)
 H=group((C,A));assert len(H)==7920
 if name=='biplane':
  # Preserve translates of (11,5,2) difference sets. Depending on label model, conjugation of M11 is immaterial.
  Q={sum(1<<((j+i)%11)for j in [1,3,4,5,9])for i in I}
  from itertools import permutations
  B=[tuple((a*i+b)%11 for i in I)for b in I for a in [1,3,4,5,9]];hs=set(B)
  # all automorphisms via images of one full block and five-point incidence signature
  seed=sorted(next(iter(Q))>>i&1 for i in [])
  D=[i for i in I if (sum(1<<j for j in [1,3,4,5,9])>>i)&1];Dset=set(D)
  for S in Q:
   for w in permutations([j for j in I if S>>j&1]):
    f=dict(zip(D,w));V=[j for j in I if j not in Dset];W=[j for j in I if not(S>>j&1)];
    # every pair of block labels belongs to 2 blocks; extra block outside origin identifies a triple of outside vertices via its remainder. Unique outside signatures.
    for t in V:
     sig={tuple(sorted((f[i],f[j])))for i,j in itertools.combinations(D,2)if any((s>>t&1)and(s>>i&1)and(s>>j&1)for s in Q)}
     image=[k for k in W if sig=={tuple(sorted((i,j)))for i,j in itertools.combinations(w,2)if any((s>>k&1)and(s>>i&1)and(s>>j&1)for s in Q)}]
     if len(image)!=1:break
     f[t]=image[0]
    if len(f)!=11 or len(set(f.values()))!=11:continue
    v=tuple(f[i]for i in I)
    if all(sum(1<<v[j]for j in I if s>>j&1)in Q for s in Q):hs.add(v)
  assert len(hs)==660
  return small(hs)
 if name.startswith('stab'):
  p=list(map(int,name[4:].split('_')));hs=[v for v in H if all(v[i]==i for i in p)];return small(hs)
 if name.startswith('set'):
  p=set(map(int,name[3:].split('_')));hs=[v for v in H if {v[i]for i in p}==p];return small(hs)
 raise ValueError(name)
def small(H):
 K={I};G=[]
 for v in sorted(H):
  if v not in K:G.append(v);K=set(group(G))
  if len(K)==len(H):return G
 return G
def sorbit(obj,G,act):
 S={obj};U=[obj]
 for p in U:
  for q in G:
   v=act(p,q)
   if v not in S:S.add(v);U.append(v)
 return S
def action(x,p):return tuple(x[i]for i in p)
def action_cut(x,p):
 u=sum(1<<i for i in I if x>>p[i]&1);return min(u,2047^u)
def reps(G):
 V=set(range(1,1024));rs=[]
 while V:
  a=min(V);rs.append(a);V-=sorbit(a,G,action_cut)
 return rs
def make(G):
 rs=reps(G);Z=np.array([[s>>j&1 for j in I]for s in rs],dtype='int16');C=set()
 for h in itertools.combinations(range(19),10):
  a=tuple(1-(b-c-1)for b,c in zip((*h,19),(-1,*h)))
  if sum(u!=0 for u in a)>2:C.add(a)
 W=[];R=[];B=[]
 while C:
  v=C.pop();O=sorbit(v,G,action);C-=O;B.append(min(O));R.append(len(O));W.append((Z@np.array(sorted(O),dtype='int16').T==1).sum(axis=1))
 return rs,B,np.vstack((np.array(W).T,R))
def search(name,qs,sec):
 G=gens(name);rs,B,A=make(G);print(name,'group',len(group(G)),'rows',len(rs),'cols',len(B),flush=True);ty=sorted({tuple(sorted(a))for a in B});bst=np.array([ty.index(tuple(sorted(b)))for b in B]);D=np.array([[sum(sum(v[j]for j in e)==1 for e in itertools.combinations(I,t))for v in ty]for t in range(1,6)]);b=np.array([2520*comb(11,t)for t in range(1,6)]);U=[]
 for i in range(len(ty)):
  w=np.zeros(len(ty));w[i]=-1;z=linprog(w,A_eq=D,b_eq=b,options=dict(threads=1));U.append(-z.fun)
 for q in qs:
  y=np.array([2520*q]*len(rs)+[7381*q]);u=np.floor(q*np.array(U)[bst]/A[-1]+1e-6).astype(int);j=np.where(u>0)[0];M=A[:,j];T=np.zeros_like(M);print('q',q,'active',len(j),flush=True)
  for r in range(len(y)):
   g=gcd(*map(int,M[r]));
   if y[r]%g:break
   T[r]=M[r]//g;y[r]//=g
  else:
   z=milp(np.zeros(len(j)),integrality=np.ones(len(j)),bounds=Bounds(0,u[j]),constraints=LinearConstraint(T,y,y),options=dict(threads=1,time_limit=sec,mip_rel_gap=1.))
   print('status',z.status,z.message,flush=True)
   if z.x is not None:
    x=np.rint(z.x).astype(int);assert np.all(T@x==y)and min(x)>=0;S=[(B[k],int(d))for k,d in zip(j,x)if d];out=dict(n=10,k=2520*q,m=7381*q,name=name,gens=G,orbits=S);f=P/'certificate_examples'/f'cutless10_k{2520*q}_{name}.json';f.write_text(json.dumps(out,separators=(',',':'))+'\n');print('YES',name,q,len(S),flush=True)
if __name__=='__main__':search(sys.argv[1],list(map(int,sys.argv[2].split(','))),int(sys.argv[3]))
