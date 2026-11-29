from pathlib import Path
from itertools import combinations,permutations,product
from collections import Counter
import hashlib,sys
p=Path(__file__).resolve().parent;I=range(7);T=list(combinations(I,3));E=list(combinations(I,2));ti={w:i for i,w in enumerate(T)};ei={w:i for i,w in enumerate(E)}
def signature(X):
 s=[tuple(sorted(X[j]for j,t in enumerate(E)if i in t))for i in I];pp=[tuple(permutations(i for i in I if s[i]==v))for v in sorted(set(s))];o=[]
 for h in product(*pp):
  z=sum(h,());o.append(tuple(X[ei[tuple(sorted((z[i],z[j])))]]for i,j in E))
 v=min(o);return v,5040//sum(w==v for w in o)
def load(f,expect=None):
 U={};S=0
 for l in f.read_text().splitlines():
  if l.startswith('SUMMARY'):assert int(l.split()[-1])==len(U);break
  w=list(map(int,l.split()[1:]));L=sum(w);d=[sum(w[t]for t,q in enumerate(T)if i in q)for i in I];s=[sum(w[t]for t,q in enumerate(T)if x in q and y in q)for x,y in E];rr=[20*z-5*(d[x]+d[y])+2*L for z,(x,y)in zip(s,E)]
  assert all(sum(rr[ei[v]]for v in combinations(q,2))==60*y for q,y in zip(T,w));assert all((130+sum(w[ti[t]]for t in combinations(q,3)))%3==0 for q in combinations(I,5));g,o=signature(rr);assert g not in U
  if expect is not None:assert all(v%3==u for v,u in zip(w,expect)),(f.name,w)
  U[g]=o;S+=o
 return U
for f in sorted(p.glob('conditional-*.pool')):
 if not f.stat().st_size or not f.read_text().splitlines()[-1].startswith('SUMMARY'):continue
 z=f.read_text().splitlines()[-1].split();L,e=map(int,z[2:4]);s=next(l for l in(p/'native1-cap27.log').read_text().splitlines()if hashlib.sha256(l.encode()).hexdigest().startswith(z[5]));r=[0]*35
 for v in s.split()[5:]:
  u,w=map(int,v.split(':'));r[ti[u//100,u//10%10,u%10]]=w
 V=load(f,r);G=int(z[-3]);assert sum(o//(5040//G)for o in V.values())==int(z[-5]);print('PASS',f.name,'conditioned-representatives',len(V),'labelled over that exact root',z[-5],flush=True)
 if f.name=='conditional-previous-b0f7d.pool':
  A=load(p/'849d3-bridge-b0f7.pool');assert V==A;print('PASS direct conditional reproduces independently filtered global full signed catalogue 111/111 orbitwise',flush=True)
