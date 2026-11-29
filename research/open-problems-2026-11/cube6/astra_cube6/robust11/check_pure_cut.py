"""Independent validation of the pure-simple m-cut census and native worksheet; no simplex or optimization code imported."""
from itertools import combinations,combinations_with_replacement,permutations,product
from pathlib import Path
from collections import Counter
import numpy as np,json,sys
p=Path(__file__).resolve().parent;m=int(sys.argv[1]);stem=Path(sys.argv[2]);V=[s for s in range(1,128)if s.bit_count()<=3];lev=[s.bit_count()for s in V];E=[s for s in V if s.bit_count()==2];ix={v:i for i,v in enumerate(V)};cs=[]
types=set()
for l in (p.parents[1]/'astra_clifton4/real_orbits6.tsv').read_text().splitlines():
 d,*a,k=map(int,l.split());types.add((d,tuple(sorted(a+[2*d-sum(a)]))))
assert len(types)==243
def fh(a,d):return [int(sum(a[i]for i in range(7)if s>>i&1)==d)for s in V]
for d,a in sorted(types):
 f=fh(a,d);z=tuple(sum(x for x,k in zip(f,lev)if j==k)for j in (1,2,3));w=sum(x*y for x,y in zip(z,(10,2,1)))
 if w>=37:cs.append((w,a,d,z,None))
cs.sort(key=lambda t:(-t[0],t[1]));U=[i for i,q in enumerate(cs)if q[0]==60 and q[1]!=(0,0,0,0,0,1,1)];assert len(U)==6
A={t:np.array([fh(a,cs[t][2])for a in sorted(set(permutations(cs[t][1])))],dtype=np.int64)for t in U}
q=6+m;profiles=[]
for s in combinations(range(q+5),5):
 a=tuple(b-x-1 for x,b in zip((-1,)+s,s+(q+5,)));sel=tuple((t,h)for t,h in zip(U,a)if h);net=tuple((21-m)*b-11*k+sum(h*cs[t][3][i]for t,h in sel)for i,(b,k)in enumerate(zip((2,10,20),(7,21,35))))
 if sum(max(0,-x)for x in net)<=2:profiles.append((sel,net))
G=[{s:sum(1<<g[i]for i in range(7)if s>>i&1)for s in V}for g in permutations(range(7))];rem=set(combinations(E,m));graphs=[];eligible={};base=[]
while rem:
 f=min(rem);orb={tuple(sorted(g[v]for v in f))for g in G};assert orb<=rem;rem-=orb;sg=[g for g in G if tuple(sorted(g[v]for v in f))==f];assert len(orb)*len(sg)==5040;P=set(combinations_with_replacement(V,2));r=[]
 while P:
  a,b=min(P);orb={tuple(sorted((g[a],g[b])))for g in sg};assert orb<=P;P-=orb;r.append((a,b))
 gi=len(graphs);graphs.append(f);base.append(np.array([sum((e&s).bit_count()==1 for e in E if e not in f)for s in V],dtype='i8'))
 for i,(sel,z)in enumerate(profiles):
  for a,b in r:
   weak=(a,b);sp=[z[k]+sum(s.bit_count()==k+1 for s in weak)for k in range(3)];sn=sum(s.bit_count()==1 for s in weak)
   if not sn or min(sp)<0 or(sn==1 and(sp[0]!=0 or sp[1]>=6))or(sn==2 and sp[0]>=2):continue
   good=True
   for k in range(7):
    e=1<<k;dg=6-sum(bool(h&e)for h in f);d=weak.count(e);bb=sum(1 for h in weak if h!=e and (h.bit_count()==1 or (h.bit_count()==2 and bool(h&e))))
    if 7*dg<6*(21-m)-83-5*d-bb:good=False
   if good:eligible[gi,i,ix[a],ix[b]]=np.array([s in weak or not sp[s.bit_count()-1]for s in V])
allrows=[tuple(map(int,l.split()))for l in Path(str(stem)+'-all.tsv').read_text().splitlines()];assert len(allrows)==len(eligible) and {(g,t,ix[a],ix[b])for g,t,a,b in allrows}==set(eligible)
closed=set();nr=0
for l in Path(str(stem)+'-rays.jsonl').read_text().splitlines():
 g,t,f,sel,y,ks=json.loads(l);q0=profiles[t][0];assert tuple(f)==graphs[g] and tuple(map(tuple,sel))==q0;y=np.array(y,'i8');assert len(y)==63 and max(abs(y))<=10**8+2;M=sum(h*int(max(A[s]@y))for s,h in q0);credit=int((11-base[g])@y)-M
 for a,b in ks:
  k=(g,t,a,b);assert k in eligible and k not in closed and not np.any((y<0)&~eligible[k]) and credit-y[a]-y[b]>0;closed.add(k)
 nr+=1
openlist=[tuple(map(int,l.split()))for l in Path(str(stem)+'-live.tsv').read_text().splitlines()];assert len(openlist)==len(eligible)-len(closed)and {(g,t,ix[a],ix[b])for g,t,a,b in openlist}==set(eligible)-closed
print('PURE CENSUS VERIFIED m',m,'graphs',len(graphs),'profiles',len(profiles),'eligible',len(eligible),'integer rays',nr,'strict integer closures',len(closed),'remaining',len(openlist),flush=True)
out=Path(str(stem)+'-live.in').open('w');print(len(U),file=out);Umap={t:i for i,t in enumerate(U)}
for i,t in enumerate(U):
 w,a,d,z,_=cs[t];ms=[sum(int(x)<<j for j,x in enumerate(f))for f in A[t]];print(i,d,*a,len(ms),*ms,file=out)
print(len(openlist),file=out)
for g,i,a,b in openlist:
 sel,_=profiles[i];f=graphs[g];print(g,i,m,*f,a,b,len(sel),*(x for t,n in sel for x in (Umap[t],n)),file=out)
