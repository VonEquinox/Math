from pathlib import Path
p=Path(__file__).resolve().parent
exec((p/'residue11_many.py').read_text().split('Z=[];L=')[0])
from itertools import permutations,combinations
import random
G=[a+b for a in permutations(range(2))for b in permutations(range(2,7))]
Ci={tuple(c):j for j,c in enumerate(Cs)};moves=set()
for g in G:
 perm=[Ci[tuple(c[i]for i in g)]for c in Cs]
 for w in D:
  s=np.flatnonzero(w);L=tuple(sorted((perm[i],int(w[i]))for i in s));neg=tuple((i,-v)for i,v in L);moves.add(min(L,neg))
with(p/'repair-near-trades.dat').open('w')as f:
 print(len(Cs),len(moves),file=f)
 for S in sorted(moves):print(len(S),*(v for a in S for v in a),file=f)
d=open(p/'r10-diverse-all.dat').read().splitlines();E0={}
for l in d:
 q=l.split();u=int(q[1]);E0[u]=E0.get(u,set())|{tuple(sorted(map(int,q[5:])))}
E0={u:sorted(v)for u,v in E0.items()};Rng=random.Random(16705)
def rotate(E):
 g=Rng.choice(G);L=[]
 for s in E:
  t=sum(1<<g[j]for j in range(6)if s>>j&1);L.append(t^127 if t>63 else t)
 return L
params=[48,43,41,32,20,19,17,12,7];out=p/'strict_spectrum'
for k in params:
 r=(29*k+11)//12+int(k%60 in (7,12,19,24,31,36,43,48));f0=out/f'k{k}-m{r}.json'
 if f0.exists():continue
 R=60*r-145*k;assert R>=10
 j=(R-10)//5;u=(k-55*j)%60;Z=[]
 for a in range(4500):
  ns=Rng.randrange(1,R//10+1);b=(R-10*ns)//5;usd=[]
  for h in range(ns-1):usd.append(Rng.choice(list(E0)))
  usd.append((k-55*b-sum(usd))%60);marks=[]
  for u0 in usd:marks+=rotate(Rng.choice(E0[u0]))
  for h in range(b):marks+=rotate([12,13,14,15])
  E=np.zeros(62,dtype=int)
  for s in marks:E[V.index(s)]+=1
  y=k+E;w=np.rint(iv@y[ids]).astype(int);v=w@A[:,:n];assert np.array_equal(M@v,y)
  for b in range(len(D)-1,-1,-1):v-=round((qr[b]@(v-deck*k/360))/P[b])*D[b]
  assert np.array_equal(M@v,y)and v.sum()==r;Z.append((int(np.maximum(-v,0).sum()),sorted(marks),v.copy()))
  if min(v)>=0:
   rows=[c for c,mi in zip(Cs,v)for _ in range(int(mi))];h=[sum(row(s,c)for c in rows)for s in range(64)];assert len(rows)==r and h[0]==h[3]==0 and min(h[i]for i in V)>=k;f0.write_text(json.dumps(dict(k=k,m=r,actual_h=0,rows=rows,hits=h),separators=(',',':')));print('NATIVE STRICT',k,r,flush=True);break
 Z.sort(key=lambda z:z[0])
 with(p/f'positive-strict-{k}.dat').open('w')as f:
  for _,marks,v in Z[:90]:print(k,len(marks),*marks,*v,file=f)
 print('ready',k,Z[0][0],sum(z[0]==0 for z in Z),flush=True)
