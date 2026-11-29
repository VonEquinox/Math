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
d=open(p/'pair-r10-signed.dat').read().splitlines();E0={}
for l in d:
 q=l.split();u=int(q[1]);E0[u]=E0.get(u,set())|{tuple(sorted(map(int,q[5:])))}
E0={u:sorted(v)for u,v in E0.items()};Rng=random.Random(16705)
def rotate(E):
 g=Rng.choice(G);L=[]
 for s in E:
  t=sum(1<<g[j]for j in range(6)if s>>j&1);L.append(t^127 if t>63 else t)
 return L
params=[61,58,53,49,47,44,40,39,38,37,35,33,32,29,28,27,26,23,22,18,17,16,15,14,13,10,9,8,6,5,4,3,2,1];out=p/'positive_spectrum'
for k in params:
 r=(29*k+11)//12;f0=out/f'k{k}-m{r}.json'
 if f0.exists():continue
 R=60*r-145*k;assert R>=10
 j=(R-10)//5;u=(k-55*j)%60;Z=[]
 for a in range(180):
  marks=rotate(Rng.choice(E0[u]))
  for h in range(j):marks+=rotate([12,13,14,15])
  E=np.zeros(62,dtype=int)
  for s in marks:E[V.index(s)]+=1
  y=k+E;w=np.rint(iv@y[ids]).astype(int);v=w@A[:,:n];assert np.array_equal(M@v,y)
  for b in range(len(D)-1,-1,-1):v-=round((qr[b]@(v-deck*k/360))/P[b])*D[b]
  assert np.array_equal(M@v,y)and v.sum()==r;Z.append((int(np.maximum(-v,0).sum()),sorted(marks),v.copy()))
 Z.sort(key=lambda z:z[0])
 with(p/f'near-spec-{k}.dat').open('w')as f:
  for _,marks,v in Z[:90]:print(k,len(marks),*marks,*v,file=f)
 print('ready',k,Z[0][0],sum(z[0]==0 for z in Z),flush=True)
