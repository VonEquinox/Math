from itertools import permutations,combinations,product
from collections import Counter
from math import comb
def co(n,k):
 if k==1:yield(n,);return
 for a in range(n+1):
  for z in co(n-a,k-1):yield(a,*z)
def unit(N):yield from (tuple(1-i for i in a)for a in co(N-2,N))
def hit(c,s):return sum(v for i,v in enumerate(c)if s>>i&1)==1
def spectra(c):
 H=[s for s in range(64)if hit(c,s)];W=lambda q:sum(1-2*((q&s).bit_count()%2)for s in H)
 return W(63),Counter(W(q)for q in range(64)if q.bit_count()==4)
stats={};count=0
for c in unit(6):
 p=tuple(sorted((1-i for i in c if i!=1),reverse=True));w=spectra(c);assert p not in stats or stats[p]==w
 stats[p]=w;count+=1
assert count==126 and {p:v[0]for p,v in stats.items()}=={(4,):-10,(3,1):0,(2,2):-20,(2,1,1):0,(1,1,1,1):0}
assert stats[3,1][1]=={0:10,-8:4,-16:1}and stats[2,1,1][1]=={0:14,-24:1}and stats[(1,1,1,1)][1]=={0:15}
print('PASS five-dimensional unit library',count,stats,flush=True)
def allowed(c):
 S={i for i,x in enumerate(c)if x}
 if len(S)==2 and set(c[i]for i in S)=={1}:return True
 if sorted(c[i]for i in S)!=[-1,1,1,1]:return False
 return any(S=={0,1,2+2*j,3+2*j}for j in range((len(c)-2)//2))
lib={c for c in unit(6)if allowed(c)};assert len(lib)==23
for t in (2,3,4):
 N=2+2*t;rows=list(unit(N));M=0
 # Partition symmetry permits fixing the first petal in bin0; swap all leaves still enumerated.
 for part in product(range(2),repeat=t-1):
  part=(0,*part)
  if max(part)==0:continue
  for flips in product(range(2),repeat=t):
   ids=[0,1]
   for i,b in enumerate(part):
    z=2+2*b;ids.extend([z+flips[i],z+1-flips[i]])
   def push(c):
    v=[0]*6
    for a,k in zip(c,ids):v[k]+=a
    return tuple(v)
   rows=[c for c in rows if push(c)in lib];M+=1
 assert all(allowed(c)for c in rows)
 assert len(rows)==(23 if t==2 else 1+9*t)
 print('PASS all native folds',t,'from',comb(2*N-3,N-1),'rows, maps',M,'retained',len(rows),flush=True)
def cut(i,j):return [(i,1),(j,1)]
def Y(i,a,b):return[(k,-1 if k==i else 1)for k in(0,1,a,b)]
def trac(c,s,den=1):return sum(v for i,v in c if s>>i&1)==den
signed=[];frac=[];eight=[]
for a in (2,4):
 b=a+1;signed.extend((Y(a,a,b),cut(0,a),cut(1,a),cut(a,b)));frac.extend([Y(0,a,b)]*2+[cut(0,a)]*2+[cut(1,a),cut(a,b),cut(0,b)])
 eight.extend([(Y(a,a,b),1),(cut(a,b),1)])
 if a==2:eight.extend([([(0,1),(1,1),(a,2)],2)]*2)
 else:eight.extend([(cut(0,a),1),(cut(1,a),1)])
assert len(eight)==8 and len(frac)==14
H=[]
for s in range(64):
 v=sum(trac(c,s)for c in signed)-trac(cut(0,1),s);assert v==sum(trac(c,s,d)for c,d in eight) and 2*v==sum(trac(c,s)for c in frac);H.append(v)
print('PASS true 8-row H and 14-row 2H at 64 native sets; original31 histogram',dict(sorted(Counter(H[1:32]).items())))
