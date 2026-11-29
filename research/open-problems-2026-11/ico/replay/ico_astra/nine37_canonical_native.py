"""Map the entire N=37 nine-axis physical native input atlas to preserving all rank-3 dependencies, positive elementary circuits, triangle normal signs and pair duplications. Do not transfer arbitrary source-only certificates hidden outside this tuple. Canonicalizer only proposes real permutations, checked separately. Input is physical necessary tests and status branches, not an assumption of extension symmetry."""
from pathlib import Path
import gzip,json,sys
from itertools import combinations
from collections import defaultdict,Counter
T=Path(__file__).resolve().parent/'nine_true_top'
def prepare():
 S=json.load((T/'run37.json').open());seen=set()
 with (T/'n37Cdata.dat').open('w')as f:
  for i,m,n,ng,*r in S:
   if i in seen:continue
   seen.add(i);C=list(map(int,r[0].split()[2:2+n]));g=list(map(int,r[-2].split()));V=g[:11];rank=g[11:];si0=list(map(int,r[-1].split()));si=dict(zip(C,si0));M=[];single=0;dup=0
   for a,b in combinations(range(11),2):
    if V[a]==V[b]:M.append((1<<a|1<<b,-2,-2));dup|=(1<<a)|(1<<b)
   assert dup.bit_count()==4
   for a,b,c in combinations(range(11),3):
    S0={V[a],V[b],V[c]}
    if len(S0)<3:continue
    mask=sum(1<<x for x in S0)
    if rank[mask]>2:continue
    mm=(1<<a)|(1<<b)|(1<<c)
    if mm in si:
     pl=sum(1<<k for k in range(11)if rank[mask|(1<<V[k])]==2);A=si[mm];B=(2047^pl)^A;assert A and B and not(A&pl);M.append((mm,min(A,B),max(A,B)))
    else:M.append((mm,-1,-1))
   M += [(c,0,0)for c in C if c.bit_count()==4];assert sum(a>=0 for _,a,b in M)==37
   print(i,dup,len(M),*(v for z in M for v in z),file=f)
 print('prepared physical necessary source records',len(seen),flush=True)
def verify():
 X={int(a[0]):{tuple(a[q:q+3])for q in range(3,len(a),3)}for l in(T/'n37Cdata.dat').open()if(a:=list(map(int,l.split())))};G=defaultdict(list);seen=set()
 for l in(T/'n37Cmaps.dat').open():
  i,n,*p=map(int,l.split());assert len(p)==11 and sorted(p)==list(range(11))and i not in seen;seen.add(i);G[n].append((i,p))
 assert set(X)==seen
 for g in G.values():
  K=None
  for i,p in g:
   m=[0]*2048
   for x in range(1,2048):b=x&-x;m[x]=m[x^b]|1<<p[b.bit_length()-1]
   k=sorted((m[c],*(sorted((m[a],m[b]))if a>0 else (a,b)))for c,a,b in X[i])
   if K is None:K=k
   else:assert K==k
 print('PASS all proposed physical 11-slot permutations transfer all elementary positive circuits, signed triangle normals, all dependent triples on distinct direction groups, and all parallel pairs. Thus every rank of all subsets transfers (rank three). Raw',len(seen),'classes',len(G),'sizes',dict(sorted(Counter(map(len,G.values())).items())),flush=True)
if __name__=='__main__':prepare()if len(sys.argv)==1 else verify()
