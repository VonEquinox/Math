"""Independent parsing of the complete 346 graph-six census and each exact check."""
from pathlib import Path
import sys
D=Path(sys.argv[1])
H={}
for l in (D/'central_346_sixblocks.tsv').read_text().splitlines():
 i,m,*a=l.split();H[int(i)]=(int(m),[int(x,16)for x in a])
A={}
for l in (D/'rank6_all_weight.log').read_text().splitlines():
 if l and l[0].isdigit():
  i,mu,m,v,*_=map(int,l.split());assert H[i][0]==mu;A[i,m]=v>=0
assert len(A)==3*len(H) and sum(H[i][0]for i in H)==346
for m in (1,4):
 G={}
 for l in (D/f'central_phase_{m}.log').read_text().splitlines():
  if l and l[0].isdigit():
   y=l.split();i,mu=int(y[0]),int(y[1]);assert H[i][0]==mu;G[i]=int(y[4])==1
 assert set(H)==set(G);assert sum(mu for i,(mu,_) in H.items()if not G[i])==216
 assert sum(mu for i,(mu,_) in H.items()if not A[i,m])==155
 B={i for i in H if G[i] and A[i,m]}
 assert B=={19068,19072,19472,19477,19937,19939} and sum(H[i][0]for i in B)==60
 X=set()
 for l in (D/f'central_locked_{m}.log').read_text().splitlines():
  if l and l[0].isdigit():
   i,mu,_,__,v,*_=map(int,l.split());assert i not in X and i in B and H[i][0]==mu and v==0;X.add(i)
 assert X==B
 print('PASS: model',m,'all 346 central hosts, 155 by quotient weight, 216 by ordinary phases, overlapping exclusions, 60 by exterior lock.')
assert all(not A[i,2]for i in H)
print('PASS: model 2 all 346; follows also from 4D/5D paired-parity obstruction.')
