"""Native planted controls for signed trit parity and the remaining row budget. No solver-reported feasibility used."""
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import sys,numpy as np
p=Path(__file__).resolve().parent;P=p.parent;Q=list(combinations(range(7),3));rows=[];At=[];E=[]
for t in combinations_with_replacement(range(7),5):
 b=tuple(t.count(i)for i in range(7));typ=sorted((i for i in b if i),reverse=True);x=[1-i for i in b];supp=tuple(i for i in range(7)if b[i]);rows.append([int(sum(x[i]for i in u)==1) for u in Q]);At.append(Q.index(supp)if typ in([3,1,1],[2,2,1])else -1);E.append(typ==[2,2,1])
A=np.array(rows);H=np.loadtxt(P/'native_layers/ternary_parity.txt',dtype=int);dist=np.memmap(sys.argv[1],dtype=np.uint8,mode='r');pw=3**np.arange(15);un=np.eye(35,dtype=int)
assert A.shape==(462,35) and H.shape==(15,35) and len(dist)==3**16
for i,a in enumerate(At):assert np.all((A[i]+(un[a]if a>=0 else 0))@H.T%3==0)
rng=np.random.default_rng(469502);steps=0
for rr in range(1500):
 marks=rng.integers(0,462,size=int(rng.integers(2,48)));Tr=A[marks].sum(axis=0);e=[i for i in marks if E[i]];n=sum(At[i]>=0 for i in marks);rng.shuffle(e);v=-Tr.copy();cut=int(rng.integers(0,len(e)+1));nleft=n
 for i in e[:cut]:v-=un[At[i]];nleft-=1
 c=int((v@H.T%3)@pw);d=int(dist[(nleft%3)*3**15+c]);assert d<=nleft and d%3==nleft%3,(rr,d,nleft);steps+=nleft
print('PASS 462 physical columns and 1500 native multirow states with arbitrary 221 prefix; signed target/suffix residue agrees and directed distance never exceeds true count:',steps,'atoms tested.')
