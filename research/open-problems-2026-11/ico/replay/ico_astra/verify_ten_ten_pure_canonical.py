"""Independent literal slot-transfer checker. Reconstruct all 11-source positive elementary sets from signed Chirotopes with fixed bracket convention, and check for every raw eligible completion all subset ranks, unsigned mandatory normal halves and nonnegative-support images under the *actual* 11-slot permutation. Color-class invariants are not read. No reliance on the proposal generator's class tests."""
from pathlib import Path
from itertools import combinations,permutations
from collections import Counter
import subprocess,os,tempfile
P=Path(__file__).resolve().parent/'ten_ten';choose=list(combinations(range(10),3));V=[0,0]+list(range(1,10));TR=list(combinations(range(11),3));QR=list(combinations(range(11),4))
index={p:(k,(-1)**sum(x>y for x,y in combinations(p,2)))for k,q in enumerate(choose)for p in permutations(q)}
tri=[[(a,b,c),(b,c,a),(c,a,b)]for a,b,c in TR]
def keyidx(a,b,c):
 u=tuple(V[i]for i in(a,b,c));return 0 if len(set(u))<3 else (index[u][0]+1)*index[u][1]
kdt=[[[keyidx(a,b,c)for c in range(11)]for b in range(11)]for a in range(11)]
mx=lambda p:sum(1<<j for j in p)
def readcanon():
 X={}
 for l in(P/'allSource.dat').open():
  i,h,n,z,*v=map(int,l.split());s0={(m,a,b)for m,a,b in zip(v[::3],v[1::3],v[2::3])};assert len(s0)==z;X[i]=s0
 return X
def verify():
 X=readcanon();maps={tuple(l[:4]):(l[4],l[5:])for q in(P/'members_canon.dat').open()if(l:=list(map(int,q.split())))};assert len(maps)==2854;uses=Counter();VX=[0]*2048
 for x in range(1,2048):
  j=(x&-x).bit_length()-1;VX[x]=VX[x^(1<<j)]|(1<<V[j])
 nums=Counter()
 for a in range(1,5):
  for e in range(5):
   raw=[list(map(int,l.split()[1:]))for l in(P/f'source_pure_a{a}_e{e}.dat').open()]
   for l in(P/f'geos_pure_a{a}_e{e}.gp').open():
    idx0,pat=map(int,l.split());it=iter(range(32));w=[v if v!=9 else 1 if(pat>>next(it))&1 else -1 for v in raw[idx0]];W=[0,*w,*[-v for v in w[::-1]]];dd=[[[W[k]for k in p]for p in u]for u in kdt];Z=[];H=[];good=True
    for u in TR:
     i,j,k=u
     if dd[i][j][k] or len({V[i],V[j],V[k]})<3:continue
     m=mx(u);wh=[t for t,x in enumerate(dd[i][j])if x];phi=wh[0];co=[dd[phi][j][k],dd[phi][k][i],dd[phi][i][j]];P0=mx(t for t in wh if dd[i][j][t]>0);N0=mx(t for t in wh if dd[i][j][t]<0);good&=bool(P0 and N0)
     if len(set(co))==1:H.append((m,P0,N0))
     else:H.append((m,-1,-1))
     Z.append(m)
    for u in QR:
     x,y,z,t=u;co=[dd[y][z][t],dd[z][x][t],dd[x][y][t],-dd[x][y][z]]
     if len(set(co))==1 and co[0]:H.append((mx(u),0,0))
    h0=sum(v>0 for _,v,_ in H);n=sum(v>=0 for _,v,_ in H);nums[h0,n]+=1;K=(a,e,idx0,pat)
    if n<30 or not good:assert K not in maps;continue
    id0,pm=maps[K];assert sorted(pm)==list(range(11)) and set(pm[:2])=={0,1};used=[0]*2048
    for x in range(1,2048):
     j=(x&-x).bit_length()-1;used[x]=used[x^(1<<j)]|(1<<pm[j])
    W0={(used[m],*(sorted((used[b],used[c]))if b>0 else(b,c)))for m,b,c in H};assert W0==X[id0];Z1={VX[m]for m in Z};Z2={VX[m]for m,b,c in X[id0]if m.bit_count()==3};assert len(Z1)==len(Z2)==10
    assert all(min(VX[y].bit_count(),2+(VX[y]not in Z1))==min(VX[used[y]].bit_count(),2+(VX[used[y]]not in Z2))for y in range(2048));uses[id0]+=1
 assert set(uses)==set(X)and sum(uses.values())==len(maps);print('PASS independent signs, all 2048 literal subset ranks, each positive circuit and normal sides, each of 2886 raw charts: 2854 eligible, 358 actual source classes, h,N',dict(sorted(nums.items())),flush=True)
if __name__=='__main__':verify()
