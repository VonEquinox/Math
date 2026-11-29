"""Fold every eight-label residual down to 3D (all 1701 partitions). The exact down-set of 5 arbitrary real nonorigin sheets on the 7 Boolean points is only 6^7 bytes. Also require that the 11 already fixed 4D true roles extend to an actually realizable 11/12-true-cut 16/7 cut multigraph. These are integer necessary tests, never sufficient."""
from seven19_matching_hull import init
from four15_real_templates import C,E
from fractions import Fraction
from pathlib import Path
from itertools import combinations,permutations
import numpy as np,sys,json,subprocess
P=Path(__file__).resolve().parent
def faces():
 V=[[s>>j&1 for j in range(3)]for s in range(1,8)];F=set()
 for z in combinations(V,3):
  M=[list(map(Fraction,row+[1]))for row in z];go=True
  for i in range(3):
   n=next((u for u in range(i,3)if M[u][i]),-1)
   if n<0:go=False;break
   M[i],M[n]=M[n],M[i];a=M[i][i];M[i]=[x/a for x in M[i]]
   for u in range(3):
    if u!=i:
     a=M[u][i];M[u]=[x-a*y for x,y in zip(M[u],M[i])]
  if go:
   f=sum(1<<i for i,r in enumerate(V)if sum(x*j[-1]for x,j in zip(r,M))==1);F.add(f)
 F=[s for s in F if not any(s!=t and (s&t)==s for t in F)];return sorted(F)
def base5(out):
 F=faces();coeff=[sum(6**j for j in range(7)if m>>j&1)for m in F];S={0}
 for _ in range(5):S={s+c for s in S for c in coeff}
 u=np.zeros(6**7,dtype=np.uint8);u[list(S)]=1;mat=u.reshape((6,)*7)
 for i in range(7):
  ax=mat.swapaxes(i,0)
  for d in range(4,-1,-1):ax[d]|=ax[d+1]
 u.tofile(out);return len(F),int(u.sum())
def parts(k):
 z=[1];L=[]
 def r(i):
  if i==8:
   if len(z)==k:L.append(z.copy())
   return
  for j in range(len(z)):
   z[j]|=1<<i;r(i+1);z[j]^=1<<i
  if len(z)<k:z.append(1<<i);r(i+1);z.pop()
 r(1);return L
def go(ty,dr):
 r=Path(dr);D,W,c,cent,cnt,o,ft,cf=init(ty,dr,-3,1);A,I,ST,GA,LX=cf;t=r/f'{ty}-triple-leaf';t.mkdir(exist_ok=True);f=t/'local.dat';out=f.open('wb');write=lambda ar,k:np.asarray(ar,dtype=k).tofile(out);sizes=[len(z)for z in W];write(sizes,'<i4');write(D[:127],np.int8)
 for z,sig in zip(W,c):
  write(z[:,:127],np.int8);hs=[]
  for sub in sig:hs.append(sum(1<<(4*C.index(int(h)))for h in ST['base'][list(sub)]))
  write(hs,'<u8')
 fixed=(1<<(4*E.index((0,1))))+(1<<(4*E.index((1,2))));write([fixed],'<u8');Q=set();cy=[]
 for perm in permutations(range(5)):cy.append([E.index(tuple(sorted((perm[i],perm[j]))))for i,j in E]);
 cap=12 if ty=='P'else 13
 for l in (r.parent/'fourhi'/'catalog').read_text().splitlines():
  z=list(map(int,l.split()));n,g,_,yes=z[:4]
  if not yes or n<11 or n>cap:continue
  row=[g>>(2*i)&3 for i in range(10)]
  for p in cy:
   u=sum(v<<(4*i)for i,v in zip(p,row));possible={u}
   for _ in range(n-11):possible={v-(1<<(4*j))for v in possible for j in range(10)if (v>>(4*j))&15}
   Q|=possible
 write([len(Q)],'<i4');write(sorted(Q),'<u8');spl=[]
 for q in parts(4):spl.append([min((s:=sum(q[i]for i in range(3)if m>>i&1)),255^s)-1 for m in range(1,8)])
 assert len(spl)==1701;write(spl,np.uint8);out.close();ys,cl=base5(t/'small3.bin');print('native triples',sizes,'row-price graph costs allowed',len(Q),'slices',len(spl),'3D maximal traces',ys,'5-row bounds profiles',cl,flush=True)
if __name__=='__main__':go(*sys.argv[1:])
