'''Independent rank-three signed-type census; computes primitive positive type circuits by exact Gaussian elimination instead of the monotone symbols in the main generator.'''
from itertools import combinations,product
from math import prod
from fractions import Fraction as Q
from collections import defaultdict,Counter
from pathlib import Path
from functools import reduce

def circuits(B):
 out=[]
 for s in range(2,5):
  for T in combinations(range(len(B)),s):
   M=[[Q(B[j][d])for j in T]for d in range(3)];piv=[];h=0
   for j in range(s):
    h0=next((u for u in range(h,3)if M[u][j]),None)
    if h0 is None:continue
    M[h],M[h0]=M[h0],M[h];a=M[h][j];M[h]=[v/a for v in M[h]]
    for u in range(3):
     if u!=h and M[u][j]:a=M[u][j];M[u]=[x-a*y for x,y in zip(M[u],M[h])]
    piv.append(j);h+=1
   if len(piv)!=s-1:continue
   f=next(j for j in range(s)if j not in piv);w=[0]*s;w[f]=1
   for h,j in enumerate(piv):w[j]=-M[h][f]
   if all(x>0 for x in w):out.append(T)
 return out

def wg(n,k):
 for slots in combinations(range(n+k-1),k-1):
  a=(-1,)+slots+(n+k-1,);yield [a[i+1]-a[i]-1 for i in range(k)]

def run():
 E=[(1,0,0),(0,1,0),(0,0,1)];H={t:{}for t in (30,32)};cap={}
 for mode,dirs in [('basis',E),('three-coplanar',E+[(-1,-1,0)]),('projective-frame',E+[(-1,-1,-1)])]:
  B=[q for u in dirs for q in(u,tuple(-v for v in u))];C0=circuits(B);maximum=0
  for z in (0,1):
   for m in wg(11-z,len(B)):
    if any(not(m[i]+m[i+1])for i in range(0,len(B),2)):continue
    K=[c for c in C0 if all(m[j]for j in c)];used=set().union(*map(set,K))if K else set()
    if any(m[i] and i not in used for i in range(len(m))):continue
    size=z+sum(prod(m[v]for v in c)for c in K);maximum=max(maximum,size)
    if mode!='projective-frame' or size<30:continue
    ab=sorted(zip(m[::2],m[1::2]));ba=sorted((y,x)for x,y in ab);ab=min(ab,ba);name='fourl'+str(z)+'_'+''.join(str(x)+str(y)for x,y in ab)
    if name in H[30]:continue
    begin=z;sets=[];cir=[1<<i for i in range(z)]
    for count in m:sets.append([1<<i for i in range(begin,begin+count)]);begin+=count
    for c in K:cir.extend(map(sum,product(*[sets[p]for p in c])))
    assert len(cir)==size
    if any(sum(bool(h&(1<<i|1<<j))for h in cir)<4 for i,j in combinations(range(11),2)):continue
    for n in H:
     if size>=n:H[n][name]=size
  cap[mode]=maximum;print(mode,'effective primitive signed type supports',C0,'max circuits with all slots used',maximum)
 assert cap['basis']<30 and cap['three-coplanar']<30 and cap['projective-frame']==54
 for n,D in H.items():
  f=Path(f'/tmp/ico_fourl{n}.dat').read_text().splitlines();h=3+int(f[2]);i=h+1;V={}
  while i<len(f):
   q=f[i].split();N=int(q[1]);V[q[0]]=N;i+=1+int(q[N+2]);
  assert V==D;print('target',n,'identical independently enumerated dictionaries',len(D),'by circuit count',dict(sorted(Counter(D.values()).items())))
 return H
if __name__=='__main__':run()
