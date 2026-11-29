'''Rank-two quotient on at most three distinct projective lines; second, matrix-nullspace enumeration through integer reps for clean independent per-class equality.'''
from verify_low6_types import circuits,wg
from itertools import combinations,product
from pathlib import Path
from collections import Counter
from math import prod
from functools import reduce

def gen(n):
 tr={};D0={};
 for dims,dirs in [(2,[(1,0,0),(0,1,0)]),(3,[(1,0,0),(0,1,0),(-1,-1,0)])]:
  orig=[x for d in dirs for x in(d,tuple(-v for v in d))];Cs=circuits(orig);mx=0
  for z in(0,1):
   for M in wg(11-z,2*dims):
    if any(not(M[2*g]+M[2*g+1])for g in range(dims)):continue
    kk=[C for C in Cs if all(M[p]for p in C)];used=set().union(*map(set,kk))if kk else set();
    if any(M[i]and i not in used for i in range(len(M))):continue
    N=z+sum(prod(M[p]for p in c)for c in kk);mx=max(mx,N)
    if N<n:continue
    ab=sorted(zip(M[::2],M[1::2]));ab=min(ab,sorted((y,x)for x,y in ab));name='threel'+str(z)+'_'+''.join(str(p)+str(m)for p,m in ab)
    if name in tr:continue
    ix=z;C=[1<<i for i in range(z)];w=[]
    for p,m in ab:
     P=list(range(ix,ix+p));ix+=p;H=list(range(ix,ix+m));ix+=m;w.append((P,H));C.extend((1<<i)|(1<<j)for i in P for j in H)
    if dims==3:
     for sg in(0,1):C.extend(sum(1<<i for i in q)for q in product(*[a[sg]for a in w]))
    assert len(C)==N
    if any(sum(bool(c&(1<<i|1<<j))for c in C)<4 for i,j in combinations(range(11),2)):continue
    tr[name]=sorted(C,key=lambda q:(q.bit_count(),q))
  D0[dims]=mx
 t=Path(f'/tmp/ico_gall{n}.dat').read_text().splitlines();h=3+int(t[2]);fout=Path(f'/tmp/ico_threel{n}.dat');T=[]
 for nm,C in sorted(tr.items(),key=lambda t:(len(t[1]),t[0])):
  idx={c:i for i,c in enumerate(C)};G=[]
  for a,b in combinations(range(11),2):
   D=[c^(1<<a|1<<b)if(c>>a^c>>b)&1 else c for c in C]
   if set(D)==set(C):G.append([idx[c]for c in D]);
  T.append(f'{nm} {len(C)} '+' '.join(map(str,C))+f' {len(G)}');T.extend(' '.join(map(str,g))for g in G)
 fout.write_text('\n'.join(t[:h]+[str(len(tr))]+T)+'\n');print(n,'two/three-line maxima',D0,'surviving',len(tr),'by circuit count',dict(sorted(Counter(map(len,tr.values())).items())),flush=True)
if __name__=='__main__':
 for n in(30,32):gen(n)
