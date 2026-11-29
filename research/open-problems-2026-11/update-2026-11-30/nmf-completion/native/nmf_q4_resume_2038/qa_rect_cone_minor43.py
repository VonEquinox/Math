"""Full numerical sign-and-charged child, compared across actual generator prefix intervals with the independent native UF implementation."""
from pathlib import Path
from random import Random
from itertools import combinations
from collections import Counter
import json,gzip,subprocess as sp
from rank9_signed_joint_traffic import openpatterns
W=Path('.');O=openpatterns('1657');rng=Random(18202516)
def tr(x,n):return [sum(1<<k for k,a in enumerate(x)if a>>j&1)for j in range(n)]
def test(R,Z,n):
 p=len(R);X,E=(R,Z)if p==10 else(tr(R,n),tr(Z,n));C=tr(X,9);a=tuple(map(int.bit_count,X));b=tuple(map(int.bit_count,C));rows=range(9)
 for t in range(10):
  inds=[i for i in rows if X[t]>>i&1]
  for l,h in combinations([i for i in range(10)if i!=t],2):
   missing=[tuple(k for k in(l,h)if not(X[k]>>i&1))for i in inds]
   if sum(map(len,missing))>len(inds):continue
   if any((bool(E[t]>>i&1)and not v) or (not(E[t]>>i&1)and (E[l]|E[h])>>i&1)for i,v in zip(inds,missing)):continue
   if sum(map(len,missing))<len(inds):return True
   # Actually plant each known missing donor cell and drop t, then count actual shores from scratch.
   nX=X.copy()
   for i,v in zip(inds,missing):
    for k in v:nX[k]|=1<<i
   nX.pop(t);nC=tr(nX,9)
   if (tuple(sorted(map(int.bit_count,nX),reverse=True)),tuple(sorted(map(int.bit_count,nC),reverse=True)))not in O:return True
 return False
def main():
 data=json.loads(gzip.decompress((W/'ordered43_unseen_1354_physical.json.gz').read_bytes()));xs=[]
 for tag,v in data.items():
  if v['p']!=10:continue
  arr=v['heldout'][:12];xs.extend(tr(w,10) for w in arr)
 assert xs
 X=[];where=Counter()
 for i in range(680):
  if i>=400:
   filled=rng.sample(range(90),43);A=[sum(1<<j for j in range(9)if 9*h+j in filled)for h in range(10)];tag='random'
  else:A=rng.choice(xs)[:];tag='heldout physical'
  rng.shuffle(A);n=9;pos=[w&rng.getrandbits(9)for w in A]
  if i%2:A=tr(A,9);pos=tr(pos,9);n=10
  X.append((A,pos,n,test(A,pos,n)));where[tag]+=1
 # Nontrivial controls: one observed positive common vertex blocks all donor pairs. The shifted masks have a fully positive or a zero at that vertex; the direct reference remains definitive.
 for h in range(90):
  rows=[{0}for _ in range(10)]
  for v in rng.sample([(i,j)for i in range(10)for j in range(1,9)],33):rows[v[0]].add(v[1])
  A=[sum(1<<j for j in row)for row in rows];pos=[(w&rng.getrandbits(9))|1 for w in A]
  if h%2:A=tr(A,9);pos=tr(pos,9);size=10
  else:size=9
  assert not test(A,pos,size);X.append((A,pos,size,False));where['positive common-coordinate controls']+=1
 dst=Path('/tmp/euler_nmf_work/qa_coneminor43');sp.run(['g++','-O2','-std=c++17','qa_rect_cone_minor43.cpp','-o',dst],check=True)
 out=sp.run([dst],input=''.join(f'{len(a)} {n} '+' '.join(map(str,a+z))+'\n'for a,z,n,h in X),text=True,capture_output=True,check=True);early=tot=0
 for ans,(a,z,n,h)in zip(map(int,out.stdout.split()),X):
  assert bool(ans>>len(a)&1)==h
  if not h:assert ans==0
  early+=bool(ans&((1<<len(a))-1));tot+=h
 assert len(out.stdout.split())==len(X)
 print('PASS',len(X),'signed physical+random full masks and every prefix, two complete independent actual children; exclusions',tot,'before final',early,dict(where))
if __name__=='__main__':main()
