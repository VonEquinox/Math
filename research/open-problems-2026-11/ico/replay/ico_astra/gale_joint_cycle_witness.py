'''Four internally disjoint three-edge paths; all six alternating Radon tests pass, but the four plane normals span R⁴. Exact Q(phi) certificate on true P coordinates.'''
from gale_joint_witness import load,explain,O
from construct_ico import U,neg,sub,mul,add
from residual_screen import matrix_rank
from reflection_search import vs
from itertools import combinations,permutations
from pathlib import Path
from random import Random
import json,sys
H=Path(__file__).parent
def go():
 G=tuple(e for t in range(4)for e in[(1,7+t),(2+t,7+t),(2+t,6)]);C=[1|1<<i|1<<j for i,j in G];F0=[{j for j,h in enumerate(r)if h==O}for r in load(False)];F=F0+[a&b for a,b in combinations(F0,2)if len(a&b)==2]
 hs=[tuple(map(int,l.split()))for l in Path('/tmp/ico_signplanes30.dat').read_text().splitlines()[1:]];WE=[sum(1<<k for k,(p,m)in enumerate(hs)if not m>>i&1)for i in range(30)]
 ST=[sum(1<<k for k,(p,m)in enumerate(hs)if p>>i&1)for i in range(30)];WM=[sum(1<<k for k,(p,m)in enumerate(hs)if not p>>i&1)for i in range(30)];SM=[sum(1<<k for k,(p,m)in enumerate(hs)if m>>i&1)for i in range(30)]
 def radon(a,b,c,x,y,z):
  P=WE[a]&WE[c]&WE[y];M=WM[b]&WM[x]&WM[z];return not(P&M&(ST[a]|ST[c]|ST[y]|SM[b]|SM[x]|SM[z]))
 def matrix(paths):
  V=[p+(U,)for p in vs];A=[];C=[p for h in paths for p in h]
  for t in range(1,4):
   for d in range(4):
    a=[O]*12
    for j in range(3):
     a[j]=V[C[j]][d]if j!=1 else neg(V[C[j]][d]);a[3*t+j]=neg(V[C[3*t+j]][d])if j!=1 else V[C[3*t+j]][d]
    A.append(a)
  return A
 def prior(A):
  for f in F:
   u=0
   for j,c in A.items():
    if j in f:u|=c
   if any(j not in f and c&u==c for j,c in A.items()):return False
  q=explain(30,A,False);return q is not None and not(q[0]or q[1])
 from fractions import Fraction
 p=65521;phi=6009
 def mod(x):
  a,b=map(Fraction,x);return (a.numerator*pow(a.denominator,-1,p)+phi*b.numerator*pow(b.denominator,-1,p))%p
 def mr(A):
  A=[[mod(x)for x in z]for z in A];d=len(A[0]);r=0
  for j in range(d):
   q=next((t for t in range(r,len(A))if A[t][j]),None)
   if q is None:continue
   A[r],A[q]=A[q],A[r];z=pow(A[r][j],-1,p)
   for t in range(r+1,len(A)):
    x=A[t][j]*z%p
    if x:A[t][j:]=[(u-x*v)%p for u,v in zip(A[t][j:],A[r][j:])]
   r+=1
  return r
 save=H/'gale_joint_cycle_example.json';r=Random(20261128);tries=0;choice=None;strong=False
 if save.is_file():
  y=json.loads(save.read_text());choice=tuple(map(tuple,y['paths']));A=dict(zip(sum(choice,()),C));strong=prior(A)
 else:
  for tt in range(160000):
   rem=set(range(30));base=tuple(r.sample(sorted(rem),3));rem-=set(base);paths=[base]
   for t in range(3):
    for gg in range(80):
     cand=tuple(r.sample(sorted(rem),3))
     if all(radon(*z,*cand)for z in paths):break
    else:break
    paths.append(cand);rem-=set(cand)
   if len(paths)!=4:continue
   A=dict(zip(sum(paths,()),C));M=matrix(paths)
   if mr(M)!=12:continue
   tries+=1;ok=prior(A)
   if choice is None:choice=tuple(paths)
   if ok:choice=tuple(paths);strong=True;break
   if tries>200:break
 assert choice and len(set(sum(choice,())))==12;assert all(radon(*a,*b)for a,b in combinations(choice,2));M=matrix(choice);assert mr(M)==matrix_rank(M)==12
 A=dict(zip(sum(choice,()),C));assert prior(A)==strong
 print('four internally disjoint three-edge paths theta4; source pairs',G,'target triples',choice,'every one of the SIX simple cycles admits a positive Radon relation, but simultaneous 12×12 cycle system has rank 12 over Q(phi) and F_65521. Thus there are no nonzero common scales even with signs relaxed.');print('pass all inspected true face-subset, binary-private and subunit-joint-quota tests?',strong);print('source has no four-cycle, so no short cycle crossing/pencil of the anchor detects this example.');save.write_text(json.dumps({'paths':choice,'source_pairs':G,'true_codes':C,'rank':12,'ancillary_private_and_faces':strong})+'\n')
if __name__=='__main__':go()
