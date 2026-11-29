"""A real numerical original N=37 obstruction to common heights, independently certified by six integral node potentials. Rebuild all projective carrier ranks directly rather than trusting the finite solver's field ranks. Dropping all target assignments except mandatory domains is a deliberate safe relaxation: no optional physical image is made true."""
from pathlib import Path
from itertools import product,combinations
from fractions import Fraction
from functools import reduce
from math import gcd,lcm
import json
from native_k6_dual_sign_atlas import sign_num,bounds
from k6_metric_models import models
p=Path(__file__).resolve().parent;t=p/'nine_true_top';i=1164;F=8182;mark=4;D={1:4096,2:8388608,4:117801500,5:34357972,6:8192,7:256,8:471958056,9:536870912,10:4194304,11:36112934,12:68732441};E=json.load((p/'ten_nine/k6Native.json').open())['edge'];assert len(E)==30 and sum(1<<j for j in D)==F;v=next(s for s in json.load((t/'run37.json').open())if s[0]==i);i0,m,n,ng,*r=v;C=list(map(int,r[0].split()[2:2+n]));G=list(map(int,r[-2].split()));side=list(map(int,r[-1].split()));st=next(z for l in(p/'nine_allpure/byN/n37.dat').open()if(z:=l.split())and int(z[0])==i);raw=next(list(map(int,l.split()[2:]))for j,l in enumerate((p/'nine_one_opp/rankcharts.dat').open())if j==int(st[1]));o=bounds(sign_num(raw,st),C,side,G[:11],G[11:]);w=models(o);assert w['exact']and w['r']==4 and len(w['q'])==1;N=w['q'][0];
def cols(j):
 for t in range(30):
  if not D[j]>>t&1:continue
  u,v=E[t];yield t,[((a==u)-(a==v))*n for a in range(5)for n in N[j]]
def reduced(a):
 m=[list(map(Fraction,row))for row in a];r=0;pv=[]
 for k in range(15):
  c=next((j for j in range(r,len(m))if m[j][k]),None)
  if c is None:continue
  m[r],m[c]=m[c],m[r];v=m[r][k];m[r]=[e/v for e in m[r]]
  for j in range(len(m)):
   if j!=r and m[j][k]:
    a=m[j][k];m[j]=[x-a*y for x,y in zip(m[j],m[r])]
  r+=1;pv.append(k)
 return m[:r],pv
U=[r for j in D if j!=mark for _,r in cols(j)];V=list(cols(mark));R,pv=reduced(U);assert len(pv)==13;free=[k for k in range(15)if k not in pv];B=[]
for k in free:
 q=[Fraction(0)]*15;q[k]=1
 for j,row in zip(pv,R):q[j]=-row[k]
 d=lcm(*(Fraction(x).denominator for x in q));B.append([int(x*d)for x in q]);
best=None
for a in range(-4,5):
 for b in range(-4,5):
  if not(a or b):continue
  v=[a*x+b*y for x,y in zip(*B)];g=reduce(gcd,v);v=[q//g for q in v];
  if next(x for x in v if x)<0:v=[-a for a in v]
  dot=lambda w:sum(x*y for x,y in zip(v,w));assert all(dot(w)==0 for w in U);s=[(j,dot(w))for j,w in V];
  if not all(k for j,k in s):continue
  key=max(abs(x)for x in v),sum(abs(x)for x in v),v
  if best is None or key<best[0]:best=(key,s)
assert best is not None;poss=best[1];v=best[0][2];print('PASS original native N37 source 1164 fixed status 8182; actual four-normal projective frame',sorted(set(tuple(x)for x in N)),'rank of all other candidate tensors',len(pv),'integral six native node potentials', [v[k:k+3]for k in range(0,15,3)]+[[0,0,0]],'every n[j] dot (Y_tail - Y_head) = 0 on',len(U),'allowed other-mark incidences; evaluations on EVERY option for true mark4',poss,'all nonzero. One real tensor-weighted sum therefore forces alpha4=0, impossible. No modular rank test used.',flush=True)
