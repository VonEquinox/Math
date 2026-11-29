from real_rays import *
from original_eleven_cone_game import A
from fractions import Fraction as F
from collections import Counter
from itertools import combinations
import json
S,_=data0();V=list(zip(*S));R=[sum(1<<i for i,v in enumerate(z)if v!=O)for z in V];ALL=(1<<32)-1
D=json.loads((P/'t11_rank2_rank7_n20.json').read_text());H0=[ALL^D['Z'][i]for i in D['J']]+[R[i]for i in D['D']]
Lo=H0[:14]+[R[j]&~(H0[D['J'].index(D['E'][j][0])]if D['E'][j][0]in D['J']else 0)&~(H0[D['J'].index(D['E'][j][1])]if D['E'][j][1]in D['J']else 0)for j in D['D']]
PP=[sum(1<<i for i,x in enumerate(r)if x>0)for r in A];NN=[sum(1<<i for i,x in enumerate(r)if x<0)for r in A];
def ii(a):return [i for i in range(a.bit_length())if a>>i&1]
def inter(x):
 a=ALL
 for b in x:a&=b
 return a
def rank(T):
 L=[];I=[]
 for r in T:
  a=list(map(F,r))
  for b,i in zip(L,I):
   z=a[i]
   if z:a=[x-z*y for x,y in zip(a,b)]
  p=next((i for i,c in enumerate(a)if c),None)
  if p is not None:
   z=a[p];a=[x/z for x in a];L.append(a);I.append(p)
 return len(L)
@lru_cache(None)
def dom(B,f):
 Z=[j for j in range(30)if not(f>>j&1)]
 old=0
 while old!=B:
  old=B;Q=0
  for j in Z:
   if not(B&PP[j]):Q|=NN[j]
   if not(B&NN[j]):Q|=PP[j]
  B&=~Q
 if not B:return 0
 I=ii(B);X=[[A[j][k]for k in I]for j in Z];n=rank(X)
 return B if all(rank([*X,[A[j][k]for k in I]])>n for j in ii(f))else 0
S0=[];Z=Counter()
for ll in (P/'t11_rank2_rank7_n21_921_1_candidates.dat').open():
 s,fb,fa,x,aa,L,P0,U,W,q=map(int,ll.split());assert q==-1
 j=ii(fb)[0];x0=ii(x);assert len(x0)==2 and all(i<14 for i in x0)
 c=1<<s;d=fa|c
 y0=dom(inter(H0[i]for i in (*x0,*ii(P0))),d)
 if not y0:continue
 Z['common small medium arm']+=1
 rest=L^P0;v0,v1=x0
 for j0 in combinations(ii(rest),3):
  T=sum(1<<j for j in j0)
  y1=dom(H0[v0]&inter(H0[j]for j in j0),d)
  y2=dom(H0[v1]&inter(H0[j]for j in ii(rest^T)),d)
  if not y1 or not y2 or (y0|y1)&Lo[v0]!=Lo[v0]or(y0|y2)&Lo[v1]!=Lo[v1]:continue
  Z['all three medium arms with exact row demands']+=1
  S0.append((s,fb,fa,x,aa,L,P0,U,W,T,y0,y1,y2))
print(dict(Z),'surviving arrangements',len(S0),flush=True)
(P/'t11_rank2_rank7_n21_921_1_mid_survivors.json').write_text(json.dumps(S0,separators=(',',':'))+'\n')
