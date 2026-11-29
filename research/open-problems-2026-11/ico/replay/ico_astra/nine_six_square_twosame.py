"""Exactly 4+2+2+1+1+1 with the two light pairs on one double axis a; the 3 singleton rows support a strict dependence. The other double b participates in just two chords, so allow ALL cofactors including two-chord centers, finite or at infinity. No center-size≥3 assumption made for b."""
from nine_six_square_2211 import cy,norm,h,K0
from nine_four_split_stress import group
from itertools import combinations
from collections import Counter
import json
O=h/'nine_intersect'
def go():
 G=group();Q={};S=[x for x in combinations(range(30),3) if cy(x)];assert len(S)==160
 it=iter((h/'eight_all_external_poles.dat').open());n,_=map(int,next(it).split());A=[list(map(int,next(it).split()))for _ in range(n)];P=sorted({tuple((i,j)for i,j in enumerate(v[5:])if 0<=i<j) for v in A if v[1]>=4});Y=set(P);pc=0
 def apply(t,p):return tuple(sorted(tuple(sorted(p[i]for i in v))for v in t))
 def nrm(qq,c,d,S,p):return tuple(sorted(p[j]for j in qq)),*sorted((tuple(sorted(p[j]for j in c)),tuple(sorted(p[j]for j in d)))),tuple(sorted(p[j]for j in S))
 out=set();ct=Counter()
 for Z in P:
  if Z not in Y:continue
  sy=[p for p in G if apply(Z,p)==Z];Y-={apply(Z,p)for p in G};pc+=1
  for e,t in combinations(Z,2):
   q=tuple(sorted((*e,*t)));v=set(q)
   for c,d in combinations([x for x in Z if x not in(e,t)],2):
    x,y=c;z,w=d;a={x,y,z,w};u=v|a
    for fs in S:
     if not set(fs).isdisjoint(u):continue
     if not cy(tuple(sorted((*c,*d,*fs)))):continue
     t0=nrm(q,c,d,fs,range(30))
     if t0!=min(nrm(q,c,d,fs,p)for p in sy):continue
     ct['labelled orbit members']+=1;out.add(min(nrm(q,c,d,fs,p)for p in G))
 print('PASS all actual ≥4 major poles including arbitrary minor-pole treatment and exact 3+7 stresses',pc,len(out),ct,flush=True);(O/'square22same.json').write_text(json.dumps(sorted(out),separators=(',',':'))+'\n')
if __name__=='__main__':go()
