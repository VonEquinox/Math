"""Entire exact template orbit under automorphisms of the fixed CUT GRAPH
that preserve its chosen triangle. We never identify two inequivalent global
cut graphs or force a single cover to be invariant.
After exhaustive necessary filters, if a mate is absent, its entire orbit
is infeasible. Otherwise exactly the lexicographically first template suffices.
"""
from itertools import combinations,permutations
from collections import defaultdict,Counter
from pathlib import Path
import numpy as np,sys
f=open('local4-7-15.dat');n,nt=map(int,next(f).split());H=list(map(int,next(f).split()))[:35];R={m:i for i,m in enumerate(H)};traits=[]
for l in f:
 a=list(map(int,l.split()));t=[0]*35
 for j,v in zip(a[:-1:2],a[1::2]):t[j]=v
 traits.append(tuple(t))
f.close();idx={t:i for i,t in enumerate(traits)};E=list(combinations(range(5),2));P=list(permutations(range(5)));ind={p:i for i,p in enumerate(P)};chart=[]
for p in P:
 pi=list(p)+[5+E.index(tuple(sorted((p[i],p[j])))) for i,j in E];trans=[R[sum(1<<pi[i] for i in range(15) if m>>i&1)] for m in H];inv=np.argsort(trans)
 chart.append([idx[tuple(t[i] for i in inv)] for t in traits]);
A=np.array(chart,np.int32);S=list(combinations(range(7),3));E7=list(combinations(range(7),2));S7=list(permutations(range(7)));edmap=np.array([[1<<E7.index(tuple(sorted((p[i],p[j])))) for i,j in E7] for p in S7],np.int32);T={};G={int(v[0]):int(v[1]) for l in open('six7.graphs') if(v:=l.split())}
marks={int(v[0]):int(v[1]) for l in open('all-tri7-split.log') if(v:=l.split())};src=sys.argv[1];out=sys.argv[2];L=defaultdict(dict)
for l in open(src):
 g,o=map(int,l.split(None,2)[:2]);assert o not in L[g];L[g][o]=l
f=open(out,'w');log=open(out+'.orbits','w');before=after=0;rm=0
for g,lines in L.items():
 pi=marks[g];tri=set(S[pi]);bl=[tuple(sorted(tri))]+[(i,) for i in range(7) if i not in tri];bl.sort(key=min);bi={b:i for i,b in enumerate(bl)};gm=G[g];id0=[j for j in range(21) if gm>>j&1];stab=np.flatnonzero(edmap[:,id0].sum(axis=1)==gm);acts=set()
 for k in stab:
  p=S7[k]
  if {p[i] for i in tri}!=tri:continue
  aa=tuple(bi[tuple(sorted(p[i] for i in b))] for b in bl);acts.add(ind[aa]);
 ax=A[list(acts)];seen=set();cod=[]
 for o in lines:
  if o in seen:continue
  orb=set(ax[:,o]);seen.update(orb)
  within=orb&set(lines);before+=len(within)
  if len(within)!=len(orb):rm+=len(within);print(g,min(orb),len(orb),0,*sorted(orb),file=log);continue
  j=min(orb);f.write(lines[j]);after+=1;print(g,j,len(orb),1,*sorted(orb),file=log)
print('complete labeled retained families',before,'conditional graph/marked-triangle/template representatives remaining',after,'labeled strata further killed by absent exact equivalent',rm)
