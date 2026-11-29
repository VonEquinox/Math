#!/usr/bin/env python3
"""Exact full-real and terminal replay, using the pinned archive read-only.
Use --all-slopes to also rebuild coordinate charts from the real matrix.
    --graph-atlas retains every distinct graph among all real strata and
    permits subsequent (rank-five) same-slope grouped restrictions."""
import sys,os,tempfile,subprocess,json
from pathlib import Path
from math import lcm
from collections import Counter
from itertools import combinations
P=Path(__file__).resolve().parent
H=Path(os.getenv('ICO_BASE',str(P.parent.parent/'verified_math_archive/research/open-problems-2026-11/ico/replay/ico_astra'))).resolve()
sys.path[:0]=[str(H),str(H.parent/'ico_mining')]
from original_balanced_real import data0
from polar_threelevel_pencils import O,Q,sub,neg,mul,div,sumq,sign
S,G=data0()
usual=((1,1),(1,-1),(-1,1),(-1,-1))
def canon(v):
 a=next(x for x in v if x!=O);return tuple(div(x,a)for x in v)
def norm(v):
 assert all(sign(x)>=0 for x in v);return canon(v)
slopes={}
for l in (H/'original_balanced_le22.dat').read_text().splitlines():
 w,*v=l.split();v=list(map(Q,v));slopes[tuple(zip(v[::2],v[1::2]))]=int(w)
assert Counter(slopes.values())=={20:10,22:6}
def charts(graph=False):
 saved={};graphs={}
 with tempfile.TemporaryDirectory(prefix='ico_t9_real_')as t:
  src=Path(t)/'c.cc';exe=Path(t)/'go'
  a=(H/'original_balanced_crosscheck.cpp').read_text()
  if graph:
   a=a.replace('unsigned h[2][30]={};','unsigned h[2][30]={},zp[2][30]={};')
   a=a.replace('unsigned f=zeros[j]|(s?ma:mi),z=0;','unsigned f=zeros[j]|(s?ma:mi),z=0;zp[s][j]=f;')
   marker=' if(w<=22)';assert a.count(marker)==1
   a=a.replace(marker, r'''
 std::cout<<"X "<<ord0<<" "<<type<<" "<<w;
 for(int j=0;j<30;j++)std::cout<<" "<<id[0][h[0][j]]<<","<<id[1][h[1][j]]<<","<<zp[0][j]<<","<<zp[1][j];
 std::cout<<"\n";
''' + marker)
  src.write_text(a.replace('#include <bits/stdc++.h>','\n'.join('#include <'+x+'>'for x in 'algorithm array cassert climits cstdlib compare iostream iomanip map numeric set tuple vector bit utility'.split())))
  subprocess.run(['g++','-O1','-g0','-std=c++20',src,'-o',exe],check=True)
  for r,(p,q) in enumerate(usual):
   L=[[r,1,0,0,0,0]]
   for j in range(30):
    C={};z=0
    for i in range(32):
     if S[i][j]==O:z|=1<<i;continue
     u,v,w=[div(d[i],S[i][j])for d in G[j]]
     if p<0:v=neg(v)
     if q<0:w=neg(w)
     b=(u,sub(w,v),sub(v,u));C[b]=C.get(b,0)|(1<<i)
    den=lcm(*(x.denominator for b in C for d in b for x in d));L.append([len(C),z])
    for b,m in C.items():L.append([m,*[int(x*den)for d in b for x in d]])
   inp=''.join(' '.join(map(str,l))+'\n'for l in L)
   assert inp==(H/f'original_balanced_all_data_{r}.dat').read_text()
   R=subprocess.run([exe],input=inp,capture_output=True,text=True,check=True).stdout.splitlines()
   assert R[-1].startswith('PASS');print(R[-1],flush=True)
   for l in R[:-1]:
    z=l.split()
    if z[0]=='X':
     assert graph;E=tuple(tuple(map(int,e.split(',')))for e in z[4:]);assert len(E)==30
     # Canonical labeling in a fixed native column order, allowing each
     # graph to be counted only once. No permutation of native targets.
     zz={};Z={};e0=[]
     for i,j,x,y in E:
      i=zz.setdefault(i,len(zz));j=zz.setdefault(j,len(zz))
      assert Z.setdefault(i,x)==x and Z.setdefault(j,y)==y
      e0.append((i,j))
     e0=tuple(e0);outZ=tuple(Z[i]for i in range(len(Z)))
     graphs.setdefault((e0,outZ),set()).add((r,int(z[2]),int(z[3])));continue
    assert z[0]=='W';typ,k,*w=map(int,z[1:9]);assert typ in [0,3]
    f,x,y=tuple(zip(w[::2],w[1::2]));v=canon((sub(f,y),sub(y,x)if p>0 else sub(x,y),x if q>0 else neg(x)));assert v not in saved or saved[v]==k;saved[v]=k
 assert saved==slopes
 if graph:
  (P/'rank5_all_real_graph_zeros.json').write_text(json.dumps([(E,Z,sorted(v))for (E,Z),v in graphs.items()],separators=(',',':'))+'\n')
  graphcounts={}
  for (E,Z),v in graphs.items():graphcounts.setdefault(E,set()).update(v)
  (P/'rank5_all_real_graphs.json').write_text(json.dumps([(E,sorted(v))for E,v in graphcounts.items()],separators=(',',':'))+'\n')
  print('exact distinct all-real endpoint graphs',len(graphcounts),'raw zeros variants',len(graphs),flush=True)
 print('PASS all-real balanced arrangement',flush=True)
if '--all-slopes' in sys.argv or '--graph-atlas' in sys.argv:charts('--graph-atlas' in sys.argv)
hist=Counter();num=0
for beta,k in slopes.items():
 if k!=20:continue
 ends=[{},{}];E=[]
 for j in range(30):
  s=[v[j]for v in S];g=[sumq(mul(a,b)for a,b in zip(beta,z))for z in zip(*G[j])]
  u=[div(x,y)for x,y in zip(g,s)if y!=O];l,r=u[0],u[0]
  for x in u:
   if sign(sub(x,l))<0:l=x
   if sign(sub(x,r))>0:r=x
  assert sign(sub(r,l))>0
  a=norm([sub(x,mul(l,y))for x,y in zip(g,s)])
  b=norm([sub(mul(r,y),x)for x,y in zip(g,s)])
  E.append((ends[0].setdefault(a,(0,len(ends[0]))),ends[1].setdefault(b,(1,len(ends[1])))))
 assert list(map(len,ends))==[10,10] and len(set(E))==30 and not set(ends[0])&set(ends[1])
 deg=Counter(v for e in E for v in e);F=sorted(v for v,d in deg.items()if d>=2)
 assert len(F)==14
 n=0;labs=Counter();W=[0]*9
 for m in range(1<<len(F)):
  c=m.bit_count()
  if c>8:continue
  a={v for i,v in enumerate(F)if m>>i&1};js=[j for j,e in enumerate(E)if set(e)<=a]
  W[c]=max(W[c],len(js))
  if c!=8 or len(js)!=11:continue
  n+=1
  for cal in combinations(a,2):
   J={j:set()for j in js}
   for i,j in combinations(js,2):
    if (set(E[i])&set(E[j]))-set(cal):J[i].add(j);J[j].add(i)
   left=set(js);comp=0
   while left:
    hit={next(iter(left))};stk=list(hit)
    for k0 in stk:
     new=J[k0]-hit;hit|=new;stk.extend(new)
    left-=hit;comp+=1
   assert comp<=2;labs[comp]+=1
 assert n==6 and W[8]==11 and max(w+8-i for i,w in enumerate(W[:8]))==10 and labs=={1:90,2:78}
 hist.update(labs);num+=n
 print('20-native-slope',beta,'metrics',W,n,dict(labs),flush=True)
assert num==60 and hist=={1:900,2:780}
print('PASS ten slopes, 60 saturated endpoint subsets, 1,680 terminal markings; no rank three',flush=True)
